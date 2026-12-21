"""Bind an AGD snapshot to the *exact* SBML sources behind its model links."""

from dataclasses import dataclass
import json
import os
from pathlib import Path
import sqlite3

from .plmsearch_pipeline import file_sha256


@dataclass(frozen=True)
class AGDReference:
    name: str
    namespace: str
    path: Path
    sha256: str
    db_path: Path
    db_sha256: str
    release: str = "AGD v2.7"
    ec_sha256: str = ""
    summary_sha256: str = ""

    def input_hashes(self):
        hashes = dict(db=self.db_sha256, template=self.sha256)
        if self.ec_sha256:
            hashes.update(ec_index=self.ec_sha256, agd_summary=self.summary_sha256)
        return hashes


# Source namespaces and paths: GENERATE_POOL_NEW/CODE/verify_canonical_pool_release.py
# (MODEL_SOURCES); source hashes: COMPLETE-POOL/RELEASES/v2026.09.15-audit2/manifest.json.
# The database hash is from alphagem-agd-id-v2.7/summary.json. Pin it here rather
# than trusting a different manifest supplied next to an unregistered database.
_AGD_27 = "27667d2a328c50bd96b939650ff883b1c26a20ac66655a9cc23b90739ed42531"
_R36 = json.loads(Path(__file__).with_name("agd_r36_bundle.json").read_bytes())
_REFERENCES = {
    "yeast": ("yeast-GEM", "GENERATE_POOL_NEW/REF-POOL-MODELS/yeast-GEM.xml",
              "9fd2c572cace73c2ea835205617313554d1bf89f4ef077f49defbdfa219a4ad7"),
    "human": ("human-GEM", "GENERATE_POOL_NEW/REF-POOL-MODELS/Human-GEM.xml",
              "cc5a4383c6116b0c91f4db089cc640f29aec7e840249b573b74d3792c9ca4a7a"),
    "ecoli": ("ecoli-GEM", "models/ecoli-GEM.xml",
              "ea7a640006d66a3313d012aa92635b9f600019a9a6ea5355d522df4b7884a3c1"),
    "strco": ("Sco-GEM", "models/Sco-GEM.xml",
              "2163c23d1ab1f29324f2dc103651a619798426032f8cfe3b27026e7854b5e6f0"),
    "synechocystis": ("iSynCJ816", "models/iSynCJ816.xml",
                      "1336fc4d9d427c294bd399a85465e13f11f9dcdaa2097c03b03f9f2829d4f5fb"),
    "iml1515": ("iML1515", "GENERATE_POOL_NEW/REF-POOL-MODELS/iML1515.xml",
                "9c772d44ca43350e40dc7ee86c7aa148796856be1eea45e5406c6df8f7dcde28"),
    "universal": ("universal-GEM", "models/universal-GEM.xml",
                  "a6df52bb5ddc2c9b1606f2c1f54c25b78168c3fb9c828e3a8b5667bac649d4c0"),
}


def _check_flux_projection(db):
    """Bind annotation IDs to the open matrix, not the larger annotation pool."""
    columns = set(db.execute("""
        SELECT id,partition FROM agd.pool_matrix
        WHERE lower_bound < upper_bound AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
    """))
    projected = set()
    for rid, partition, kind, flux in db.execute("SELECT id,partition,kind,flux_id FROM agd.replay_equation"):
        if kind == "open":
            if rid != flux:
                raise ValueError(f"Incorrect AGD flux identity: {rid}")
            projected.add((rid, partition))
        elif flux is not None:
            raise ValueError(f"Non-open AGD equation has flux: {rid}")
    if len(columns) != _R36["open_columns"] or columns != projected:
        raise ValueError("AGD open matrix differs from annotation projection")
    aliases = dict(db.execute("SELECT alias_id, representative_id FROM agd.pool_alias"))
    expected = {rid: rid for rid, _ in columns}
    if (len(aliases) != _R36["open_aliases"] or expected.keys() & aliases.keys()
            or not set(aliases.values()) <= expected.keys()):
        raise ValueError("Invalid AGD matrix aliases")
    expected.update(aliases)
    actual = dict(db.execute("""
        SELECT p.id,a.equation_id FROM agd.retention_pool p
        LEFT JOIN agd.annotation_alias a ON a.old_id=p.id
    """))
    if actual != expected:
        raise ValueError("Open AGD IDs do not resolve to their registered columns")


def _validate_r36(master):
    from .agd_union_interface import open_handoff_index

    if master.name != "alphagem_master.sqlite":
        raise ValueError("R36 requires alphagem_master.sqlite alongside ec.sqlite and summary.json")
    index = master.with_name("ec.sqlite")
    summary = master.with_name("summary.json")
    for path, key in ((index, "ec"), (summary, "summary")):
        if path.is_symlink() or file_sha256(path) != _R36[key]:
            raise ValueError(f"Unregistered R36 companion: {path.name}")
    try:
        with open_handoff_index(index) as db:
            meta = dict(db.execute("SELECT key,value FROM meta"))
            if meta["agd_sha256"] != _R36["master"] or meta["release"] != _R36["release"]:
                raise ValueError("AGD index and registered release disagree")
            _check_flux_projection(db)
    except sqlite3.DatabaseError as exc:
        raise ValueError("Cannot read registered R36 release") from exc


def verify_search_bundle(bundle, manifest):
    """Require the registered reference assets even if a stale archive is internally consistent."""
    if bundle.release != _R36["release"]:
        return
    pins = _R36["references"].get(bundle.name)
    if not pins or manifest.get("parameters") != _R36["parameters"]:
        raise ValueError("Unregistered R36 search reference or parameters")
    expected = {**pins, "plmsearchtools/model/plmsearch.sav": _R36["plm_model"]}
    if any(manifest.get("input_sha256", {}).get(k) != v for k, v in expected.items()):
        raise ValueError("R36 search reference SHA-256 mismatch")


def load_reference(root, db_path, name):
    """Resolve a run name or AGD namespace. Relative paths are rooted at root.

    The native iML1515 and universal namespaces are also available for checking
    existing models; this does not register extra FASTA search bundles.
    """
    if not isinstance(name, str):
        raise ValueError("Expected an AGD reference name")
    aliases = {namespace: key for key, (namespace, _, _) in _REFERENCES.items()}
    key = aliases.get(name, name)
    if key not in _REFERENCES:
        raise ValueError(f"Unknown AGD reference: {name}")
    namespace, relative, expected = _REFERENCES[key]
    root = Path(root).resolve()
    db_path = (root / db_path).resolve(strict=True)
    path = (root / relative).resolve(strict=True)
    # SQLite can read changes from a WAL that is not covered by the main hash.
    if any(os.path.lexists(str(db_path) + ext) for ext in ("-wal", "-journal")):
        raise ValueError(f"Expected a frozen AGD database without a journal: {db_path}")
    db_digest = file_sha256(db_path)
    if db_digest not in (_AGD_27, _R36["master"]):
        raise ValueError(f"Unregistered AGD database SHA-256 {db_digest}: {db_path}")
    digest = file_sha256(path)
    if digest != expected:
        raise ValueError(f"AGD reference SHA-256 mismatch for {namespace}: {path} ({digest})")
    if db_digest == _R36["master"]:
        _validate_r36(db_path)
        return AGDReference(key, namespace, path, digest, db_path, db_digest,
                            _R36["release"], _R36["ec"], _R36["summary"])
    return AGDReference(key, namespace, path, digest, db_path, db_digest)
