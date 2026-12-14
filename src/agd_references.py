"""Bind an AGD snapshot to the *exact* SBML sources behind its model links."""

from dataclasses import dataclass
from pathlib import Path

from .plmsearch_pipeline import file_sha256


@dataclass(frozen=True)
class AGDReference:
    name: str
    namespace: str
    path: Path
    sha256: str
    db_path: Path
    db_sha256: str


# Source namespaces and paths: GENERATE_POOL_NEW/CODE/verify_canonical_pool_release.py
# (MODEL_SOURCES); source hashes: COMPLETE-POOL/RELEASES/v2026.09.15-audit2/manifest.json.
# The database hash is from alphagem-agd-id-v2.7/summary.json. Pin it here rather
# than trusting a different manifest supplied next to an unregistered database.
_AGD_27 = "27667d2a328c50bd96b939650ff883b1c26a20ac66655a9cc23b90739ed42531"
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
    if any(db_path.with_name(db_path.name + ext).exists() for ext in ("-wal", "-journal")):
        raise ValueError(f"Expected a frozen AGD database without a journal: {db_path}")
    db_digest = file_sha256(db_path)
    if db_digest != _AGD_27:
        raise ValueError(f"Unregistered AGD database SHA-256 {db_digest}: {db_path}")
    digest = file_sha256(path)
    if digest != expected:
        raise ValueError(f"AGD reference SHA-256 mismatch for {namespace}: {path} ({digest})")
    return AGDReference(key, namespace, path, digest, db_path, db_digest)
