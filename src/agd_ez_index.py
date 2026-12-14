"""Read-only projection of AGD v2.7 for enzyme–compound input preparation.

An 'ok' structure is a checked molecular graph, not a substrate assignment.
Keep both sides of each open metabolic equation and the original AGD IDs.
"""

from collections import Counter
from contextlib import closing
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_references import _AGD_27
from .plmsearch_pipeline import file_sha256


_SCHEMA = """
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE catalogue(
    reaction_id TEXT PRIMARY KEY, partition TEXT NOT NULL,
    lower_bound REAL NOT NULL, upper_bound REAL NOT NULL,
    annotation_only INTEGER NOT NULL, status TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE ec_link(
    ec TEXT NOT NULL, reaction_id TEXT NOT NULL REFERENCES catalogue,
    PRIMARY KEY(ec, reaction_id)
) WITHOUT ROWID;
CREATE INDEX ec_by_reaction ON ec_link(reaction_id);
CREATE TABLE compound(
    metabolite_id TEXT PRIMARY KEY, representative_id TEXT NOT NULL,
    source_smiles TEXT, smiles TEXT, status TEXT NOT NULL,
    formula TEXT, charge REAL, CHECK((status='ok') = (smiles IS NOT NULL))
) WITHOUT ROWID;
CREATE TABLE term(
    reaction_id TEXT NOT NULL REFERENCES catalogue, slot INTEGER NOT NULL,
    metabolite_id TEXT NOT NULL REFERENCES compound, role INTEGER NOT NULL,
    coefficient TEXT NOT NULL, PRIMARY KEY(reaction_id, slot)
) WITHOUT ROWID;
CREATE INDEX term_by_compound ON term(metabolite_id);
"""


def _molecule(text):
    if not isinstance(text, str) or not text.strip():
        return None, "missing_smiles"
    # RDKit can treat arbitrary trailing text as a molecule name.
    params = Chem.SmilesParserParams()
    params.parseName = False
    params.allowCXSMILES = False
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(text.strip(), params)
    if mol is None or not mol.GetNumAtoms():
        return None, "invalid_smiles"
    if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
        return None, "wildcard"
    if len(Chem.GetMolFrags(mol)) != 1:
        return None, "disconnected"
    return mol, "ok"


def canonical_smiles(text):
    """Return a single concrete, isomeric graph or None. Do not strip salts."""
    mol, _ = _molecule(text)
    return Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None else None


def _composition(formula):
    if not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula or ""):
        return None
    counts = Counter()
    for element, count in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        counts[element] += int(count or 1)
    return counts


def _compound(mid, formula, charge, annotations):
    data = json.loads(annotations)
    representative = data["representative_legacy_id"]
    # The merged aliases can include other spellings. In particular, a raw
    # ModelSEED source_smiles can represent a different protonation state.
    refs = data["source_members"][representative]["cross_references"]
    raw = refs.get("smiles")
    if isinstance(raw, list):
        if len(raw) > 1:
            raise ValueError(f"Unexpected multiple representative structures: {mid}")
        raw = raw[0] if raw else None
    mol, status = _molecule(raw)
    smiles = None
    if mol is not None:
        # CalcMolFormula includes a suffix such as '-' or '+2'; compare
        # elemental counts and the actual formal charge independently.
        actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
        if not _composition(formula) or charge is None:
            status = "missing_composition"
        elif _composition(actual) != _composition(formula):
            status = "formula_mismatch"
        elif Chem.GetFormalCharge(mol) != charge:
            status = "charge_mismatch"
        else:
            smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    return mid, representative, raw, smiles, status, formula, charge


def _check_frozen(path):
    if any(os.path.lexists(str(path) + suffix) for suffix in ("-wal", "-journal")):
        raise ValueError(f"SQLite journal beside frozen AGD: {path}")
    if file_sha256(path) != _AGD_27:
        raise ValueError(f"Expected AGD v2.7 SHA-256 {_AGD_27}: {path}")


def _check_destination(path):
    for suffix in ("", "-journal", "-wal", "-shm"):
        if os.path.lexists(str(path) + suffix):
            raise FileExistsError(str(path) + suffix)


def _populate(db):
    db.executemany("INSERT INTO meta VALUES (?,?)", [
        ("agd_sha256", _AGD_27), ("rdkit_version", rdBase.rdkitVersion)
    ])
    db.execute("""
        INSERT INTO catalogue
        SELECT id, partition, lower_bound, upper_bound, annotation_only,
               CASE WHEN annotation_only THEN 'annotation_only'
                    WHEN lower_bound=0 AND upper_bound=0 THEN 'closed'
                    ELSE partition END
        FROM (SELECT id, partition, lower_bound, upper_bound,
                     coalesce(json_extract(annotations, '$.annotation_only'),0) AS annotation_only
              FROM agd.reaction)
    """)
    db.execute("""
        INSERT INTO ec_link SELECT DISTINCT ec, reaction_id FROM agd.reaction_ec_evidence
    """)
    rows = db.execute("""
        SELECT id, formula, charge, annotations FROM agd.metabolite WHERE id IN (
            SELECT metabolite_id FROM agd.reaction_term JOIN catalogue USING (reaction_id)
            WHERE status='metabolic'
        ) ORDER BY id
    """)
    db.executemany("INSERT INTO compound VALUES (?,?,?,?,?,?,?)", (_compound(*row) for row in rows))
    # Coefficients are signed rational strings. Do not convert through REAL.
    db.execute("""
        INSERT INTO term SELECT t.* FROM agd.reaction_term AS t
        JOIN catalogue USING (reaction_id) WHERE status='metabolic'
    """)


def _verify(db):
    # The pinned master has a second, independent EC accession index. Equal
    # counts plus the difference check cover both loss and unexpected rows.
    counts = dict(zip(("catalogue", "ec_links", "distinct_ec", "terms", "compounds"), db.execute("""
        SELECT (SELECT count(*) FROM catalogue), (SELECT count(*) FROM ec_link),
               (SELECT count(DISTINCT ec) FROM ec_link), (SELECT count(*) FROM term),
               (SELECT count(*) FROM compound)
    """).fetchone()))
    if tuple(counts.values()) != (64987, 34675, 7421, 133678, 20431):
        raise ValueError(f"Unexpected AGD v2.7 projection counts: {counts}")
    if db.execute("""
        SELECT ec, reaction_id FROM ec_link EXCEPT
        SELECT accession, reaction_id FROM agd.reaction_accession WHERE namespace='ec'
    """).fetchone():
        raise ValueError("AGD EC evidence and accession sets differ")
    if db.execute("""
        SELECT id FROM agd.reaction WHERE partition='metabolic'
            AND (lower_bound!=0 OR upper_bound!=0)
        EXCEPT SELECT reaction_id FROM term
    """).fetchone():
        raise ValueError("Missing metabolic equation")
    if db.execute("PRAGMA main.foreign_key_check").fetchone() or (
        db.execute("PRAGMA main.integrity_check").fetchall() != [("ok",)]
    ):
        raise ValueError("Invalid AGD structure index")
    summary = dict(db.execute("SELECT key, value FROM meta"))
    summary.update(counts)
    for table in ("catalogue", "compound"):
        summary[f"{table}_status"] = dict(db.execute(
            f"SELECT status, count(*) FROM {table} GROUP BY status"
        ))
    return summary


def build_index(db_path, output_path):
    """Build a new SQLite index beside its destination; never replace files."""
    source = Path(db_path).resolve(strict=True)
    dest = Path(output_path).absolute()
    _check_destination(dest)
    _check_frozen(source)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "index.sqlite"
        with closing(sqlite3.connect(stage.as_uri(), uri=True)) as db:
            db.execute("PRAGMA foreign_keys=ON")
            db.execute("ATTACH DATABASE ? AS agd", (source.as_uri() + "?mode=ro&immutable=1",))
            db.executescript(_SCHEMA)
            with db:
                _populate(db)
            summary = _verify(db)
        _check_frozen(source)
        _check_destination(dest)
        # Same filesystem: link atomically or fail if a concurrent build won.
        os.link(stage, dest)
    return summary
