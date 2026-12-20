"""Find published concrete graphs that refine an incompletely specified AGD graph."""
from collections import defaultdict
from functools import lru_cache
from multiprocessing import Pool
import re

from rdkit import Chem, rdBase

from .agd_ez_index import _composition, _molecule
from .agd_fatty_inventory import _external, _inputs
from .agd_formula_trace import _rows
from .agd_formula_verify import _graph
from .agd_union_prepare import dump


def _skeleton(mol):
    plain = Chem.Mol(mol)
    Chem.RemoveStereochemistry(plain)
    return Chem.MolToSmiles(plain)


def refines(parent, child):
    """Allow only new stereochemical detail, not a different known center, isotope or bond."""
    a, b = Chem.MolFromSmiles(parent), Chem.MolFromSmiles(child)
    return bool(a and b and _skeleton(a) == _skeleton(b)
                and b.HasSubstructMatch(a, useChirality=True))


@lru_cache(maxsize=32768)
def checked(graph, f, z):
    data = dump({"representative_legacy_id": "raw",
                 "source_members": {"raw": {"cross_references": {"smiles": graph}}}})
    proof = _graph(f, z, data)
    return proof[0] if proof else None


def _bucket(f, z):
    if not re.fullmatch(r"-?\d+", str(z)):
        return None
    composition = _composition(f)
    if composition:
        return tuple(sorted(composition.items())), int(z)


def _scan(row):
    src, sid, name, f, z, g, key, _ = row
    with rdBase.BlockLogs():
        mol, _ = _molecule(g)
        if mol is None:
            return None
        loose = _skeleton(mol)
        if loose not in _WANTED or not (smiles := checked(g, f, int(z))):
            return None
        if key and key.removeprefix("InChIKey=") != Chem.MolToInchiKey(mol):
            return None
        return loose, smiles, src, sid, name


def _init(skeletons):
    global _WANTED
    _WANTED = skeletons


def scan(root, db, r3, r4):
    """Frozen source formula is a prefilter only. No ChEBI/EC/name-based stereoisomer guesses."""
    pins = _inputs(root, r3, r4)
    statuses = {r["metabolite_id"]: r["status"] for r in _rows(r3 / "molecules.tsv")}
    forms = defaultdict(dict)
    buckets = set()
    for mid, f, z, graph in db.execute("SELECT id,formula,charge,smiles FROM annotation_compound"):
        if statuses.get(mid) == "unspecified_stereo":
            forms[_skeleton(Chem.MolFromSmiles(graph))][mid] = (graph, f, z)
            buckets.add(_bucket(f, z))

    def stream():
        for row in _external(root / "var/reaction-integration"):
            if row[5] and _bucket(row[3], row[4]) in buckets:
                yield row
        for source, sid, g, f, z, n in db.execute("""
                SELECT source,accession,graph,json_extract(packet,'$.formula'),
                       json_extract(packet,'$.charge'),json_extract(packet,'$.name')
                FROM annotation_molecule WHERE issue=''"""):
            if _bucket(f, z) in buckets:
                yield source, sid, n, f, z, g, "", ""
        for mid, g, f, z, name in db.execute("SELECT id,smiles,formula,charge,name FROM annotation_compound"):
            if statuses.get(mid, "ok") == "ok" and _bucket(f, z) in buckets:
                yield "AGD", mid, name, f, z, g, "", ""

    hits = defaultdict(dict)
    # Fetch rows in the caller thread: the pool feeder cannot read its SQLite connection.
    rows = list(stream())
    with Pool(8, initializer=_init, initargs=(set(forms),)) as pool, rdBase.BlockLogs():
        for item in pool.imap(_scan, rows, chunksize=96):
            if not item:
                continue
            key, graph, source, sid, name = item
            for mid, (start, f, z) in forms[key].items():
                if checked(graph, f, z) == graph and refines(start, graph):
                    hits[mid][graph, source, sid] = dict(
                        smiles=graph, source=source, accession=sid,
                        proof=dict(method="stereo_refinement", original=start, name=name))
    return {mid: list(values.values()) for mid, values in hits.items()}, pins
