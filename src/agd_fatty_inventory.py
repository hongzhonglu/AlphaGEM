"""Inventory observed straight-chain fatty molecules; never infer an enzyme substrate.

A chain is indexed from the carbonyl (or primary alcohol carbon) at C1.
Retain separate graph IDs for acid and conjugate base. C2 and C3 are included
for explicit short-chain contexts, not evidence of long-chain specificity.
"""
from collections import Counter, defaultdict
from contextlib import closing
import csv
import gzip
import html
from itertools import chain
import json
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _molecule
from .agd_formula_graph import _concrete
from .agd_formula_recovery import _export
from .agd_formula_sources import _FROZEN, _NAMESPACES
from .agd_formula_trace import _check, _rows
from .plmsearch_pipeline import file_sha256


_MANIFEST = "6084104b160361d638584fd27ab2f5c8ba89df778136e8a4e6c214ae5c170888"
_MNX = "rhea-143/raw/mnx45-chem_prop.tsv"
_CHEBI = "rhea-143/raw/chebi.owl.gz"
_ARCHIVE = "full/reference-snapshots/modelseed-evidence/Biochemistry/Structures"
_FORMULA = re.compile(r"C\d+H\d*(?:O2?|N7O17P3S)")
_BOND = Chem.MolFromSmarts("[#6]-[$([CH2]-[OH1]),$([CX3]=O)]")
_FIELDS = ("smiles", "formula", "charge", "carbons", "double_bonds", "source",
           "accession", "agd_id", "family", "positions", "tail", "name", "label", "evidence")


def _heads(coa):
    # A matched head must be the entire rest of the molecule, not a substructure.
    raw = {
        "*C(=O)[O-]": "acid", "*C(=O)O": "acid",
        "*C(=O)OC": "methyl_ester", "*C(=O)OCC": "ethyl_ester",
        "*CO": "alcohol", "*C=O": "aldehyde",
        coa + "C(=O)*": "acyl_coa",
    }
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s)): family for s, family in raw.items()}


def _linear(tail):
    """Require one unbranched hydrocarbon path and every internal E/Z assignment."""
    if tail.GetRingInfo().NumRings():
        return None
    stars = []
    for atom in tail.GetAtoms():
        if atom.GetAtomicNum() == 0:
            stars.append(atom)
        elif atom.GetAtomicNum() != 6 or atom.GetFormalCharge() or atom.GetDegree() > 2:
            return None
    if len(stars) != 1 or stars[0].GetDegree() != 1:
        return None
    positions = []
    current, previous, locant = stars[0], None, 1
    while True:
        nxt = [a for a in current.GetNeighbors() if a.GetIdx() != previous]
        if not nxt:
            break
        nxt, = nxt
        bond = tail.GetBondBetweenAtoms(current.GetIdx(), nxt.GetIdx())
        if bond.GetBondType() == Chem.BondType.DOUBLE:
            if locant == 1 or (positions and int(positions[-1].rstrip("EZ")) == locant - 1):
                return None  # no cumulated bonds
            stereo = bond.GetStereo()
            if stereo in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
                positions.append(str(locant) + str(stereo)[-1])
            elif nxt.GetTotalNumHs() == 2 and stereo == Chem.BondStereo.STEREONONE:
                positions.append(str(locant))  # terminal methylene has no E/Z
            else:
                return None
        elif bond.GetBondType() != Chem.BondType.SINGLE:
            return None
        previous, current = current.GetIdx(), nxt
        locant += 1
    return locant, positions


def _chain(mol, heads):
    """Cut the C1–C2 bond, verifying the polar head, tail and reassembly."""
    for start, core in mol.GetSubstructMatches(_BOND):
        bond = mol.GetBondBetweenAtoms(core, start)
        if bond.IsInRing():
            continue
        split = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
        parts = Chem.GetMolFrags(split)
        if len(parts) != 2:
            continue
        head = Chem.MolFragmentToSmiles(split, next(p for p in parts if core in p))
        if head not in heads:
            continue
        tail = Chem.MolFragmentToSmiles(split, next(p for p in parts if start in p))
        shape = _linear(Chem.MolFromSmiles(tail))
        if not shape:
            continue
        params = Chem.MolzipParams()
        params.label = Chem.MolzipLabel.FragmentOnBonds
        recombined = Chem.molzip(Chem.FragmentOnBonds(mol, [bond.GetIdx()]), params)
        Chem.SanitizeMol(recombined)
        if Chem.MolToSmiles(recombined) != Chem.MolToSmiles(mol):
            continue
        n, positions = shape
        label = f"C{n}:{len(positions)}"
        if positions:
            label += "(" + ",".join(positions) + ")"
        return dict(family=heads[head], tail=tail, carbons=n, positions=";".join(positions),
                    double_bonds=len(positions), label=label)
    return None


def _validate(text, formula, charge, key, heads):
    mol, status = _molecule(text)
    if mol is None:
        return status, None
    if not re.fullmatch(r"[+-]?\d+", charge) or int(charge) != Chem.GetFormalCharge(mol):
        return "charge", None
    if re.sub(r"[+-]\d*$", "", CalcMolFormula(mol)) != formula:
        return "formula", None
    graph = Chem.MolToSmiles(mol)
    status = _concrete(graph)
    if status != "ok":
        return status, None
    record = _chain(mol, heads)
    if record is None:
        return "not_straight_chain_family", None
    if key and key != Chem.MolToInchiKey(mol):
        return "source_inchikey_mismatch", None
    return "ok", dict(record, smiles=graph, formula=formula, charge=int(charge))


def _chebi(path):
    # The line layout is pinned to this ChEBI RDF release by a SHA-256 check.
    keys = {"rdfs:label": "name", "chemrof:generalized_empirical_formula": "formula",
            "chemrof:smiles_string": "smiles", "chemrof:inchi_key_string": "key",
            "chemrof:charge": "charge", "owl:deprecated": "deprecated"}
    current = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                code = line.partition("/obo/CHEBI_")[2].partition('"')[0]
                current = defaultdict(str) if code.isdigit() else None
            elif current is not None and line.startswith("</rdf:Description>"):
                if current["deprecated"] != "true":
                    yield ("ChEBI", "CHEBI:" + code, current["name"], current["formula"],
                           current["charge"], current["smiles"], current["key"], "")
                current = None
            elif current is not None and line.startswith(("<rdfs:label", "<chemrof:", "<owl:deprecated")):
                tag, _, value = line.partition(">")
                if key := keys.get(tag[1:].split(" ")[0]):
                    current[key] = html.unescape(value.partition("<")[0])


def _external(raw):
    yield from _chebi(raw / _CHEBI)
    with (raw / _MNX).open() as stream:
        for line in stream:
            if not line.startswith("#"):
                mid, name, source, f, z, _, _, key, graph = line.rstrip("\n").split("\t")
                yield "MNX4.5", mid, name, f, z, graph, key, source
    for namespace in _NAMESPACES:
        for r in _rows(raw / _ARCHIVE / namespace / "smiles.tsv", csv.QUOTE_NONE):
            yield ("SEED:" + namespace, r["external_id"], "", r["formula"],
                   r["charge"], r["smiles"], "", "")


def _native(r3, r4):
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(r3 / "molecules.tsv")
              if r["status"] == "ok"}
    with closing(sqlite3.connect((r4 / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as db:
        forms = {m: (n, f, z) for m, n, f, z in db.execute(
            "SELECT id,name,formula,charge FROM metabolite ORDER BY id") if m in graphs}
        coa, = {graphs[m] for m, in db.execute("""
            SELECT m.id FROM metabolite m, json_each(m.annotations,'$.cross_references.chebi') j
            WHERE j.value='CHEBI:57287' AND m.charge=-4""") if m in graphs}
        if any(z is None or int(z) != z for _, _, z in forms.values()):
            raise ValueError("Invalid R4 compound charge")
        if not coa.endswith("S"):
            raise ValueError("Unexpected AGD CoA structure")
    return coa, (("AGD", m, name, f, str(int(z)), graphs[m], "", "") for m, (name, f, z) in forms.items())


def _inputs(root, r3, r4):
    master = "alphagem_master.sqlite"
    report = json.loads(_check(r4 / "summary.json", _MANIFEST).read_bytes())
    prev = json.loads(_check(r3 / "summary.json", report["r3_manifest"]).read_bytes())
    if rdBase.rdkitVersion != report["rdkit"] or rdBase.rdkitVersion != prev["rdkit"]:
        raise ValueError("R3/R4 RDKit version mismatch")
    _check(r4 / master, report["output_sha256"][master])
    for name in ("molecules.tsv", "sources/summary.json"):
        _check(r3 / name, prev["output_sha256"][name])
    source = json.loads((r3 / "sources/summary.json").read_bytes())["input_sha256"]
    pins = {k: _FROZEN[k] for k in (_CHEBI, _MNX)}
    for namespace in _NAMESPACES:
        path = f"{_ARCHIVE}/{namespace}/smiles.tsv"
        pins[path] = source[path]
    for path, digest in pins.items():
        _check(root / "var/reaction-integration" / path, digest)
    return dict(pins, R4=_MANIFEST, R3=report["r3_manifest"])


def build_inventory(root: Path, r3: Path, r4: Path, out: Path) -> dict:
    """One row per canonical isomeric graph, preserving every supporting accession."""
    root, r3, r4, out = (Path(p).resolve() for p in (root, r3, r4, out))
    pins = _inputs(root, r3, r4)
    coa, native = _native(r3, r4)
    heads = _heads(coa)
    records, evidence = {}, defaultdict(list)
    counts = defaultdict(Counter)
    with rdBase.BlockLogs():
        for src, acc, name, f, z, g, key, ref in chain(native, _external(root / "var/reaction-integration")):
            if not _FORMULA.fullmatch(f):
                continue
            status, row = _validate(g, f, z, key, heads)
            counts[src][status] += 1
            if not row:
                continue
            graph = row["smiles"]
            if records.setdefault(graph, row) != row:
                raise ValueError(f"Different labels for one graph: {graph}")
            evidence[graph].append(dict(source=src, accession=acc, name=name, reference=ref))
    rows = []
    for graph, row in records.items():
        refs = evidence[graph]
        first = refs[0]
        # Legacy names can refer to the wrong unsaturation, an ester or a salt.
        # Display a label from the verified graph; keep every raw name in evidence.
        family = row["family"].replace("_", " ")
        if row["family"] == "acid":
            family = "carboxylate" if row["charge"] == -1 else "carboxylic acid"
        rows.append(dict(row, source=first["source"], accession=first["accession"],
                         name=f"{row['label']} {family} (charge {row['charge']})",
                         agd_id=first["accession"] if first["source"] == "AGD" else "",
                         evidence=json.dumps(refs, ensure_ascii=False, sort_keys=True)))
    rows.sort(key=lambda r: (r["family"], r["carbons"], r["double_bonds"],
                             r["positions"], r["charge"], r["smiles"]))
    out.mkdir(parents=True, exist_ok=True)
    keys = {(r["family"], r["label"], r["charge"]) for r in rows}
    if len(keys) != len(rows):
        raise ValueError("Non-unique mapping from chain, family and ionization state to structure")
    paths = [out / "acids.tsv", out / "derivatives.tsv"]
    for path, acid in zip(paths, [True, False]):
        _export(path, _FIELDS, (r for r in rows if (r["family"] == "acid") == acid))
    acids = [r for r in rows if r["family"] == "acid"]
    if not acids or len(rows) == len(acids):
        raise ValueError("Empty fatty molecule inventory")
    result = dict(rdkit=rdBase.rdkitVersion, inputs=pins,
                  accepted_by_family=dict(Counter(r["family"] for r in rows)),
                  absent_in_AGD=dict(Counter(r["family"] for r in rows if not r["agd_id"])),
                  acid_tails=len({r["tail"] for r in acids}),
                  acid_tails_no_AGD=len({r["tail"] for r in acids} -
                                        {r["tail"] for r in acids if r["agd_id"]}),
                  eligible_acid_tails_C4_up=len({r["tail"] for r in acids if r["carbons"] >= 4}),
                  eligible_acid_forms_C4_up=sum(r["carbons"] >= 4 for r in acids),
                  validation={k: dict(c) for k, c in counts.items()},
                  scope="Formula-screened linear-chain families, separate acid and base forms. "
                        "Counts are observed graphs, not independent experiments or reaction evidence.",
                  output_sha256={p.name: file_sha256(p) for p in paths})
    (out / "summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
    return result
