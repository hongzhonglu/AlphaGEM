"""R24: fixed KEGG primary equations and drawings for the R23 acid ledger.

Return source evidence only. A drawing with a nonempty issue is not a
certificate of a fixed molecular species, even if RDKit can parse it.
"""
from collections import Counter
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_domain_authority import _fields
from .agd_ec_evidence import _EC
from .agd_ez_index import _composition
from .agd_formula_trace import _check
from .agd_primary_kegg import _BASE, _multipliers
from .agd_union_external import _parse


_FOLDER = Path("outputs/agd-primary-clauses-20261221")
_PIN = "9954703c726c3db6192357fc2dc15fe1316b7bef7d78820dceb46e2cc9dd7b46"


def _codes(db):
    codes = []
    for parent, raw in db.execute("SELECT parent,detail FROM acid_original ORDER BY parent"):
        origin = json.loads(raw).get("ledger", {}).get("preferred", "")
        if not origin or not origin.startswith("keggR:"):
            continue
        if not re.fullmatch(r"keggR:R[0-9]{5}", origin):
            raise ValueError("Malformed KEGG reference: " + parent)
        codes.append(origin.split(":")[1])
    if len(codes) != 95 or len(set(codes)) != len(codes):
        raise ValueError("Expected 95 unique KEGG parents in the R23 ledger")
    return set(codes)


def _file(root, name, record):
    """Bind each pinned response to ordered full IDs and exact resource type."""
    ids = record["ids"]
    drawing = name.endswith(".mol")
    url = record["url"]
    suffix = "/mol" if drawing else ""
    if (not ids or not url.startswith(_BASE) or url.endswith("/mol") != drawing
            or any(record.get(k, url) != url for k in ("final", "url_final", "final_url"))
            or record.get("status", record.get("http", 200)) != 200):
        raise ValueError("Invalid KEGG response: " + name)
    prefix = "rn:" if ids[0].startswith("R") else "cpd:"
    query = url.removeprefix(_BASE).removesuffix(suffix).split("+")
    requested = [part.removeprefix(prefix) for part in query]
    if record.get("derived") == "split_entry":
        # Two older entries were archived as individual records of a batch.
        if drawing or len(ids) != 1 or requested.count(ids[0]) != 1:
            raise ValueError("Wrong KEGG split entry: " + name)
    elif ids != requested:
        raise ValueError("Mismatched KEGG request: " + name)
    if drawing and (ids != [Path(name).stem] or not re.fullmatch(r"C[0-9]{5}", ids[0])):
        raise ValueError("Wrong KEGG drawing: " + name)
    path = _FOLDER / name
    text = _check(root / path, record["sha256"]).read_text()
    return text, dict(file=str(path), url=url, sha256=record["sha256"], manifest_sha256=_PIN)


def _read(root):
    manifest = json.loads(_check(root / _FOLDER / "manifest.json", _PIN).read_bytes())
    entries, drawings = {}, {}
    for name, record in manifest.items():
        raw, receipt = _file(root, name, record)
        if name.endswith(".mol"):
            cid, = record["ids"]
            drawings[cid] = raw, receipt
            continue
        actual = []
        for row in _fields(raw):
            code, kind = row["ENTRY"].split()
            expected = "Reaction" if code.startswith("R") else "Compound"
            if code in entries or kind != expected or not re.fullmatch(r"[RC][0-9]{5}", code):
                raise ValueError("Ambiguous KEGG entry: " + code)
            actual.append(code)
            entries[code] = row, receipt
        if actual != record["ids"]:
            raise ValueError("Incomplete KEGG batch: " + name)
    return entries, drawings


def _molecule(cid, entry, drawing):
    row, text_receipt = entry
    raw, mol_receipt = drawing
    names = [part.strip() for part in row.get("NAME", "").split(";") if part.strip()]
    formula = row.get("FORMULA", "")
    result = dict(graph=None, formula=formula, charge=None, inchikey=None,
                  names=names, reactions=row.get("REACTION", "").split(), issue="",
                  receipt=dict(entry=text_receipt, mol=mol_receipt), multiplicities=None)
    parts = raw.split("M  END")
    if (not names or len(parts) != 2
            or parts[1].strip().splitlines() != ["> <ENTRY>", "cpd:" + cid, "", "$$$$"]):
        return dict(result, issue="missing_identity")
    mol = Chem.MolFromMolBlock(raw, strictParsing=True)
    if not mol or len(Chem.GetMolFrags(mol)) != 1 or any(not a.GetAtomicNum() for a in mol.GetAtoms()):
        return dict(result, issue="invalid_mol")
    graph = Chem.MolToSmiles(mol, isomericSmiles=True)
    replay = Chem.MolFromSmiles(graph)
    key = Chem.MolToInchiKey(mol)
    multipliers = _multipliers(mol)
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    result.update(graph=graph, charge=Chem.GetFormalCharge(mol), inchikey=key,
                  multiplicities=multipliers, drawing_formula=actual)
    if not _composition(formula) or re.search(r"[RX](?![a-z])", formula):
        result["issue"] = "variable_or_missing_formula"
    elif multipliers is None:
        result["issue"] = "unsupported_repeat"
    elif _composition(formula) != _composition(actual):
        result["issue"] = "different_composition"
    elif not key or not replay or Chem.MolToInchiKey(replay) != key:
        result["issue"] = "different_primary_graph"
    return result


def _equation(entry):
    row, receipt = entry
    equation = row.get("EQUATION", "")
    terms, issue = _parse(equation, "rest")
    ec = row.get("ENZYME", "").split()
    return dict(equation=equation, name=row.get("NAME") or row.get("DEFINITION", ""),
                ec=ec, complete_ec=[code for code in ec if _EC.fullmatch(code)],
                terms=terms, issue=issue, receipt=receipt)


def load(root, db):
    """Read all 95 parents irrespective of EC completeness; never edit the R23 ledger."""
    codes = _codes(db)
    entries, drawings = _read(Path(root))
    if {code for code in entries if code.startswith("R")} != codes:
        raise ValueError("KEGG equations differ from R23 parent accessions")
    equations = {code: _equation(entries[code]) for code in sorted(codes)}
    required = {cid for row in equations.values() for cid, _, _ in row["terms"]}
    # Four records sharing historical batches are outside these equations.
    if drawings.keys() != required or not required.issubset(entries):
        raise ValueError("Incomplete KEGG compound source coverage")
    with rdBase.BlockLogs():
        molecules = {cid: _molecule(cid, entries[cid], drawings[cid]) for cid in sorted(required)}
    for code, row in equations.items():
        if any(code not in molecules[cid]["reactions"] for cid, _, _ in row["terms"]):
            row["issue"] = row["issue"] or "missing_reaction_link"
    pins = {str(_FOLDER / "manifest.json"): _PIN}
    stats = dict(equations=len(equations), compounds=len(molecules),
                 without_ec=sum(not e["ec"] for e in equations.values()),
                 incomplete_ec_only=sum(bool(e["ec"]) and not e["complete_ec"] for e in equations.values()),
                 equation_issues=dict(Counter(e["issue"] for e in equations.values() if e["issue"])),
                 molecule_issues=dict(Counter(m["issue"] for m in molecules.values() if m["issue"])),
                 fixed_drawings=sum(not m["issue"] for m in molecules.values()),
                 inputs=pins, sha256=pins)
    return equations, molecules, stats
