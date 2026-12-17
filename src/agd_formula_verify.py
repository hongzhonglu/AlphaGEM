"""Independent, read-only verification of an AGD generic reaction release."""

from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
from itertools import groupby, zip_longest
import json
from math import gcd, lcm
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _unchanged(db):
    """Compare complete rows, including repeated terms or evidence, not sets."""
    for table, order in (
        ("metabolite", "id"), ("reaction_term", "reaction_id,slot"),
        ("reaction_alias", "legacy_id"),
        ("reaction_ec_evidence", "reaction_id,ec,evidence_source,source_id"),
        ("reaction_accession", "reaction_id,namespace,accession,legacy_id"),
    ):
        where = "" if table == "metabolite" else (
            "WHERE reaction_id IN (SELECT id FROM base.reaction)")
        before = db.execute(f"SELECT * FROM base.{table} ORDER BY {order}")
        after = db.execute(f"SELECT * FROM main.{table} {where} ORDER BY {order}")
        for a, b in zip_longest(before, after):
            if a != b:
                raise ValueError(f"Changed original {table} near {(a or b)[0]}")

    marked = set()
    original = set()
    for rid, old, new, intact in db.execute("""
        SELECT b.id, b.annotations, r.annotations,
               b.name IS r.name AND b.partition=r.partition AND b.role_count=r.role_count
               AND b.lower_bound=r.lower_bound AND b.upper_bound=r.upper_bound
        FROM base.reaction b LEFT JOIN main.reaction r ON b.id=r.id
    """):
        _check(intact, f"Original reaction or bounds changed: {rid}")
        original.add(rid)
        if old != new:
            payload = json.loads(new)
            _check(payload.pop("generic_parent", None) is True and payload == json.loads(old),
                   f"Unexpected change to original annotations: {rid}")
            marked.add(rid)
    return original, marked


def _ecs(db):
    index = defaultdict(set)
    evidence = defaultdict(set)
    for rid, ec in db.execute("SELECT reaction_id,ec FROM reaction_ec_evidence"):
        evidence[rid].add(ec)
    for rid, ec in db.execute("""
        SELECT reaction_id,accession FROM reaction_accession WHERE namespace='ec'
    """):
        _check(ec not in index[rid], f"Duplicate EC accession: {rid} {ec}")
        index[rid].add(ec)
    _check(index == evidence, "EC accessions and reaction evidence disagree")
    return index


def _relations(db, original, marked):
    ecs = _ecs(db)
    inherited = defaultdict(set)
    pairs = set()
    for parent, child in db.execute("SELECT parent_id,child_id FROM generic_instance"):
        _check(parent in marked and child not in marked and parent != child,
               f"Invalid generic relationship: {parent} -> {child}")
        pairs.add((parent, child))
        inherited[child].update(ecs[parent])
    expected = {(p, c, ec) for p, c in pairs for ec in ecs[p]}
    for row in db.execute("SELECT parent_id,child_id,ec FROM generic_ec"):
        _check(row in expected, f"Duplicate or spurious generic EC: {row}")
        expected.remove(row)
    _check(not expected, f"Missing inherited EC links: {len(expected)}")

    new_ids = set()
    for rid, lb, ub, blob in db.execute("""
        SELECT id,lower_bound,upper_bound,annotations FROM reaction
        WHERE id NOT IN (SELECT id FROM base.reaction)
    """):
        ann = json.loads(blob)
        _check(ann.get("generic_derived") is True and ann.get("annotation_only") is True
               and not ann.get("generic_parent") and lb == ub == 0,
               f"Derived reaction flags or bounds invalid: {rid}")
        labels = ann["cross_references"]["ec-code"]
        _check(isinstance(labels, list) and len(labels) == len(set(labels))
               and set(labels) == ecs[rid] == inherited.get(rid),
               f"Derived ECs disagree: {rid}")
        new_ids.add(rid)
    _check(new_ids == inherited.keys() - original, "Unlinked or absent derived reaction")
    return new_ids, set(inherited), len(pairs)


def _graph(formula, charge, annotations):
    data = json.loads(annotations)
    source = data["source_members"][data["representative_legacy_id"]]
    raw = source["cross_references"].get("smiles")
    if isinstance(raw, list):
        raw = raw[0] if len(raw) == 1 else None
    if not raw or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula or ""):
        return None
    params = Chem.SmilesParserParams()
    params.allowCXSMILES = params.parseName = False
    mol = Chem.MolFromSmiles(raw.strip(), params)
    if not mol or len(Chem.GetMolFrags(mol)) != 1 or Chem.GetFormalCharge(mol) != charge:
        return None
    # Count the actual atoms and explicit/implicit H independently of CalcMolFormula.
    actual = Counter()
    for atom in mol.GetAtoms():
        if (not atom.GetAtomicNum() or atom.GetIsotope() or atom.GetNumRadicalElectrons()
                or atom.GetAtomMapNum()):
            return None
        actual[atom.GetSymbol()] += 1
        if atom.GetTotalNumHs():
            actual["H"] += atom.GetTotalNumHs()
    stated = Counter()
    for symbol, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula):
        stated[symbol] += int(n or 1)
    if actual != stated:
        return None
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    canonical = Chem.MolFromSmiles(smiles)
    for site in Chem.FindPotentialStereo(canonical):
        if site.specified == Chem.StereoSpecified.Specified:
            continue
        if site.type != Chem.StereoType.Atom_Tetrahedral:
            return None
        # Independently match a pair of terminal oxygens related by resonance.
        centers = {match[1] for query in ("[O-;D1]-[P+0;D4;v5]=[O+0;D1]",
                                         "[O-;D1]-[S+0;D4;v6]=[O+0;D1]")
                   for match in canonical.GetSubstructMatches(Chem.MolFromSmarts(query))}
        if site.centeredOn not in centers:
            return None
    actual["charge"] = Chem.GetFormalCharge(mol)
    return smiles, actual


def _structures(db):
    structures, tokens = {}, {}
    with rdBase.BlockLogs():
        for mid, formula, charge, ann in db.execute(
                "SELECT id,formula,charge,annotations FROM metabolite WHERE formula IS NOT NULL"):
            graph = _graph(formula, charge, ann)
            if graph:
                smiles, composition = graph
                structures[mid] = tokens.setdefault(smiles, len(tokens)), composition
    return structures


def _signature(net):
    """Sort whole compartments, preserving co-location, and normalize a global scale."""
    nonzero = {key: q for key, q in net.items() if q}
    if not nonzero:
        return ()
    common = lcm(*(q.denominator for q in nonzero.values()))
    integers = {key: int(q * common) for key, q in nonzero.items()}
    divisor = gcd(*integers.values())
    sites = defaultdict(list)
    for (role, graph), value in integers.items():
        sites[role].append((graph, value // divisor))

    def signed(sign):
        return tuple(sorted(tuple(sorted((g, sign * n) for g, n in terms))
                            for terms in sites.values()))
    return min(signed(1), signed(-1))


def _equations(db, new_ids, children):
    structures = _structures(db)
    old_signatures = {}
    added = {}
    checked = set()
    rows = db.execute("""
        SELECT reaction_id,slot,metabolite_id,role,coefficient FROM reaction_term
        ORDER BY reaction_id,slot
    """)
    metadata = {rid: (part, n) for rid, part, n in db.execute(
        "SELECT id,partition,role_count FROM reaction")}
    for rid, group in groupby(rows, key=lambda row: row[0]):
        slots = list(group)
        if any(row[2] not in structures for row in slots):
            _check(rid not in children, f"Child without concrete representative graph: {rid}")
            continue
        net = defaultdict(Fraction)
        balance = defaultdict(Fraction)
        for _, slot, mid, role, raw in slots:
            graph, atoms = structures[mid]
            q = Fraction(raw)
            net[role, graph] += q
            if rid in children:
                _check(q != 0, f"Zero coefficient in {rid}")
                for element, n in atoms.items():
                    balance[element] += q * n
        key = _signature(net)
        if rid in children:
            part, n = metadata[rid]
            _check(key and not any(balance.values()), f"Zero or unbalanced reaction: {rid}")
            _check({r for r, g in net if net[r, g]} == set(range(n))
                   and (part == "metabolic") == (n == 1),
                   f"Invalid compartment roles: {rid}")
            checked.add(rid)
        if rid in new_ids:
            _check(key not in added, f"Duplicate new equations: {added.get(key)} and {rid}")
            added[key] = rid
        elif key:
            old_signatures[key] = rid
    _check(checked == children, "Child reaction lacks terms")
    for key, rid in added.items():
        _check(key not in old_signatures, f"Duplicate of {old_signatures.get(key)}: {rid}")
    return len(structures)


def verify(original: Path, master: Path) -> dict:
    """Fail on any change to old chemistry, missing provenance or duplicate insertion."""
    with closing(sqlite3.connect(Path(master).resolve().as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("ATTACH DATABASE ? AS base", (Path(original).resolve().as_uri() + "?mode=ro",))
        db.execute("PRAGMA query_only=ON")
        db.execute("BEGIN")
        _check(db.execute("PRAGMA main.foreign_key_check").fetchone() is None,
               "Foreign key violation in generic database")
        original_ids, marked = _unchanged(db)
        new_ids, children, pairs = _relations(db, original_ids, marked)
        ngraphs = _equations(db, new_ids, children)
    return dict(original_reactions=len(original_ids), generic_parents=len(marked),
                distinct_parent_child_pairs=pairs, new_reactions=len(new_ids),
                reused_reactions=len(children - new_ids), verified_metabolites=ngraphs,
                balanced_children=len(children), foreign_key_errors=0,
                duplicate_insertions=0, unexpected_original_changes=0)
