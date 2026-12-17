"""Independent CoA equations for source ACP transformations with explicit acyl graphs.

The original R carrier is not assigned a formula or replaced in the source.
Compare only the attached acyl group on sulfur; require a complete alternate
equation in the open catalogue. No chain synthesis from names or masses.
"""
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
from functools import lru_cache
import json
import re
import sqlite3

from rdkit import Chem, rdBase

from .agd_formula_join import balance, signature
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_trace import _rows, _signed_slots
from .agd_ez_index import _composition


_ACP = re.compile(r"\bacps?\b|acyl[- ]?carrier[- ]?proteins?", re.I)
_BOND = Chem.MolFromSmarts("[S;+0;D2]-[C;X3](=[O;D1])")


@lru_cache(32768)
def _cut(graph, carrier):
    """Remove a single thioester bond. Retain the exact stereochemical acyl fragment."""
    if not graph:
        return None
    if graph == carrier:
        return "free_thiol"
    mol = Chem.MolFromSmiles(graph)
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        return None
    matches = mol.GetSubstructMatches(_BOND)
    if len(matches) != 1:
        return None
    s, c, _ = matches[0]
    bond = mol.GetBondBetweenAtoms(s, c)
    if bond.IsInRing():
        return None
    split = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
    parts = Chem.GetMolFrags(split)
    if len(parts) != 2:
        return None
    head = next(t for t in parts if s in t)
    tail = next(t for t in parts if c in t)
    cap = Chem.MolFragmentToSmiles(split, tail)
    if cap.count("*") != 1:
        return None
    core = Chem.RWMol(Chem.MolFromSmiles(Chem.MolFragmentToSmiles(split, head)))
    match = core.GetSubstructMatches(Chem.MolFromSmarts("[#0]-S"))
    if len(match) == 2 and core.GetNumAtoms() == 3:
        # Only a literal *S-acyl is acceptable in the abbreviated notation.
        return cap if "*" in carrier and graph.count("*") == 1 else None
    if len(match) != 1:
        return None
    core.RemoveAtom(match[0][0])
    Chem.SanitizeMol(core)
    return cap if Chem.MolToSmiles(core) == carrier else None


def _native(db, graphs, composition, terms):
    carriers = {graphs[m] for m, in db.execute("""
        SELECT metabolite.id FROM metabolite, json_each(annotations,'$.cross_references.chebi') j
        WHERE j.value='CHEBI:57287'""") if m in graphs}
    coa, = carriers
    cargo = {m: _cut(g, coa) for m, g in graphs.items() if "S" in g and "P" in g}
    by_cargo = defaultdict(set)
    for m, cap in cargo.items():
        if cap:
            by_cargo[cap].add(graphs[m])
    replacements = {k: next(iter(v)) for k, v in by_cargo.items() if len(v) == 1}
    index = defaultdict(list)
    for rid, in db.execute("""
        SELECT id FROM reaction WHERE role_count=1 AND partition='metabolic'
        AND (lower_bound<0 OR upper_bound>0) AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
        ORDER BY id"""):
        seq = terms[rid]
        if not all(m in graphs for _, m, _, _ in seq):
            continue
        if sum(bool(cargo.get(m)) for _, m, _, _ in seq) < 2:
            continue
        col = [(graphs[m], 0, Fraction(q)) for _, m, _, q in seq if graphs[m] != "[H+]"]
        key = signature(col)
        if key and not balance([(*composition[m], Fraction(q)) for _, m, _, q in seq]):
            index[key].append((rid, {graphs[m]: Fraction(q) for _, m, _, q in seq}))
    return replacements, index


def _source_cargo(graph, f, acp):
    if not graph:
        return None
    mol = Chem.MolFromSmiles(graph)
    if (not mol or not any(a.GetAtomicNum() == 0 for a in mol.GetAtoms())
            or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                   for a in mol.GetAtoms())):
        return None
    graph = Chem.MolToSmiles(mol)
    cap = _cut(graph, acp)
    if not cap or cap == "free_thiol":
        return cap
    # Check the heavy atoms in the published formula. Some records count the
    # pantetheine scaffold while drawing only *S. Neither determines its H or charge.
    stated = _composition(f)
    if not stated:
        return None
    heavy = Counter({k: v for k, v in stated.items() if k not in {"H", "R"}})
    acyl = Counter(a.GetSymbol() for a in Chem.MolFromSmiles(cap).GetAtoms() if a.GetAtomicNum())
    if heavy not in (acyl + Counter(S=1), acyl + Counter(C=11, N=2, O=7, P=1, S=1)):
        return None
    return cap

def _match(p, record, terms, graphs, raw, acp, replacements, index):
    identity = _signed_slots(record, terms)
    if len(terms) != len(identity) or any(len(v) != 1 for v in identity.values()):
        return "merged_slot", {}, []
    eq, changes, edits, original = [], {}, {}, []
    protons = Fraction(0)
    count = 0
    for _, mid, role, q in terms:
        (cid, _, _), = identity[mid, role]
        g, f, z = raw[cid]
        if _composition(f) and z not in ("", None, "null", "10000000"):
            original.append((f, z, Fraction(q)))
        if g == "[H+]":
            protons += Fraction(q)
        if cid in record["acp_ids"]:
            cap = _source_cargo(g, f, acp)
            if not cap or cap not in replacements:
                return "no_exact_thioester", dict(compound=cid, cargo=cap), []
            target = replacements[cap]
            count += Fraction(q)
            changes[cid] = dict(cargo=cap, source=g, original_formula=f, alternate=target)
        else:
            target = graphs.get(mid)
            if not target or not _composition(f) or z in ("", None, "null"):
                return "missing_fixed_structure", dict(compound=cid), []
            state, edit = _form(g, target, f, z)
            if state not in {"identical", "verified_form"}:
                return "different_fixed_structure", dict(compound=cid, issue=state), []
            if edit:
                edits[cid] = edit
        if target != "[H+]":
            eq.append((target, role, Fraction(q)))
    key = signature(eq)
    if count or not key or len(changes) < 2:
        return "nonconserved_carrier_or_cancellation", {}, []
    detail = dict(replacements=changes, fixed_edits=edits, source=record["source_group_representative"],
                  source_residual=balance(original) if len(original) == len(terms) else None,
                  original_protons=str(protons))
    matches = index.get(key, [])
    if len(matches) != 1:
        return "no_unique_complete_CoA_equation", detail, []
    target, net = matches[0]
    detail.update(scale=str(net[eq[0][0]] / eq[0][-1]), alternate_protons=str(net.get("[H+]", 0)))
    return "independent_equation", detail, [dict(parent_id=p, child_id=target,
                                                 basis="acyl_carrier_alternative", proof=json.dumps(detail))]


def audit_acyl(root, base, out):
    out.mkdir(parents=True, exist_ok=False)
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(base / "molecules.tsv") if r["status"] == "ok"}
    missing = {r["reaction_id"] for r in _rows(base / "trace/missing_reactions.tsv")}
    todo = {r["reaction_id"]: r for r in _rows(base / "decisions.tsv")
            if not int(r["child_count"]) and r["reaction_id"] in missing}
    terms = defaultdict(list)
    decisions, links = [], []
    with closing(sqlite3.connect((base / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as db, rdBase.BlockLogs():
        composition = {m: (f, z) for m, f, z in db.execute("SELECT id,formula,charge FROM metabolite")}
        raw = {cid: (g, f, z) for cid, g, f, z in db.execute("""
            SELECT source_id,json_extract(decision,'$.source_smiles'),json_extract(decision,'$.source_formula'),
                   json_extract(decision,'$.source_charge') FROM modelseed_compound_intake""")}
        acp = Chem.MolToSmiles(Chem.MolFromSmiles(raw["cpd11493"][0]))
        for rid, *term in db.execute("SELECT reaction_id,slot,metabolite_id,role,coefficient "
                                     "FROM reaction_term ORDER BY reaction_id,slot"):
            terms[rid].append(term)
        replacements, index = _native(db, graphs, composition, terms)
        for rid, row in sorted(todo.items()):
            record = json.loads(db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                           (row["source_id"],)).fetchone()[0])
            pairs = re.findall(r'[-.\d]+:(cpd\d+):\d+:"([^"]*)"', record["source_stoichiometry"])
            record["acp_ids"] = {cid for cid, name in pairs if _ACP.search(name)}
            if row["partition"] != "metabolic" or len(record["acp_ids"]) < 2:
                status, detail, hits = "not_paired_acyl_carriers", {}, []
            else:
                status, detail, hits = _match(rid, record, terms[rid], graphs, raw, acp, replacements, index)
            decisions.append(dict(parent_id=rid, reason=status, detail=json.dumps(detail)))
            links.extend(hits)
    _export(out / "decisions.tsv", ("parent_id", "reason", "detail"), decisions)
    _export(out / "links.tsv", ("parent_id", "child_id", "basis", "proof"), links)
    return dict(reasons=dict(Counter(r["reason"] for r in decisions)), links=len(links),
                distinct_acyl_forms=len(replacements), cores=len(index))
