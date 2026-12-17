"""Find independently open equations with the same fixed net and redox equivalents.

This establishes a possible *different* chemistry for a transformation. It does
not make the parent and child aliases, or assert interchangeable enzymes.
"""
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
from functools import lru_cache
import json
import sqlite3

from rdkit import Chem

from .agd_formula_join import balance, signature
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_trace import _rows, _signed_slots


# Frozen ModelSEED role pairs: oxidized -> reduced, electrons per unit.
# Never match a substring such as "donor" (also used for sulfur transfer).
_ROLES = {
    ("cpd22290", "cpd26978"): ("unspecified_acceptor", (2,)),
    ("cpd27638", "cpd27640"): ("NAD(P)", (2,)),
    ("cpd11630", "cpd21035"): ("flavin", (2,)),
    ("cpd42232", "cpd42231"): ("NADPH_hemoprotein_reductase", (1, 2)),
    ("cpd27757", "cpd28082"): ("ferredoxin", (1,)),
    ("cpd41769", "cpd41770"): ("2Fe_2S_ferredoxin", (1,)),
    ("cpd27029", "cpd27031"): ("cytochrome_b5", (1,)),
    ("cpd41999", "cpd41998"): ("cytochrome_b5", (1,)),
    ("cpd00109", "cpd00110"): ("cytochrome_c", (1,)),
    ("cpd26784", "cpd26785"): ("cytochrome_c", (1,)),
    ("cpd42687", "cpd41933"): ("cytochrome_c", (1,)),
    ("cpd11724", "cpd11723"): ("adrenodoxin", (1,)),
    ("cpd27753", "cpd28078"): ("adrenal_ferredoxin", (1,)),
    ("cpd11621", "cpd11620"): ("ferredoxin", (1,)),
    ("cpd27735", "cpd28060"): ("thioredoxin", (2,)),
    ("cpd27005", "cpd27006"): ("ETF", (1, 2)),
    ("cpd42062", "cpd12576"): ("ETF", (1, 2)),
    ("cpd27744", "cpd28070"): ("flavoprotein", (1, 2)),
    ("cpd12264", "cpd12238"): ("flavoprotein", (1, 2)),
}
# Conjugate pairs in the AGD ionization state, not free-text compound names.
_PAIRS = {
    ("CHEBI:57540", "CHEBI:57945"): "NAD",
    ("CHEBI:58349", "CHEBI:57783"): "NADP",
    ("CHEBI:58210", "CHEBI:57618"): "FMN",
    ("CHEBI:57692", "CHEBI:58307"): "FAD",
    ("CHEBI:61683", "CHEBI:61682"): "UQ8",
    ("CHEBI:44027", "CHEBI:61684"): "MK8",
    ("CHEBI:15379", "CHEBI:16240"): "O2/H2O2",
    ("CHEBI:58297", "CHEBI:57925"): "GSSG/2GSH",
}


def _electrons(terms):
    delta = balance(terms)
    if delta.keys() - {"H", "charge"}:
        return None
    return Fraction(delta.get("H", 0)) - Fraction(delta.get("charge", 0))


@lru_cache(32768)
def _contains_carbon(graph):
    return any(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(graph).GetAtoms())


def _fixed(net, graphs, exclude):
    fixed = [(graphs[m], 0, q) for m, q in net.items()
             if m not in exclude and graphs[m] != "[H+]"]
    # Require carbon on both sides. Water, oxygen
    # and all cosubstrates remain in the signed signature.
    if {q > 0 for g, _, q in fixed if _contains_carbon(g)} != {False, True}:
        return None
    return signature(fixed)


def _pairs(db, graphs, forms):
    lookup = defaultdict(set)
    for mid, blob in db.execute("SELECT id,annotations FROM metabolite"):
        if mid in graphs:
            for cid in json.loads(blob)["cross_references"].get("chebi", ()):
                lookup[cid].add(graphs[mid])
    result = {}
    for (ox, red), name in _PAIRS.items():
        if len(lookup[ox]) != 1 or len(lookup[red]) != 1:
            continue
        a, b = next(iter(lookup[ox])), next(iter(lookup[red]))
        reduced_units = 2 if name == "GSSG/2GSH" else 1
        if _electrons([(*forms[a], -1), (*forms[b], reduced_units)]) != 2:
            raise ValueError(f"Carrier pair inconsistent: {name}")
        result[a, b] = (name, ox, red, reduced_units)
    return result


def _open_index(db, terms, graphs, forms, pairs):
    result = defaultdict(list)
    for rid, blob in db.execute("""
        SELECT id,annotations FROM reaction WHERE partition='metabolic'
        AND role_count=1 AND (lower_bound<>0 OR upper_bound<>0)
        AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0) ORDER BY id
    """):
        net = {m: Fraction(q) for _, m, _, q in terms[rid]}
        if len(net) != len(terms[rid]) or not net.keys() <= graphs.keys():
            continue
        mol = {graphs[m]: m for m in net}
        if len(mol) != len(net):
            continue
        for (a, b), (name, ox, red, reduced_units) in pairs.items():
            if a not in mol or b not in mol or net[mol[a]] * reduced_units != -net[mol[b]]:
                continue
            key = _fixed(net, graphs, {mol[a], mol[b]})
            if not key or balance([(*forms[graphs[m]], q) for m, q in net.items()]):
                continue
            annotations = json.loads(blob)
            sources = annotations.get("original_ids")
            if not sources:
                continue
            result[key].append((rid, name, ox, red, net[mol[a]],
                                {graphs[m]: q for m, q in net.items()}, sources))
    return result

def _inspect(row, gaps, terms, record, source, graphs, forms, index):
    detail = {"source": row["source_id"]}
    if row["partition"] != "metabolic" or len(gaps) != 2 or any(t[2] for t in terms):
        return "not_single_compartment_carrier_pair", detail, []
    ids = {r["compound_id"]: r["metabolite_id"] for r in gaps}
    pair = next((p for p in _ROLES if set(p) == ids.keys()), None)
    if not pair:
        return "not_registered_redox_roles", detail, []
    role, allowed = _ROLES[pair]
    ox, red = (ids[cid] for cid in pair)
    detail.update(role=role, oxidized=pair[0], reduced=pair[1])
    net = {m: Fraction(q) for _, m, _, q in terms}
    raw = _signed_slots(record, terms)
    if (len(raw) != len(net) or any(len(items) != 1 for items in raw.values())
            or not net[ox] or net[ox] != -net[red]):
        return "ambiguous_source_or_unpaired_carrier", detail, []
    fixed = {m: q for m, q in net.items() if m not in (ox, red)}
    changes = {}
    for m in fixed:
        cid = raw[m, 0][0][0]
        if m not in graphs:
            return "fixed_structure_unresolved", dict(detail, compound=cid), []
        state, proof = _form(source[cid][0], graphs[m], *source[cid][1:])
        if state not in {"identical", "verified_form"}:
            return "fixed_identity_unverified", dict(detail, compound=cid, issue=state), []
        if proof:
            changes[cid] = proof
    key = _fixed(fixed, graphs, set())
    if not key:
        return "no_distinct_carbon_core", detail, []
    e = _electrons([(*forms[graphs[m]], q) for m, q in fixed.items()])
    if e is None or e / net[ox] not in allowed:
        return "fixed_net_incompatible", dict(detail, electrons=str(e)), []
    detail.update(electrons=str(e), forms=changes)
    core = {graphs[m]: q for m, q in fixed.items()}
    links = []
    for child, name, a, b, qox, target, sources in index.get(key, ()):
        scale = target[key[0][0]] / core[key[0][0]]
        if e * scale != 2 * qox:
            continue
        proof = dict(detail, carrier=name, target_oxidized=a, target_reduced=b,
                     scale=str(scale), source_ids=sources, fixed={m: str(q) for m, q in fixed.items()},
                     target_Hplus=str(target.get("[H+]", 0)), original_Hplus=str(core.get("[H+]", 0)))
        links.append(dict(parent_id=row["reaction_id"], child_id=child,
                          basis="independent_redox_alternative", proof=json.dumps(proof)))
    return ("independent_equation" if links else "no_open_equation_with_fixed_net"), detail, links


def audit_carriers(root, base, out):
    out.mkdir(parents=True, exist_ok=False)
    gaps = defaultdict(list)
    for r in _rows(base / "trace/missing_terms.tsv"):
        gaps[r["reaction_id"]].append(r)
    todo = {r["reaction_id"]: r for r in _rows(base / "decisions.tsv")
            if not int(r["child_count"]) and r["reaction_id"] in gaps}
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(base / "molecules.tsv")
              if r["status"] == "ok"}
    terms = defaultdict(list)
    with closing(sqlite3.connect((base / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as db:
        source = {cid: (smi, f, z) for cid, smi, f, z in db.execute("""
            SELECT source_id,json_extract(decision,'$.source_smiles'),
            json_extract(decision,'$.source_formula'),json_extract(decision,'$.source_charge')
            FROM modelseed_compound_intake""")}
        forms = {graphs[m]: (f, z) for m, f, z in db.execute(
            "SELECT id,formula,charge FROM metabolite") if m in graphs}
        for rid, *term in db.execute("SELECT reaction_id,slot,metabolite_id,role,coefficient "
                                     "FROM reaction_term ORDER BY reaction_id,slot"):
            terms[rid].append(term)
        pairs = _pairs(db, graphs, forms)
        index = _open_index(db, terms, graphs, forms, pairs)
        decisions, links = [], []
        for rid, row in sorted(todo.items()):
            record = json.loads(db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                           (row["source_id"],)).fetchone()[0])
            reason, detail, hits = _inspect(row, gaps[rid], terms[rid], record, source, graphs, forms, index)
            decisions.append(dict(parent_id=rid, reason=reason, detail=json.dumps(detail)))
            links.extend(hits)
    _export(out / "decisions.tsv", ("parent_id", "reason", "detail"), decisions)
    _export(out / "links.tsv", ("parent_id", "child_id", "basis", "proof"), links)
    return dict(reasons=dict(Counter(r["reason"] for r in decisions)), links=len(links),
                carriers=sorted(v[0] for v in pairs.values()), cores=len(index))
