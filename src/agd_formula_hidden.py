"""Recover hidden ModelSEED R slots without changing any adopted AGD form."""

from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase

from .agd_ez_index import _molecule
from .agd_formula_graph import pattern, unresolved_stereo
from .agd_formula_residual import _replay
from .agd_formula_trace import (
    _AGD_MANIFEST, _SEED_MANIFEST, _MASTER, _check, _kind, _snapshot, _write,
)
from .plmsearch_pipeline import file_sha256


_ANNOTATION = "new_independent_annotation_only"
_BALANCED = "new_independent_balanced"


def _resolve(source, target, formula, charge):
    status, graph = _molecule(target)[1], None
    if status != "wildcard":
        return ("specific_target_conflict" if status == "ok" else "target_" + status), None
    st, source_graph = pattern(source["smiles"], source["formula"], source["charge"])
    if st != "ok":
        return "source_" + st, None
    mol = Chem.MolFromSmiles(target)
    count = sum(a.GetAtomicNum() == 0 for a in mol.GetAtoms())
    restored = formula + "R" + (str(count) if count > 1 else "")
    status, graph = pattern(target, restored, str(charge))
    if status != "ok":
        return "target_" + status, None
    original = Chem.MolFromSmiles(source_graph)
    if unresolved_stereo(original) or unresolved_stereo(mol):
        return "unresolved_stereo", None
    proof = dict(adopted_template=restored, adopted_charge=charge, adopted_smiles=graph)
    if graph == source_graph:
        return "same_template", proof
    edit = _replay(original, Chem.MolFromSmiles(graph))
    if edit and edit["forward"] and edit["reverse"]:
        return "verified_proton_form", dict(**proof, edit=edit)
    return "different_generic_core", None


def _templates(db, snapshot):
    data = {}
    rows = db.execute("""
        SELECT i.source_id,i.metabolite_id,i.decision,m.formula,m.charge,m.annotations
        FROM modelseed_compound_intake i JOIN metabolite m ON m.id=i.metabolite_id
        WHERE m.formula IS NOT NULL ORDER BY i.source_id""")
    for cid, mid, raw, adopted, q, annotation in rows:
        name, formula, charge, smiles = snapshot[cid]
        if _kind(formula) != "R":
            continue
        ledger = json.loads(raw)
        if (formula, charge, smiles, mid, adopted, q) != tuple(ledger[k] for k in (
                "source_formula", "source_charge", "source_smiles", "target", "adopted_formula", "adopted_charge")):
            raise ValueError(f"Unexpected source or adopted form: {cid}")
        meta = json.loads(annotation)
        refs = meta["source_members"][meta["representative_legacy_id"]]["cross_references"]
        graph = refs.get("smiles")
        if isinstance(graph, list):
            graph = graph[0] if len(graph) == 1 else None
        source = dict(metabolite_id=mid, compound_id=cid, kind="R", formula=formula, charge=charge,
                      smiles=smiles if smiles != "null" else "", source_name=name,
                      formula_raw=formula, rule=ledger["rule"])
        with rdBase.BlockLogs():
            decision, proof = _resolve(source, graph, adopted, q)
        audit = dict(decision=decision, adopted_formula=adopted, adopted_charge=q, target_smiles=graph,
                     proof=json.dumps(proof, sort_keys=True) if proof else "")
        data[cid] = (source, audit)
    return data


def _slots(d, terms, proton):
    by_site = defaultdict(list)
    net = Counter()
    for piece in re.split(r";(?=[^;:]+:cpd\d+:\d+:)", d["source_stoichiometry"]):
        q, cid, site, _ = piece.split(":", 3)
        key = (d["compound_links"][cid], d["roles"].index(site))
        by_site[key].append((cid, site, q))
        net[key] += Fraction(q)
    # Existing balanced rows may contain previously recorded compartment-specific
    # H+ corrections. Replay them only to verify the old column, never to infer R.
    for site, q in d.get("per_role_proton_correction", {}).items():
        net[proton, int(site)] += Fraction(q)
    projected = {(mid, role): Fraction(q) for _, mid, role, q in terms}
    if (len(projected) != len(terms) or projected != {k: q for k, q in net.items() if q}
            or sorted((m, role, q) for _, m, role, q in terms) != sorted(tuple(t) for t in d["normalized_terms"])):
        raise ValueError(f"Unexpected source coefficient or role in {d['target']}")
    return by_site


def _audit(db, snapshot, templates, stage):
    terms = defaultdict(list)
    for rid, slot, mid, role, q in db.execute("""
            SELECT t.* FROM reaction_term t JOIN modelseed_annotation_intake i USING(reaction_id)
            WHERE i.outcome IN (?,?) ORDER BY reaction_id,slot""", (_ANNOTATION, _BALANCED)):
        terms[rid].append((slot, mid, role, q))
    (proton,), = db.execute("""
        SELECT m.id FROM metabolite m JOIN modelseed_compound_intake i ON m.id=i.metabolite_id
        WHERE i.source_id='cpd00067' AND m.formula='H' AND m.charge=1""")
    accepted, rejected, audits = [], [], []
    valid, excluded = defaultdict(set), defaultdict(set)
    scanned = Counter()
    for rid, sid, outcome, raw in db.execute("""
            SELECT reaction_id,source_id,outcome,details FROM modelseed_annotation_intake
            WHERE outcome IN (?,?) ORDER BY reaction_id""", (_ANNOTATION, _BALANCED)):
        d = json.loads(raw)
        if (sid != d["source_group_representative"] or rid != d["target"]
                or snapshot[sid] != (d["source_equation"], d["source_stoichiometry"])):
            raise ValueError(f"Source ID or equation changed: {sid}")
        scanned[outcome] += 1
        slots = _slots(d, terms[rid], proton)
        numbers = {(m, r): (i, q) for i, m, r, q in terms[rid]}
        for (mid, role), entries in slots.items():
            for cid, site, q in entries:
                if cid not in templates:
                    continue
                source, audit = templates[cid]
                if source["metabolite_id"] != mid:
                    raise ValueError(f"Source compound mismatch: {sid}/{cid}")
                slot, coefficient = numbers.get((mid, role), ("", "0"))
                row = dict(reaction_id=rid, source_id=sid, slot=slot, role=role, coefficient=coefficient,
                           source_role=site, source_coefficient=q, **source)
                if len(entries) != 1 or Fraction(coefficient) != Fraction(q):
                    audit = dict(audit, decision="merged_or_cancelled_slot", proof="")
                audits.append(dict(**row, original_status=outcome, **audit))
                if audit["proof"]:
                    valid[outcome].add(rid)
                    accepted.append(row)
                else:
                    excluded[outcome].add(rid)
                    rejected.append(audits[-1])
    if sum(scanned.values()) != len(terms):
        raise ValueError("Incomplete ModelSEED independent equation inventory")
    _write(stage, "hidden_slots.tsv", accepted)
    _write(stage, "hidden_rejected.tsv", rejected)
    _write(stage, "hidden_audit.tsv", audits)
    return dict(scanned=dict(scanned), hidden_slots=len(audits),
                hidden_source_compounds=len({r["compound_id"] for r in audits}),
                accepted_slots=len(accepted), rejected_slots=len(rejected),
                accepted_parents={k: len(v) for k, v in valid.items()},
                rejected_parents={k: len(v) for k, v in excluded.items()},
                mixed_parents={k: len(v & excluded[k]) for k, v in valid.items()},
                outcomes=dict(Counter(r["decision"] for r in audits)))


def audit_hidden(root: Path, base: Path, out: Path) -> dict:
    base, out = Path(base), Path(out)
    source = Path(root) / "var/reaction-integration"
    raw = source / "modelseed-2026/raw"
    seed = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_bytes())
    original = source / "full/alphagem-agd-id-v2.7"
    manifest = json.loads(_check(original / "summary.json", _AGD_MANIFEST).read_bytes())
    master = _check(original / _MASTER, manifest["output_sha256"][_MASTER])
    if json.loads((base / "summary.json").read_bytes())["trace"]["input_sha256"][_MASTER] != file_sha256(master):
        raise ValueError("Hidden-slot and baseline AGD releases disagree")
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temp, closing(sqlite3.connect(
            master.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        stage = Path(temp) / "hidden"
        stage.mkdir()
        templates = _templates(db, _snapshot(raw, seed, "compound", ("name", "formula", "charge", "smiles")))
        result = _audit(db, _snapshot(raw, seed, "reaction", ("equation", "stoichiometry")), templates, stage)
        with (base / "trace/missing_terms.tsv").open() as reference, (stage / "hidden_slots.tsv").open() as produced:
            if reference.readline() != produced.readline():
                raise ValueError("Hidden slots and baseline trace use different columns")
        result["output_sha256"] = {p.name: file_sha256(p) for p in sorted(stage.glob("*.tsv"))}
        (stage / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
        stage.rename(out)
    return result
