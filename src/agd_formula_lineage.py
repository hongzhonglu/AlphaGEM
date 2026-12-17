"""Read back all concrete children from their original slots, without the builder."""

from collections import defaultdict
from contextlib import closing
from fractions import Fraction
from functools import lru_cache
import json
import re
from pathlib import Path
import sqlite3

from rdkit import Chem, rdBase


def _terms(db, extra=()):
    columns = defaultdict(list)
    ids = set(extra)
    ids.update(rid for rid, in db.execute(
        "SELECT parent_id FROM generic_instance UNION SELECT child_id FROM generic_instance"))
    for rid, slot, mid, role, coeff in db.execute(
            "SELECT reaction_id,slot,metabolite_id,role,coefficient FROM reaction_term "
            "ORDER BY reaction_id,slot"):
        if rid in ids:
            columns[rid].append((slot, mid, role, coeff))
    return columns


def _graph_reader(db):
    @lru_cache(None)
    def graph(mid):
        row = db.execute("SELECT annotations FROM metabolite WHERE id=?", (mid,)).fetchone()
        if not row:
            raise ValueError(f"Unknown metabolite: {mid}")
        obj = json.loads(row[0])
        original = obj["source_members"][obj["representative_legacy_id"]]
        raw = original["cross_references"].get("smiles")
        if isinstance(raw, list):
            raw = raw[0] if len(raw) == 1 else None
        params = Chem.SmilesParserParams()
        params.parseName = params.allowCXSMILES = False
        mol = Chem.MolFromSmiles(raw, params) if raw else None
        if not mol or len(Chem.GetMolFrags(mol)) != 1 or any(not a.GetAtomicNum() for a in mol.GetAtoms()):
            raise ValueError(f"Unresolved molecular identity: {mid}")
        return Chem.MolToSmiles(mol, isomericSmiles=True)
    return graph


def _replay(parent, child, proof, graph, proton, source_ids):
    substitutions = dict(proof["substitutions"])
    roles = {role for _, _, role, _ in parent}
    expected = {}
    for slot, mid, role, coef in parent:
        if str(slot) in substitutions:
            replacement = substitutions.pop(str(slot))
            if replacement["generic"] != mid or source_ids.get(replacement["compound"]) != mid:
                raise ValueError("Wrong generic slot identity")
            mid = replacement["specific"]
        key = (graph(mid), role)
        if key in expected:
            raise ValueError("Duplicate assigned structure at one role")
        expected[key] = Fraction(coef)
    if substitutions:
        raise ValueError("Unknown parent slot")
    for site, change in proof.get("local_protons", {}).items():
        if site not in {str(role) for role in roles}:
            raise ValueError("Unknown proton compartment")
        key = (graph(proton), int(site))
        expected[key] = expected.get(key, 0) + Fraction(change)
        if not expected[key]:
            del expected[key]
    actual = {(graph(m), role): Fraction(q) for _, m, role, q in child}
    if len(actual) != len(child) or not expected or not proof["alignment"]:
        raise ValueError("Missing alignment or repeated child slot")
    for mapping in proof["alignment"]:
        perm = mapping["parent_to_child_role"]
        scale = Fraction(mapping["signed_scale"])
        if (not scale or roles != set(range(len(perm))) or set(perm) != roles
                or {r for g, r in actual} != roles):
            raise ValueError("Invalid permutation, scale or compartment loss")
        projected = {(g, perm[r]): scale*q for (g, r), q in expected.items()}
        if projected != actual:
            raise ValueError("Whole equation differs after local proton and role mapping")


def _retention(old, db):
    prior = {(parent, child): origin for parent, child, origin in old.execute(
        "SELECT parent_id,child_id,origin FROM generic_instance")}
    seen = {(parent, child): origin for parent, child, origin in db.execute(
        "SELECT parent_id,child_id,origin FROM generic_instance")}
    withdrawals = set()
    if db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='generic_retraction'").fetchone():
        for pid, cid, reason in db.execute("SELECT parent_id,child_id,reason FROM generic_retraction"):
            pair = pid, cid
            if (pair not in prior or pair in seen or pair in withdrawals
                    or not isinstance(reason, str) or not reason.strip()):
                raise ValueError(f"Invalid or overlapping retraction: {pair}")
            withdrawals.add(pair)
    for pair, origin in prior.items():
        if pair not in withdrawals and seen.get(pair) != origin:
            raise ValueError(f"Lost or altered baseline parent-child link: {pair}")
    active_children = {c for p, c in seen}
    derived = {c for (p, c), origin in prior.items() if origin == "derived_closed"}
    retired = derived - active_children
    live = {rid for rid, in db.execute("SELECT id FROM reaction")}
    if retired & live:
        raise ValueError(f"Orphaned derived reaction was retained or reused: {min(retired & live)}")
    retained = {c for p, c in prior} - retired
    if not retained <= live:
        raise ValueError(f"Lost retained child: {min(retained - live)}")
    return dict(retained_pairs=len(prior) - len(withdrawals), retracted_pairs=len(withdrawals),
                retired_children=len(retired), new_pairs=len(seen.keys() - prior.keys())), retained, retired


def verify_lineage(base: Path, master: Path) -> dict:
    """Verify every recorded alignment and check retention of the previous release."""
    before = Path(base)
    if before.is_dir():
        before = before / "alphagem_master.sqlite"

    def readonly(path):
        return closing(sqlite3.connect(Path(path).resolve(strict=True).as_uri() + "?mode=ro", uri=True))

    with readonly(before) as old, readonly(master) as db, rdBase.BlockLogs():
        counts, retained, retired = _retention(old, db)
        previous, current = _terms(old), _terms(db, retained | retired)
        if retired & current.keys():
            raise ValueError("Orphaned terms remain for retired child")
        for child in retained:
            if not previous.get(child) or current.get(child) != previous[child]:
                raise ValueError(f"Missing or changed baseline child: {child}")
        supplied = {cid: mid for cid, mid, formula in db.execute(
            "SELECT source_id,metabolite_id,json_extract(decision,'$.source_formula') "
            "FROM modelseed_compound_intake")
            if cid == "cpd00067" or re.search(r"R(?![a-z])", formula or "")}
        graph, proton = _graph_reader(db), supplied["cpd00067"]
        del supplied["cpd00067"]  # Only source R groups may be replaced.
        if graph(proton) != "[H+]":
            raise ValueError("Unverified proton reference")
        seen, corrected, alignments = set(), 0, 0
        for pid, cid, text in db.execute("SELECT parent_id,child_id,proof FROM generic_instance"):
            proof = json.loads(text)
            try:
                _replay(current[pid], current[cid], proof, graph, proton, supplied)
            except (KeyError, ValueError, TypeError, IndexError, ZeroDivisionError) as err:
                raise ValueError(f"Failed lineage verification {pid} -> {cid}: {err}") from err
            seen.add((pid, cid))
            corrected += bool(proof.get("local_protons"))
            alignments += len(proof["alignment"])
        return dict(**counts, unchanged_old_children=len(retained), replayed_pairs=len(seen),
                    local_proton_pairs=corrected, checked_alignments=alignments)
