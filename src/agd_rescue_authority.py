"""Verify explicit ModelSEED → Rhea family → named ChEBI children → AGD links.

Only references from the original source equation count. A parent is not a
reaction synonym, and the child retains its own EC, bounds and compartments.
An external classification can identify a concrete child even when direct
R-group cutting fails, but cannot excuse a changed fixed molecule.
"""
from collections import Counter, defaultdict, deque
import csv
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ec_evidence import _edges, _RDF_SHA
from .agd_ec_substitution import _ontology, _CHEBI, _CHEBI_SHA
from .agd_ez_index import _composition, canonical_smiles
from .agd_formula_graph import _query, pattern
from .agd_formula_join import balance, signature
from .agd_formula_residual import _form, _replay
from .agd_formula_trace import _check, _rows, _signed_slots, _snapshot, _SEED_MANIFEST
from .agd_reaction_database import AGDReactionDatabase
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA, _audit_index, resolve_rhea
from .plmsearch_pipeline import file_sha256


_R3 = "6a04dddba447c592dd98ffb57b0ed21bd78c5de06e24143f2d712dea5915e25b"
_PROTON = "CHEBI:15378"


def _aliases(raw, snapshot, kind, namespace):
    path = f"Biochemistry/Aliases/Unique_ModelSEED_{kind}_Aliases.txt"
    digest, = [item["sha256"] for item in snapshot["files"] if item["path"] == path]
    mapping = defaultdict(set)
    for row in _rows(_check(raw / path, digest), csv.QUOTE_NONE):
        if row["Source"] == namespace:
            mapping[row["ModelSEED ID"]].add(row["External ID"])
    return mapping


def _inputs(root, base):
    summary = json.loads(_check(base / "summary.json", _R3).read_text())
    for name in ("alphagem_master.sqlite", "decisions.tsv", "trace/missing_reactions.tsv",
                 "trace/missing_terms.tsv", "molecules.tsv"):
        _check(base / name, summary["output_sha256"][name])
    pending = {r["reaction_id"]: r for r in _rows(base / "decisions.tsv") if r["child_count"] == "0"}
    cohort = {}
    for row in _rows(base / "trace/missing_reactions.tsv"):
        rid = row["reaction_id"]
        if rid in pending:
            if rid in cohort or pending[rid]["source_id"] != row["source_id"]:
                raise ValueError("Ambiguous parent: " + rid)
            cohort[rid] = row
    if len(cohort) != 16186:
        raise ValueError("Incomplete R3 cohort")
    raw = root / "var/reaction-integration/modelseed-2026/raw"
    meta = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_text())
    compounds = _snapshot(raw, meta, "compound", ("name", "formula", "charge", "smiles"))
    reactions = _snapshot(raw, meta, "reaction", ("equation", "stoichiometry"))
    for row in cohort.values():
        if reactions[row["source_id"]] != (row["source_equation"], row["source_stoichiometry"]):
            raise ValueError("Source equation mismatch: " + row["source_id"])
    refs = _aliases(raw, meta, "Reaction", "Rhea")
    classes = _aliases(raw, meta, "Compound", "ChEBI")
    ledger = root / _AUDIT_FILE
    info = ledger.stat()
    records = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    edges = defaultdict(list)
    wanted = set()
    for parent, child, sign in _edges(root):
        edges[parent["master_id"]].append((child, sign))
        for reaction in (parent, child):
            wanted.update(p["accession"] for p in reaction["participants"])
    wanted.update("CHEBI:" + k for ids in classes.values() for k in ids)
    with AGDReactionDatabase(base / "alphagem_master.sqlite") as database:
        wanted.update(key for key, in database.db.execute("""
            SELECT j.value FROM metabolite m,
            json_each(m.annotations, '$.cross_references.chebi') j WHERE formula IS NOT NULL"""))
    parents, smiles = _ontology(root / _CHEBI, wanted)
    return cohort, refs, records, edges, compounds, classes, parents, smiles


def _catalogue(db, base):
    """Deduplicate against all structurally verified single-role equations."""
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(base / "molecules.tsv")
              if r["status"] == "ok"}
    columns = defaultdict(list)
    for rid, mid, site, q in db.execute(
        "SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term "
        "JOIN reaction ON reaction_id=id WHERE partition='metabolic' AND role_count=1"
    ):
        columns[rid].append((graphs.get(mid), site, Fraction(q)))
    identities = defaultdict(list)
    for rid, terms in columns.items():
        if all(graph for graph, _, _ in terms):
            key = signature(terms)
            if key:
                identities[key].append(rid)
    return graphs, identities


def _class_graph(text, formula, charge):
    """Internal linkers may identify the *same* published class, never a cut.

    The R3 graph cutter requires terminal single bonds. For an explicit
    Rhea subclass we compare the intact parent graphs and never synthesize
    a child by interpreting a bridging or double-bonded wildcard.
    """
    status, graph = pattern(text, formula, charge)
    if status != "nonterminal_or_nonsingle":
        return status, graph
    mol = Chem.MolFromSmiles(text)
    if any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
           or (not a.GetAtomicNum() and a.GetFormalCharge()) for a in mol.GetAtoms()):
        return "unsupported_graph", ""
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol)).replace("*", "R")
    if not _composition(formula) or _composition(actual) != _composition(formula):
        return "graph_formula_conflict", ""
    if charge in ("", None) or Chem.GetFormalCharge(mol) != Fraction(charge):
        return "graph_charge_conflict", ""
    return "ok", Chem.MolToSmiles(mol)


@lru_cache(maxsize=4096)
def _identity(compound, graph, formula, charge, generic):
    _, original, z, raw = compound
    if not graph or not _composition(formula) or not _composition(original):
        return "no_structure_or_composition", None
    if not generic:
        status, proof = _form(raw, canonical_smiles(graph), original, z)
        return ("ok" if status in ("identical", "verified_form") else status), proof
    reason, first = _class_graph(raw, original, z)
    if not first:
        return "generic_source_" + reason, None
    reason, last = _class_graph(graph, formula, charge)
    if not last:
        return "generic_parent_" + reason, None
    if first == last:
        return "ok", None
    proof = _replay(Chem.MolFromSmiles(first), Chem.MolFromSmiles(last))
    if not proof:
        return "generic_graph_conflict", None
    return "ok", dict(source=first, target=last, **proof)


def _parent(source, parent, slots, compounds, classes, smiles):
    """Allow H+ compensation only for proven and reversible per-atom edits."""
    if (source["partition"] != "metabolic" or parent["source_transport"]
            or parent["known_source_locations"]):
        return "topology_required", {}
    if (parent["source_parse_issues"] or not parent["source_balance"]
            or set(parent["chemistry_issues"]) - {
                "missing_or_unsupported_composition", "nonconcrete_participant"}):
        return "parent_source_chemistry", {}
    terms = parent["participants"]
    by_id = {t["accession"]: t for t in terms}
    if len(terms) != len(by_id) or any(role or len(v) != 1 for (_, role), v in slots.items()):
        return "source_slot_collision", {}
    signed = {cid: Fraction(q) for values in slots.values() for cid, _, q in values}
    if len(signed) != len(slots) or 0 in signed.values():
        return "invalid_source_terms", {}
    source_terms = [(compounds[cid][1], compounds[cid][2], q) for cid, q in signed.items()]
    proton = by_id.pop(_PROTON, None)
    hp = Fraction(proton["signed_coefficient"]) if proton else Fraction(0)
    hs = signed.pop("cpd00067", Fraction(0))
    if (hs and ("15378" not in classes.get("cpd00067", ())
                or compounds["cpd00067"][1:] != ("H", "1", "[H+]"))):
        return "ambiguous_source_proton", {}
    if hp and (proton["formula"], proton["charge"], smiles.get(_PROTON)) != ("H", "1", "[H+]"):
        return "ambiguous_parent_proton", {}
    if len(signed) != len(by_id):
        return "source_slot_count", {}
    mapping, edits, scales, contexts = {}, {}, set(), {}
    for cid, q in signed.items():
        choices = {"CHEBI:" + c for c in classes.get(cid, ())} & by_id.keys()
        if len(choices) != 1:
            return "source_class_not_unique", dict(compound=cid, choices=sorted(choices))
        key = choices.pop()
        t = by_id[key]
        if not t["inchikey"]:
            contexts[cid] = dict(source_name=compounds[cid][0], family_name=t["name"],
                                 class_from_equation=key, declared_classes=sorted(classes[cid]))
        reason, proof = _identity(compounds[cid], smiles.get(key), t["formula"], t["charge"],
                                  not t["inchikey"])
        if reason != "ok":
            return reason, dict(compound=cid, chebi=key)
        if proof:
            edits[cid] = proof
        mapping[cid] = key
        scales.add(Fraction(t["signed_coefficient"]) / q)
    if set(mapping.values()) != by_id.keys() or len(scales) != 1 or 0 in scales:
        return "source_not_bijective_or_inconsistent_scale", {}
    scale = scales.pop()
    dh = sum(signed[cid] * (Fraction(by_id[k]["charge"]) - Fraction(compounds[cid][2]))
             for cid, k in mapping.items())
    if hp != scale * (hs - dh):
        return "unexplained_proton_delta", dict(source=str(hs), parent=str(hp), graph_delta=str(dh))
    delta = balance(source_terms)
    if delta:
        return "source_imbalance", delta
    delta = balance((t["formula"], t["charge"], Fraction(t["signed_coefficient"])) for t in terms)
    if delta:
        return "parent_imbalance", delta
    return "ok", dict(scale_parent_vs_seed=str(scale), chebi_mapping=mapping, edits=edits,
                      generic_context=contexts,
                      source_protons=str(hs), parent_protons=str(hp), graph_delta=str(dh))


def _path(child, parent, parents):
    """Named is-a edges only. Return a deterministic shortest proof."""
    seen = {child}
    todo = deque([(child,)])
    while todo:
        path = todo.popleft()
        for ancestor in sorted(parents.get(path[-1], ())):
            if ancestor in seen:
                continue
            if ancestor == parent:
                return (*path, ancestor)
            seen.add(ancestor)
            todo.append((*path, ancestor))
    return None


def _descendant(parent, child, sign, parents):
    if child["rhea_status"] != "Approved" or not child["complete_structure"]:
        return "unapproved_or_incomplete_child", {}
    if child["source_transport"] or child["known_source_locations"]:
        return "child_topology_required", {}
    terms = child["participants"]
    targets = {t["accession"]: t for t in terms}
    if len(terms) != len(targets) or len(terms) != len(parent["participants"]):
        return "child_slot_count", {}
    paths = {}
    for p in parent["participants"]:
        key = p["accession"]
        q = Fraction(p["signed_coefficient"])
        if p["inchikey"]:
            same = targets.get(key)
            if not same or any(same[k] != p[k] for k in ("formula", "charge", "inchikey")):
                return "child_fixed_identity", dict(chebi=key)
            if Fraction(same["signed_coefficient"]) * sign != q:
                return "child_fixed_coefficient", dict(chebi=key)
            paths[key] = (key,)
        else:
            choices = [path for target, term in targets.items()
                       if Fraction(term["signed_coefficient"]) * sign == q
                       and (path := _path(target, key, parents))]
            if len(choices) != 1:
                return "child_no_unique_is_a", dict(chebi=key, paths=choices)
            paths[key] = choices[0]
    if {path[0] for path in paths.values()} != targets.keys():
        return "child_slot_collision", {}
    if all(len(path) == 1 for path in paths.values()):
        return "no_class_change", {}
    if any(not _composition(t["formula"]) or t["charge"] is None for t in terms):
        return "child_composition", {}
    delta = balance((t["formula"], t["charge"], Fraction(t["signed_coefficient"])) for t in terms)
    if delta:
        return "child_imbalance", delta
    return "ok", dict(chebi_paths=paths, direction=sign)


def _resolve(root, database, child, smiles, graphs, identities):
    result = resolve_rhea(database, child["master_id"], resource_root=root)
    if result["status"] != "resolved" or result["equation_check"] != "verified":
        return result["reason"], dict(check=result["equation_check"])
    rid = result["reaction_id"]
    column = []
    for t in result["source_terms"]:
        graph = canonical_smiles(smiles.get("CHEBI:" + t["chebi"]))
        if not graph or graphs.get(t["metabolite_id"]) != graph:
            return "agd_child_graph_mismatch", dict(chebi=t["chebi"], metabolite=t["metabolite_id"])
        column.append((graph, 0, Fraction(t["coefficient"])))
    key = signature(column)
    if key is None or identities.get(key) != [rid]:
        return "agd_child_not_unique", dict(matches=identities.get(key, []))
    return "ok", dict(child_id=rid, scale_agd_vs_child=result["scale_agd_vs_source"],
                      terms=result["source_terms"])


def _transport_index(db, graphs, smiles):
    """Index only strict, unique equations carrying a species between two roles."""
    structures, composition = {}, {}
    for mid, formula, charge, refs in db.execute("""
        SELECT id,formula,charge,json_extract(annotations,'$.cross_references.chebi')
        FROM metabolite WHERE formula IS NOT NULL
    """):
        if mid not in graphs:
            continue
        composition[mid] = (formula, charge)
        ids = json.loads(refs or "[]")
        structures[mid] = sorted({key for key in ids if key in smiles})
    columns = defaultdict(list)
    for rid, mid, site, q in db.execute("""
            SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term
            JOIN reaction ON reaction_id=id WHERE partition='transport' AND role_count=2"""):
        columns[rid].append((mid, site, Fraction(q)))
    keys, by_key = {}, defaultdict(list)
    for rid, terms in columns.items():
        if not all(mid in graphs for mid, _, _ in terms):
            continue
        key = signature([(graphs[mid], site, q) for mid, site, q in terms])
        if key:
            keys[rid] = key
            by_key[key].append(rid)
    candidates = defaultdict(list)
    for rid, in db.execute("""
        SELECT id FROM reaction WHERE partition='transport' AND role_count=2
        AND (lower_bound<>0 OR upper_bound<>0)
        AND coalesce(json_extract(annotations,'$.annotation_only'),0)=0 ORDER BY id"""):
        if rid not in keys or by_key[keys[rid]] != [rid]:
            continue
        terms = columns[rid]
        if balance((*composition[mid], q) for mid, _, q in terms):
            continue
        for mid, role, q in terms:
            if role != 0 or (mid, 1, -q) not in terms:
                continue
            for key in structures[mid]:
                if canonical_smiles(smiles[key]) == graphs[mid]:
                    candidates[len(terms), key].append((rid, mid, terms))
    return candidates


def _coupling(source, target, moved, terms, graphs, compounds):
    """Prove a role permutation and a single signed scale without dropping H+."""
    proofs = []
    for roles in ((0, 1), (1, 0)):
        (cid, role, q), = [t for t in source if t[0] == moved and t[1] == 0]
        scale, = [v / q for m, site, v in terms if m == target and site == roles[role]]
        delta, used, edits = Counter(), set(), {}
        for cid, role, q in source:
            matches = []
            for mid, site, coeff in terms:
                if roles[role] != site or q * scale != coeff:
                    continue
                if cid == moved:
                    if mid == target:
                        matches.append((mid, None))
                    continue
                if mid == target:
                    continue
                _, formula, charge, raw = compounds[cid]
                status, proof = _form(raw, graphs[mid], formula, charge)
                if status in ("identical", "verified_form"):
                    matches.append((mid, proof))
            if len(matches) != 1:
                break
            mid, proof = matches[0]
            used.add((mid, roles[role]))
            if proof:
                edits[cid] = proof
                delta[role] += q * sum(dh for _, _, _, dh in proof["forward"])
        else:
            if len(used) == len(source) == len(terms) and not any(delta.values()):
                proofs.append(dict(roles=roles, scale=str(scale), edits=edits))
    # A pure two-site move has two equivalent descriptions. They make no
    # physiological direction claim; retain both and the existing bounds.
    return proofs


def _transport(row, record, gaps, data, index, graphs):
    _, _, _, _, compounds, classes, parents, smiles = data
    sid = row["source_id"]
    detail = dict(source_id=sid)
    if len(gaps) != 2 or len({r["compound_id"] for r in gaps}) != 1:
        return "transport_not_single_carried_class", detail, []
    moved = gaps[0]["compound_id"]
    if len(classes.get(moved, ())) != 1:
        return "transport_no_unique_class", detail, []
    parent = "CHEBI:" + next(iter(classes[moved]))
    detail.update(compound=moved, chebi=parent)
    _, formula, z, raw = compounds[moved]
    core = pattern(raw, formula, z)[1]
    if not core or core != pattern(smiles.get(parent), formula, z)[1]:
        return "transport_class_graph_conflict", detail, []
    slots = _signed_slots(record, [(i, *t) for i, t in enumerate(record["normalized_terms"])])
    if any(len(values) != 1 for values in slots.values()):
        return "transport_slot_collision", detail, []
    source = [(cid, role, Fraction(q)) for (_, role), values in slots.items() for cid, _, q in values]
    carried = [(role, q) for cid, role, q in source if cid == moved]
    if ({r for _, r, _ in source} != {0, 1} or {r for r, _ in carried} != {0, 1}
            or len(carried) != 2 or sum(q for _, q in carried) or any(not q for _, _, q in source)):
        return "transport_cargo_not_preserved", detail, []
    if any(not _composition(compounds[cid][1]) for cid, _, _ in source):
        return "transport_source_missing_composition", detail, []
    if balance((*compounds[cid][1:3], q) for cid, _, q in source):
        return "transport_source_imbalance", detail, []
    links = {}
    query, _ = _query(core)
    for (n, key), hits in sorted(index.items()):
        if n != len(source) or not (path := _path(key, parent, parents)):
            continue
        for rid, mid, terms in hits:
            if not Chem.MolFromSmiles(graphs[mid]).HasSubstructMatch(query, useChirality=True):
                continue
            proof = _coupling(source, mid, moved, terms, graphs, compounds)
            if not proof:
                continue
            if rid in links:
                raise ValueError("Ambiguous transport cargo evidence: " + rid)
            evidence = dict(detail, chebi_path=path, alignments=proof, metabolite_id=mid,
                            source_terms=[(cid, r, str(q)) for cid, r, q in source],
                            terms=[(m, r, str(q)) for m, r, q in terms])
            links[rid] = dict(parent_id=row["reaction_id"], child_id=rid,
                              basis="chebi_transport", proof=json.dumps(evidence, sort_keys=True))
    return ("verified" if links else "transport_no_verified_equation"), dict(
        detail, linked=sorted(links)), list(links.values())


def _evaluate(root, database, source, record, data, graphs, identities):
    _, refs, records, edges, compounds, classes, parents, smiles = data
    sid = source["source_id"]
    ids = sorted(refs.get(sid, ()))
    report = dict(source_id=sid, rhea_aliases=ids)
    if not ids:
        return "no_rhea_alias", report, []
    if any(i not in records for i in ids):
        return "unknown_rhea_accession", report, []
    masters = sorted({records[i]["master_id"] for i in ids})
    report["masters"] = masters
    if len(masters) != 1:
        return "ambiguous_parent", report, []
    master, = masters
    parent = records[master]
    if parent["rhea_status"] != "Approved":
        return "unapproved_parent", report, []
    if not edges.get(master):
        reason = "concrete_alias_without_family_edge" if parent["complete_structure"] else "no_subclass_edge"
        return reason, report, []
    report["child_count"] = len(edges[master])
    if not any(c["rhea_status"] == "Approved" and c["complete_structure"] for c, _ in edges[master]):
        return "no_approved_concrete_child", report, []
    if set(parent["ec"]) - set(record["ec"]):
        return "source_ec_conflict", dict(report, parent_ec=parent["ec"], source_ec=record["ec"]), []
    reaction = database.get_reaction(source["reaction_id"])
    slots = _signed_slots(record, [(t["slot"], t["metabolite_id"], t["role"], str(t["coefficient"]))
                                    for t in reaction["terms"]])
    status, witness = _parent(source, parent, slots, compounds, classes, smiles)
    if status != "ok":
        return status, dict(report, check=witness), []
    report["parent"] = witness
    rejected, links = {}, []
    for child, sign in edges[master]:
        child_master = child["master_id"]
        reason, proof = _descendant(parent, child, sign, parents)
        if (reason == "ok" and record["ec"] and child["ec"]
                and set(child["ec"]) - set(record["ec"])):
            reason = "child_ec_conflict"
            proof = dict(source_ec=record["ec"], child_ec=child["ec"])
        if reason == "ok":
            reason, result = _resolve(root, database, child, smiles, graphs, identities)
            if reason != "ok":
                proof = result
        if reason != "ok":
            rejected[child_master] = dict(reason=reason, check=proof)
            continue
        evidence = dict(source_id=sid, rhea_parent=master, rhea_child=child_master, parent=witness,
                        parent_ec=parent["ec"], child_ec=child["ec"], **proof, **result)
        links.append(dict(parent_id=source["reaction_id"], child_id=result["child_id"],
                          basis="rhea_subclass_chebi", proof=json.dumps(evidence, sort_keys=True)))
    if len({r["child_id"] for r in links}) != len(links):
        raise ValueError("Non-unique Rhea child source in family " + master)
    report.update(linked=[r["child_id"] for r in links], rejected=rejected)
    return ("verified" if links else "all_children_rejected"), report, links


def audit_authority(root: Path, base: Path, out: Path) -> dict:
    """Write one decision per R3 gap and one proof per verified family member."""
    data = _inputs(root, base)
    cohort, refs, records, edges, *_ = data
    decisions, links = [], []
    gaps = defaultdict(list)
    for row in _rows(base / "trace/missing_terms.tsv"):
        gaps[row["reaction_id"]].append(row)
    unique_classes = Counter()
    with AGDReactionDatabase(base / "alphagem_master.sqlite") as database, rdBase.BlockLogs():
        graphs, identities = _catalogue(database.db, base)
        transport = _transport_index(database.db, graphs, data[-1])
        by_seed = {sid: json.loads(d) for sid, d in database.db.execute(
            "SELECT source_id,details FROM modelseed_annotation_intake")}
        for rid, row in sorted(cohort.items()):
            reason, detail, children = _evaluate(
                root, database, row, by_seed.get(row["source_id"]), data, graphs, identities)
            if reason == "no_rhea_alias" and row["partition"] == "transport":
                reason, detail, children = _transport(row, by_seed[row["source_id"]], gaps[rid],
                                                      data, transport, graphs)
            if row["source_id"] not in refs:
                codes = {r["compound_id"]: sorted(data[5].get(r["compound_id"], ())) for r in gaps[rid]}
                detail["missing_slot_chebi"] = codes
                if all(len(ids) == 1 for ids in codes.values()):
                    unique_classes[row["partition"] + ":" + row["causes"]] += 1
            decisions.append(dict(parent_id=rid, reason=reason, detail=json.dumps(detail, sort_keys=True)))
            links.extend(children)
    masters = [{records[k]["master_id"] for k in refs.get(r["source_id"], ()) if k in records}
               for r in cohort.values()]
    summary = dict(
        cohort=len(cohort), with_rhea=sum(map(bool, masters)),
        with_complete_child=sum(any(c["complete_structure"] for m in keys
                                    for c, _ in edges.get(m, ())) for keys in masters),
        counts=dict(Counter(d["reason"] for d in decisions)), links=len(links),
        no_alias_all_gap_classes_unique=dict(unique_classes),
        bases=dict(Counter(link["basis"] for link in links)),
        parents=len({r["parent_id"] for r in links}), children=len({r["child_id"] for r in links}),
        input_sha256=dict(r3_manifest=_R3, modelseed_snapshot=_SEED_MANIFEST, rhea_audit=_AUDIT_SHA,
                          rhea_rdf=_RDF_SHA, chebi_owl=_CHEBI_SHA))
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "authority"
        stage.mkdir()
        for name, fields, rows in (("decisions.tsv", ("parent_id", "reason", "detail"), decisions),
                                   ("links.tsv", ("parent_id", "child_id", "basis", "proof"), links)):
            with (stage / name).open("x", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        summary["output_sha256"] = {f.name: file_sha256(f) for f in sorted(stage.glob("*.tsv"))}
        (stage / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
        stage.rename(out)
    return summary
