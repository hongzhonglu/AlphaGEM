"""Independently verify the chemistry and exercise both add and reuse on native AGD targets."""
from contextlib import contextmanager
import csv
from fractions import Fraction
import json

from cobra import Configuration, Model
from cobra.io import load_json_model, save_json_model
from rdkit import rdBase

from .agd_formula_join import balance, signature
from .agd_formula_verify import _graph
from .agd_reaction_database import AGDReactionDatabase, _metabolite_prototype, _single_graph, model_id


@contextmanager
def _solver():
    config = Configuration()
    previous = config.solver
    try:
        config.solver = "glpk"
        yield
    finally:
        config.solver = previous


def _validate(record, molecules, seen):
    rid = record["id"]
    ann = record["annotations"]
    low, high = record["lower_bound"], record["upper_bound"]
    if (ann.get("annotation_only") or ann.get("generic_derived") or not ann.get("original_ids")
            or not low <= 0 <= high or low == high):
        raise ValueError(f"Not an independently open native reaction: {rid}")
    graphs, forms = [], []
    for t in record["terms"]:
        node, graph = molecules[t["metabolite_id"]]
        graphs.append((graph, t["role"], t["coefficient"]))
        forms.append((node["formula"], node["charge"], t["coefficient"]))
    sites = {s for g, s, q in graphs}
    if (sites != set(range(record["role_count"])) or
            record["partition"] != ("metabolic" if len(sites) == 1 else "transport")):
        raise ValueError(f"Incompatible partition: {rid}")
    key = signature(graphs)
    if not key or balance(forms):
        raise ValueError(f"Invalid signed equation: {rid}")
    if key in seen:
        raise ValueError(f"Duplicate chemistry in export: {rid}, {seen[key]}")
    seen[key] = rid


def _probe(database, record, molecules):
    # Connect one real participant using AGD's own ID; this is a catalogue
    # integration check, not evidence of growth in any particular organism.
    rid = record["id"]
    sites = {i: f"role{i}" for i in range(record["role_count"])}
    term = record["terms"][0]
    node, _ = molecules[term["metabolite_id"]]
    model = Model()
    model.add_metabolites([_metabolite_prototype(node, sites[term["role"]])])
    prepared = database.prepare_for_model(rid, model, sites)
    if prepared.status != "add":
        raise ValueError(f"Add failed: {rid}: {prepared.reason}")
    model.add_reactions([prepared.reaction])
    replay = database.prepare_for_model(rid, model, sites)
    if replay.status != "reuse" or replay.reaction is not prepared.reaction:
        raise ValueError(f"Reuse failed: {rid}: {replay.reason}")
    reaction = prepared.reaction
    model.remove_reactions([reaction])
    return reaction


def _line(reaction):
    def side(sign):
        return " + ".join(sorted(f"{abs(Fraction(str(q)))} {m.name or m.id} ({m.id})"
                                 for m, q in reaction.metabolites.items() if sign * q > 0))

    return [reaction.annotation["alphagem.reaction"], reaction.id, reaction.name,
            side(-1) + " = " + side(1), str(reaction.lower_bound), str(reaction.upper_bound),
            json.dumps(reaction.annotation.get("ec-code", [])), reaction.gene_reaction_rule]


def _check_column(reaction, record, molecules):
    expected = {model_id(t["metabolite_id"], [f"role{t['role']}"]): t["coefficient"]
                for t in record["terms"]}
    if (reaction.check_mass_balance() or reaction.gene_reaction_rule or reaction.boundary
            or reaction.bounds != (record["lower_bound"], record["upper_bound"])
            or reaction.annotation.get("ec-code", []) != record["annotations"]["cross_references"].get("ec-code", [])
            or {m.id: Fraction(str(q)) for m, q in reaction.metabolites.items()} != expected):
        raise ValueError(f"Changed reaction after reload: {reaction.id}")
    for m in reaction.metabolites:
        mid = m.annotation["alphagem.compound"]
        node, graph = molecules[mid]
        if (_single_graph(m) != graph or m.formula != node["formula"] or m.charge != node["charge"]
                or m.id != model_id(mid, [m.compartment])):
            raise ValueError(f"Changed compound after reload: {m.id}")


def _unique_open(db, seen, molecules):
    # Only equations on the exact same molecular graphs can be duplicates.
    from .agd_ez_index import _compound

    graphs = {g for _, g in molecules.values()}
    ids = {}
    for row in db.execute("SELECT id,formula,charge,annotations FROM metabolite WHERE formula IS NOT NULL"):
        graph = _compound(*row)[3]
        if graph in graphs:
            ids[row[0]] = graph
    current = {}
    for rid, m, r, q in db.execute("""
        SELECT id,metabolite_id,role,coefficient FROM reaction JOIN reaction_term ON id=reaction_id
        WHERE (lower_bound<>0 OR upper_bound<>0) AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
    """):
        current.setdefault(rid, []).append((ids.get(m), r, Fraction(q)))
    for rid, net in current.items():
        if all(g for g, _, _ in net):
            key = signature(net)
            if key in seen and seen[key] != rid:
                raise ValueError(f"Ambiguous open target: {rid} vs {seen[key]}")


def export(master, out):
    out.mkdir()
    counts, seen, molecules = {}, {}, {}
    with _solver(), AGDReactionDatabase(master) as database, rdBase.BlockLogs():
        for partition in ("metabolic", "transport"):
            model = Model(f"AGD_rescue_{partition}")
            records = {}
            for rid, in database.db.execute("""
                    SELECT DISTINCT child_id FROM rescue_link JOIN reaction ON child_id=id
                    WHERE partition=? ORDER BY child_id""", (partition,)):
                record = database.get_reaction(rid)
                for t in record["terms"]:
                    mid = t["metabolite_id"]
                    if mid not in molecules:
                        node = database.get_metabolite(mid)
                        proof = _graph(node["formula"], node["charge"], json.dumps(node["annotations"]))
                        if not proof:
                            raise ValueError(f"Unresolved graph: {mid} in {rid}")
                        molecules[mid] = (node, proof[0])
                _validate(record, molecules, seen)
                records[rid] = record
                model.add_reactions([_probe(database, record, molecules)])
            path = out / f"{partition}.cobra.json"
            ledger = out / f"{partition}.txt"
            save_json_model(model, str(path))
            with ledger.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow(["AGD", "COBRA", "名称", "按原列计量", "下界", "上界", "原生EC", "GPR"])
                writer.writerows(_line(r) for r in model.reactions)
            reloaded = load_json_model(str(path))
            with ledger.open(encoding="utf-8", newline="") as stream:
                rows = csv.reader(stream, delimiter="\t")
                next(rows)
                for r, row in zip(reloaded.reactions, rows, strict=True):
                    rid = r.annotation["alphagem.reaction"]
                    _check_column(r, records.pop(rid), molecules)
                    if _line(r) != row:
                        raise ValueError(f"TXT differs from COBRA: {rid}")
            if records or reloaded.genes:
                raise ValueError(f"Lost targets or invented genes: {partition}")
            counts[partition] = len(reloaded.reactions)
        _unique_open(database.db, seen, molecules)
    return dict(counts, verified_compounds=len(molecules), add_and_reuse=len(seen))
