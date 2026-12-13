"""Reconcile pinned JSON exports against their pre-gapfill YAML and B1 ledger."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile

import cobra
from ruamel.yaml import YAML

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.gapfill_gpr import SOURCE, Template, fasta_ids, network_snapshot, reconcile_gapfill
from src.solver_config import select_solver


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(path, expected):
    if digest(path) != expected:
        raise ValueError(f"Pinned input changed: {path}")


def solve(model):
    result = model.slim_optimize(error_value=None)
    if model.solver.status != "optimal" or not math.isfinite(result) or result <= 0:
        raise ValueError(f"Unusable export: {model.solver.status} {result}")
    return result


def replay(root, strain, pin, provenance, destination):
    path = Path(pin["file"])
    work = path.parent
    fasta = work / f"{work.name}.fasta"
    draft = work / f"{work.name}-GEM_withgaps.yml"
    b1 = root / "b1" / "final" / strain
    ledger = b1 / "reactions.jsonl"
    summary = json.loads((b1 / "summary.json").read_text())
    if summary["name"] != work.name or summary["reference"] != pin["ref"]:
        raise ValueError(f"{strain}: ledger belongs to a different model")
    verify(path, pin["sha256"])
    verify(ledger, summary["outputs"][ledger.name])
    verify(fasta, summary["inputs"][str(fasta)])
    targets = fasta_ids(fasta)
    before = YAML(typ="safe").load(draft)
    if any(g["id"] not in targets for g in before["genes"]):
        raise ValueError(f"{strain}: unexpected non-target gene before gapfilling")
    draft_ids = {r["id"] for r in before["reactions"]}
    if len(draft_ids) != len(before["reactions"]):
        raise ValueError(f"{strain}: duplicate reaction ID before gapfilling")
    del before
    raw = json.loads(path.read_text())
    added = {r["id"] for r in raw["reactions"]} - draft_ids
    templates = {}
    with ledger.open() as stream:
        for entry in map(json.loads, stream):
            rid = entry["reaction_id"]
            if rid in added:
                if entry["in_draft"] or rid in templates:
                    raise ValueError(f"{strain}: inconsistent template status for {rid}")
                templates[rid] = Template(entry["reference_gpr"], {
                    k: (v["compartment"], v["coefficient"]) for k, v in entry["terms"].items()
                })
    model = cobra.io.load_json_model(str(path))
    if any(model.reactions.get_by_id(r["id"]).gene_reaction_rule != r["gene_reaction_rule"]
           for r in raw["reactions"]):
        raise ValueError(f"{strain}: input GPR changed on load")
    snapshot = network_snapshot(model)
    objective = solve(model)
    audit = reconcile_gapfill(model, draft_ids, templates, targets)
    if (set(provenance["not_in_fasta"]) != set(audit["removed_non_target"])
            or provenance["genes"] != len(raw["genes"])):
        raise ValueError(f"{strain}: mismatch with independent gene inventory")
    # Patch only the audited JSON fields; preserve all other archived metadata.
    for reaction in raw["reactions"]:
        rid = reaction["id"]
        if rid in added:
            updated = model.reactions.get_by_id(rid)
            reaction["gene_reaction_rule"] = updated.gene_reaction_rule
            reaction.setdefault("notes", {})[SOURCE] = updated.notes[SOURCE]
    raw["genes"] = [gene for gene in raw["genes"] if gene["id"] in model.genes]
    if destination.exists():
        raise FileExistsError(destination)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        output = Path(tmp) / "model.json"
        if added:
            output.write_text(json.dumps(raw, ensure_ascii=False, allow_nan=False) + "\n")
        else:
            output.write_bytes(path.read_bytes())
        check = cobra.io.load_json_model(str(output))
        reloaded = solve(check)
        if network_snapshot(check) != snapshot or not math.isclose(objective, reloaded, abs_tol=1e-8):
            raise ValueError(f"{strain}: network or objective changed")
        genes = {g.id for g in check.genes}
        if genes - targets or genes != {g.id for g in model.genes}:
            raise ValueError(f"{strain}: invalid gene inventory on reload")
        for r in check.reactions:
            original = model.reactions.get_by_id(r.id)
            if (r.gene_reaction_rule != original.gene_reaction_rule
                    or r.notes.get(SOURCE) != original.notes.get(SOURCE)):
                raise ValueError(f"{strain}: rule or evidence changed on reload: {r.id}")
        audit.update(
            strain=strain, inputs={str(p): digest(p) for p in (path, fasta, draft, ledger)},
            model_sha256=digest(output), genes_before=provenance["genes"], genes_after=len(genes),
            reactions=len(check.reactions), gapfill_added=len(added),
            network_unchanged=True, solver=check.solver.interface.__name__,
            objective_before=objective, objective_after=reloaded,
        )
        (Path(tmp) / "audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        Path(tmp).rename(destination)
    print(strain, len(audit["removed_non_target"]), len(audit["removed_new_orphans"]), reloaded, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="directory containing index-pin.json and b1/final")
    parser.add_argument("output", type=Path)
    parser.add_argument("--strain", action="append", help="optional smoke-test subset")
    parser.add_argument("--solver", default="copt", choices=("copt", "gurobi"))
    args = parser.parse_args()
    select_solver(args.solver)
    pins = json.loads((args.root / "index-pin.json").read_text())["models"]
    inventory = json.loads((args.root / "gene-provenance.json").read_text())
    args.output.mkdir(parents=True, exist_ok=True)
    for tag in args.strain or pins:
        replay(args.root, tag, pins[tag], inventory[tag], args.output / tag)
