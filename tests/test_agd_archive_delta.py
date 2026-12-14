"""Archive delta checks use renamed native IDs and a deliberately mixed donor rule."""

import json

import cobra
from cobra.io import model_to_dict, save_yaml_model
import pytest

from src.agd_archive_delta import _REACTION_KEYS, _aliases, _witness, restore_delta
from src.plmsearch_pipeline import file_sha256


def _skeleton(prefix):
    model = cobra.Model(prefix)
    nodes = []
    for index in range(3):
        node = cobra.Metabolite(f"{prefix}_{index}", formula="C2H6O", compartment="c", charge=0)
        node.annotation = {"chebi": f"CHEBI:{index + 1}"}
        nodes.append(node)
    for index, node in enumerate(nodes):
        existing = cobra.Reaction(f"in_{index}")
        existing.add_metabolites({node: -1})
        model.add_reactions([existing])
    return model


def _extra(model, prefix, index, rule):
    reaction = cobra.Reaction(f"{prefix}_{index}", lower_bound=0, upper_bound=3)
    reaction.annotation = {"metanetx.reaction": f"MNXR{index + 1}"}
    reaction.add_metabolites({model.metabolites[index]: -1, model.metabolites[index + 1]: 1})
    reaction.gene_reaction_rule = rule
    model.add_reactions([reaction])


@pytest.fixture
def context(tmp_path, monkeypatch):
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    work = tmp_path / "example"
    work.mkdir()
    before = _skeleton(work.name)
    save_yaml_model(before, str(work / "example-GEM_withgaps.yml"))
    ledger = work / "examplelegacy_insertion_audit.json"
    ledger.write_text(json.dumps({"reactions_after": 3, "metabolites_after": 3}))
    _extra(before, "old", 0, "target_a and target_b")
    _extra(before, "old", 1, "target_a or old_donor")
    raw = model_to_dict(before)
    archive = {key: {row["id"]: row for row in raw[key]} for key in ("reactions", "metabolites")}
    archive["hashes"] = {"ledger": file_sha256(ledger)}
    model = _skeleton("native")
    template = model.copy()
    _extra(template, "new", 0, "donor_a")
    _extra(template, "new", 1, "donor_b")
    return model, template, work, {"target_a", "target_b"}, archive


def test_restore_renamed_with_full_rules_only(context):
    model, template, _, targets, _ = context
    before = model_to_dict(model), model_to_dict(template)
    changed, rows = restore_delta(*context)
    assert [r["model_id"] for r in rows] == ["new_0", "new_1"]
    assert changed.reactions.new_0.gene_reaction_rule == "target_a and target_b"
    assert changed.reactions.new_1.gene_reaction_rule == ""
    assert rows[1]["old_rule"] == "target_a or old_donor"
    assert rows[1]["non_target_genes"] == ["old_donor"]
    assert set(changed.genes.list_attr("id")) == targets
    assert (model_to_dict(model), model_to_dict(template)) == before


def test_direct_and_gapfill_provenance_cannot_be_interchanged(context):
    _, template, _, _, archive = context
    source = template.reactions.new_0
    index = {_aliases(source.annotation, _REACTION_KEYS): [source]}
    old = archive["reactions"]["old_0"]
    with pytest.raises(ValueError, match="Unsupported"):
        _witness(old, archive["metabolites"], index, direct=True)
    old["annotation"]["from"] = "NonHomo"
    with pytest.raises(ValueError, match="Unsupported"):
        restore_delta(*context)
    assert _witness(old, archive["metabolites"], index, direct=True)[0] is source
    source.upper_bound = 9
    with pytest.raises(ValueError, match="No unique"):
        _witness(old, archive["metabolites"], index, direct=True)


@pytest.mark.parametrize("change", ["coefficient", "site", "charge", "alias", "bound", "collision", "baseline"])
def test_refuse_unverified_replay_without_mutation(context, change):
    model, template, _, _, archive = context
    reaction = template.reactions.new_1
    if change == "coefficient":
        reaction.add_metabolites({template.metabolites[2]: 1})
    elif change == "site":
        template.metabolites[2].compartment = "m"
    elif change == "charge":
        template.metabolites[2].charge = -1
    elif change == "alias":
        template.metabolites[2].annotation["chebi"] = "CHEBI:999"
    elif change == "bound":
        reaction.upper_bound = 4
    elif change == "collision":
        duplicate = reaction.copy()
        duplicate.id = "other"
        template.add_reactions([duplicate])
    else:
        archive["reactions"]["in_0"]["upper_bound"] = 5
    before = model_to_dict(model), model_to_dict(template)
    with pytest.raises(ValueError):
        restore_delta(*context)
    assert (model_to_dict(model), model_to_dict(template)) == before
