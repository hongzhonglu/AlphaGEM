"""The restored insertion path needs only the original pool and work files."""

from pathlib import Path
import sys

import cobra
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import legacy_reaction_insertion as insertion


@pytest.fixture(autouse=True)
def use_test_solver(monkeypatch):
    original = cobra.Configuration().solver
    cobra.Configuration().solver = "glpk"
    calls = []

    def ensure():
        calls.append(True)
        cobra.Configuration().solver = "glpk"
        return "glpk"

    monkeypatch.setattr(insertion, "ensure_solver", ensure)
    yield calls
    cobra.Configuration().solver = original


def reaction(identifier, a_id="a_c", b_id="b_c", *, a_name="A", b_name="B",
             a_formula="C", b_formula="C", charge=0, compartment="c"):
    result = cobra.Reaction(identifier)
    a = cobra.Metabolite(a_id, name=a_name, formula=a_formula, charge=charge, compartment=compartment)
    b = cobra.Metabolite(b_id, name=b_name, formula=b_formula, charge=charge, compartment=compartment)
    result.add_metabolites({a: -1, b: 1})
    result.gene_reaction_rule = "source_gene"
    return result


def fixtures(tmp_path, pool_reactions, rows, draft_reactions=None, reference_reactions=None):
    root = tmp_path / "original_only"
    work = tmp_path / "species_input"
    output = tmp_path / "isolated_output"
    (root / "models").mkdir(parents=True)
    work.mkdir()
    pool = cobra.Model("pool")
    pool.add_reactions(pool_reactions)
    cobra.io.save_json_model(pool, str(root / "models/reaction_pool_final.json"))
    reference = cobra.Model("reference")
    reference.add_reactions(reference_reactions or [reaction("reference_marker")])
    cobra.io.write_sbml_model(reference, str(root / "models/reference.xml"))
    draft = cobra.Model("draft")
    draft.add_reactions(draft_reactions or [reaction("existing")])
    cobra.io.save_yaml_model(draft, str(work / "model2example.yml"))
    pd.DataFrame(rows, columns=["rhea", "reaction"]).to_excel(work / "examplegpr_score.xlsx", index=False)
    return root, work, output


def run(paths):
    root, work, output = paths
    return insertion.model_reaction("example", "reference.xml", work_dir=work,
                                    output_dir=output, resource_root=root)


def load(paths):
    return cobra.io.load_yaml_model(str(paths[2] / "example-GEM_withgaps.yml"))


def test_only_original_resources_required_and_sources_unchanged(tmp_path, use_test_solver):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c", "pool_a", "pool_b")],
                     [(10000.0, "target_gene")])
    root, work, output = paths
    original_pool = (root / "models/reaction_pool_final.json").read_bytes()
    original_draft = (work / "model2example.yml").read_bytes()
    audit = run(paths)
    assert use_test_solver == [True]
    assert audit["counts"] == {"added": 1}
    assert not (root / "GENERATE_POOL_NEW").exists()
    assert not (root / "data_available").exists()
    result = load(paths).reactions.get_by_id("rhea_10000_c")
    assert {met.id for met in result.metabolites} == {"a_c", "b_c"}
    assert result.gene_reaction_rule == "target_gene"
    assert result.annotation["from"] == "NonHomo"
    assert (root / "models/reaction_pool_final.json").read_bytes() == original_pool
    assert (work / "model2example.yml").read_bytes() == original_draft
    assert (output / "examplelegacy_insertion_audit.json").is_file()


def test_same_id_is_skipped_without_merging_and_rerun_is_idempotent(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c")],
                     [(10000, "target_gene"), (10000, "other_gene")])
    first = run(paths)
    assert first["counts"] == {"added": 1, "already_present": 1}
    result = load(paths)
    assert result.reactions.get_by_id("rhea_10000_c").gene_reaction_rule == "target_gene"
    cobra.io.save_yaml_model(result, str(paths[1] / "model2example.yml"))
    second = run(paths)
    assert second["counts"] == {"already_present": 2}
    assert second["reactions_before"] == second["reactions_after"] == first["reactions_after"]
    assert second["objective_before"] == second["objective_after"]
    assert load(paths).reactions.get_by_id("rhea_10000_c").gene_reaction_rule == "target_gene"


def test_annotations_and_outputs_can_be_separate_from_original_draft(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c")], [(99999, "original_gene")])
    root, work, output = paths
    output.mkdir()
    pd.DataFrame([(10000, "new_annotation_gene")], columns=["rhea", "reaction"]).to_excel(
        output / "examplegpr_score.xlsx", index=False,
    )
    original_draft = (work / "model2example.yml").read_bytes()
    original_annotations = (work / "examplegpr_score.xlsx").read_bytes()
    audit = insertion.model_reaction("example", "reference.xml", work_dir=work,
                                     annotation_dir=output, output_dir=output, resource_root=root)
    assert audit["counts"] == {"added": 1}
    assert audit["input_paths"]["draft"] == str(work / "model2example.yml")
    assert audit["input_paths"]["annotations"] == str(output / "examplegpr_score.xlsx")
    assert load(paths).reactions.get_by_id("rhea_10000_c").gene_reaction_rule == "new_annotation_gene"
    assert not (output / "model2example.yml").exists()
    assert (work / "model2example.yml").read_bytes() == original_draft
    assert (work / "examplegpr_score.xlsx").read_bytes() == original_annotations


def test_keeps_historical_cross_id_behavior(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c")], [(10000, "target_gene")])
    audit = run(paths)
    assert audit["counts"] == {"added": 1}
    assert "existing" in load(paths).reactions
    assert "rhea_10000_c" in load(paths).reactions
    assert audit["deduplication"] == "same_rhea_reaction_id_only_no_gpr_merge"


@pytest.mark.parametrize("change", ["formula", "charge", "compartment"])
def test_name_match_requires_elements_charge_and_compartment(tmp_path, change):
    kwargs = {"a_id": "pool_a", "b_id": "pool_b"}
    if change == "formula":
        kwargs.update(a_formula="N", b_formula="N")
    elif change == "charge":
        kwargs["charge"] = 1
    else:
        kwargs["compartment"] = "e"
    paths = fixtures(tmp_path, [reaction("rhea_10000_c", **kwargs)], [(10000, "target_gene")])
    audit = run(paths)
    assert audit["counts"] == {"added": 1}
    assert audit["records"][0]["metabolite_replacements"] == []
    assert {met.id for met in load(paths).reactions.get_by_id("rhea_10000_c").metabolites} == {"pool_a", "pool_b"}


def test_same_id_balance_uses_actual_draft_metabolite(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c", b_id="pool_b")], [(10000, "gene")],
                     draft_reactions=[reaction("existing", a_formula="N", b_formula="N")])
    audit = run(paths)
    assert audit["counts"] == {"element_imbalance": 1}
    assert audit["records"][0]["element_residual"] == {"N": -1, "C": 1}


def test_reference_reaction_wins_without_changing_reference(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c", "pool_a", "pool_b")], [(10000, "gene")],
                     reference_reactions=[reaction("rhea_10000_c", "ref_a", "ref_b")])
    original = (paths[0] / "models/reference.xml").read_bytes()
    audit = run(paths)
    assert audit["counts"] == {"added": 1}
    assert audit["records"][0]["source"] == "reference"
    added = load(paths).reactions.get_by_id("rhea_10000_c")
    assert {met.id for met in added.metabolites} == {"ref_a", "ref_b"}
    assert (paths[0] / "models/reference.xml").read_bytes() == original


def test_rejections_are_reported_and_nan_gpr_never_becomes_gene(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c"), reaction("rhea_24628_c")],
                     [(10000, None), (24628, "gene"), (99999, "gene"), ("invalid", "gene")])
    audit = run(paths)
    assert audit["counts"] == {"missing_gpr": 1, "legacy_exclusion": 1,
                                "missing_pool_reaction": 1, "invalid_rhea": 1}
    assert "nan" not in load(paths).genes


def test_empty_annotations_still_export_model(tmp_path):
    paths = fixtures(tmp_path, [reaction("rhea_10000_c")], [])
    audit = run(paths)
    assert audit["counts"] == {}
    assert audit["candidate_rows"] == 0
    assert audit["reactions_before"] == audit["reactions_after"] == 1
    assert load(paths).id == "example-GEM"


def test_one_sided_nonreference_pool_reaction_is_rejected(tmp_path):
    candidate = cobra.Reaction("rhea_10000_c")
    candidate.add_metabolites({cobra.Metabolite("unknown", compartment="c"): 1})
    paths = fixtures(tmp_path, [candidate], [(10000, "gene")])
    audit = run(paths)
    assert audit["counts"] == {"one_sided_pool_reaction": 1}


def test_original_element_only_policy_does_not_claim_charge_validation(tmp_path):
    candidate = reaction("rhea_10000_c", "pool_a", "pool_b")
    for metabolite in candidate.products:
        metabolite.charge = 1
    paths = fixtures(tmp_path, [candidate], [(10000, "gene")])
    audit = run(paths)
    assert audit["counts"] == {"added": 1}
    assert audit["balance_policy"] == "elemental_only_exact_sum"
    assert load(paths).reactions.get_by_id("rhea_10000_c").check_mass_balance() == {"charge": 1}
