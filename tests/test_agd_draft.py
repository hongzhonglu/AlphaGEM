"""The AGD draft starts from frozen search products, not an old target network."""

import json
from pathlib import Path

import cobra
import pandas as pd
import pytest

from src import agd_draft
from src.agd_references import AGDReference
from src.plmsearch_pipeline import file_sha256


@pytest.fixture
def search(tmp_path, monkeypatch):
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    source = tmp_path / "working/test"
    source.mkdir(parents=True)
    matrix = source / "matrix_homologtest.xlsx"
    pd.DataFrame({0: ["Y1"], 1: ["P1"]}).to_excel(matrix)
    # A stale model must not be consumed, overwritten or copied.
    (source / "model2test.yml").write_text("invalid stale model")
    template = cobra.Model("native")
    reaction = cobra.Reaction("R_native")
    reaction.add_metabolites({cobra.Metabolite("S_native", compartment="c"): -1})
    reaction.gene_reaction_rule = "Y1"
    template.add_reactions([reaction])
    template.objective = reaction
    native = tmp_path / "native.xml"
    cobra.io.write_sbml_model(template, str(native))
    bundle = AGDReference("yeast", "yeast-GEM", native, file_sha256(native),
                          tmp_path / "master.sqlite", "testing")
    monkeypatch.setattr(agd_draft, "load_reference", lambda *args: bundle)
    monkeypatch.setattr(agd_draft, "_LOCUS_DELTA", {})
    files = [
        "working/test/test.fasta", "working/test/test_embedding.pkl",
        "working/yeast_embedding.pkl", "plmsearchtools/model/plmsearch.sav",
        "data_available/yeast.fasta", "data_available/yeast.xlsx",
    ]
    for name in files:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_bytes(b"example")
    (source / "test.fasta").write_text(">sp|P1|P1\nMACDEFG\n")
    pd.DataFrame({"Entry": ["A1"], "Gene Names (ordered locus)": ["Y1"]}).to_excel(
        tmp_path / "data_available/yeast.xlsx", index=False)
    info = dict(status="completed", name="test", reference="yeast", matrix_sha256=file_sha256(matrix),
                counts=dict(merged_pairs=1, reference_genes=1, target_genes=1),
                input_sha256={p: file_sha256(tmp_path / p) for p in files})
    (source / "plmsearch_parameters.json").write_text(json.dumps(info))
    return bundle, source, tmp_path, tmp_path / "new"


def test_native_draft_ignores_stale_model(search):
    bundle, source, _, dest = search
    old = {p.name: file_sha256(p) for p in source.iterdir()}
    before = Path.cwd()
    model, audit = agd_draft.build_draft(*search)
    assert before == Path.cwd()
    assert old == {p.name: file_sha256(p) for p in source.iterdir()}
    assert model.reactions.R_native.gpr.genes == {"P1"}
    assert audit["reference_sha256"] == bundle.sha256
    assert audit["objective"] == {"R_native": 1}
    assert set(audit["outputs"]) == {"model1test.yml", "model2test.yml"}
    assert audit["outputs"] == {p.name: file_sha256(p) for p in dest.iterdir()}


@pytest.mark.parametrize("path", [
    "working/test/test.fasta", "working/test/matrix_homologtest.xlsx",
    "data_available/yeast.xlsx", "data_available/yeast.fasta",
])
def test_mismatched_matrix_or_sequence_never_reused(search, path):
    _, _, root, dest = search
    (root / path).write_text("changed")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        agd_draft.build_draft(*search)
    assert not dest.exists()


def test_wrong_template_name_is_not_a_reusable_search(search):
    _, source, _, dest = search
    manifest = source / "plmsearch_parameters.json"
    data = json.loads(manifest.read_text())
    data["reference"] = "human"
    manifest.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="completed PLM search"):
        agd_draft.build_draft(*search)
    assert not dest.exists()


def test_only_targets_losing_last_native_locus_require_new_annotation(search, monkeypatch):
    bundle = search[0]
    delta = dict(native_sha256=bundle.sha256, previous_sha256="archive",
                 removed=["lost"], added=["new"])
    monkeypatch.setattr(agd_draft, "_LOCUS_DELTA", {"yeast": delta})
    matrix = pd.DataFrame([[0, "lost", "p1"], [1, "lost", "p2"], [2, "kept", "p2"],
                           [3, "new", "p3"], [4, "nonmetabolic", "p4"]])
    report = agd_draft._transfer_delta(bundle, {"kept", "new"}, matrix)
    assert report["targets_requiring_reannotation"] == ["p1"]
    assert report["targets_gaining_first_gpr_locus"] == ["p3"]
    assert report["targets_without_native_gpr_locus"] == 2
    with pytest.raises(ValueError, match="GPR delta"):
        agd_draft._transfer_delta(bundle, {"kept"}, matrix)
