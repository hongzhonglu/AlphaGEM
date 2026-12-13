"""Decision and reaction projection regressions using isolated, synthetic evidence."""

import json

import cobra
import pandas as pd
import pytest

from src import homology_evidence as b1
from src.plmsearch_pipeline import PlmsearchSettings, file_sha256


@pytest.fixture
def evidence(tmp_path):
    paths = [tmp_path / name for name in ("plm", "aligned", "forward", "reverse")]
    paths[0].write_text(
        "sp|g|g\tA\t0.88\nsp|g|g\tA\t0.95\nsp|h|h\tB\t0.99\nsp|g|g\tC\t0.90\n"
    )
    paths[1].write_text(
        "Gene1,Gene2,Identity,COV1,COV2,E-value,Score\n"
        "a,g,21,0.8,0.6,0.01,20\nb,h,90,0.5,0.9,0.0001,60\n"
    )
    header = "gene,subject,PID,COV,eVal,bitScore\n"
    paths[2].write_text(
        header + "g,A,70,0.25,0.0001,10\ng,B,70,0.9,0.01,30\nh,B,60,0.8,0.001,40\n"
    )
    paths[3].write_text(header + "A,h,72,0.4,0.001,14\nB,h,90,0.7,0.01,24\n")
    return paths


def test_sources_and_thresholds(evidence):
    def rows(direction):
        items = b1.decide_pairs(*evidence, {"A": "a", "B": "b", "C": None},
                                {"g", "h"}, PlmsearchSettings(bbh_direction=direction))
        return {(r["reference_gene"], r["target_gene"]): r for r in items}

    result = rows("direct")
    assert result["a", "g"]["support"] == ["best_hit", "plm_pair"]
    assert result["a", "g"]["plm"] == {"A": 0.95}
    assert result["b", "g"]["best_hit"]["B"]["reason"] == "not_best_hit"
    assert result["b", "h"]["decision"] == "reject"
    assert result["b", "h"]["best_hit"]["B"]["reason"] == "identity"
    assert result["b", "h"]["plm_reason"] == "pair_coverage"
    assert result[None, "g"]["plm_reason"] == "unmapped_reference"
    assert rows("bidirect")["a", "g"]["support"] == ["plm_pair"]


def test_foreign_target_is_a_run_error(evidence):
    with pytest.raises(ValueError, match="Foreign target"):
        list(b1.decide_pairs(*evidence, {"A": "a", "B": "b", "C": "c"},
                             {"g"}, PlmsearchSettings()))


@pytest.mark.parametrize("defect", ["missing", "truncated", "mixed_reverse"])
def test_invalid_search_cannot_publish_a_new_matrix(evidence, tmp_path, defect):
    work = tmp_path / "query"
    work.mkdir()
    for path, name in zip(evidence, [
        "query_ss_predictor_filter0.8", "query_ss_0.8_blast_results.csv",
        "bbh_cov.csv", "bbh2_cov.csv",
    ]):
        path.rename(work / name)
    (work / "query.fasta").write_text(">g\nPGKH\n>h\nAGTF\n")
    data = tmp_path / "data_available"
    data.mkdir()
    pd.DataFrame({"Entry": ["A", "B", "C"],
                  "Gene Names (ordered locus)": ["a", "b", None]}).to_excel(data / "ref.xlsx")
    reverse = work / "bbh2_cov.csv"
    if defect == "missing":
        reverse.unlink()
    elif defect == "truncated":
        reverse.write_text("gene,subject,PID,COV,eVal,bitScore\nA,g,72\n")
    else:
        reverse.write_text("gene,subject,PID,COV,eVal,bitScore\nA,other,72,0.4,0.001,14\n")
    output = tmp_path / "results"
    with pytest.raises((FileNotFoundError, ValueError)):
        b1.produce_matrix(work, "ref", PlmsearchSettings(), output, resource_root=tmp_path)
    assert not output.exists()


def test_nested_rules_need_distinct_target_genes():
    reaction = cobra.Reaction("R")
    reaction.gene_reaction_rule = "(a or b) and (c or d)"
    assert b1.project(reaction, {"a": {"g"}}, {})["support"] == "missing_required_roles"
    mapping = {"a": {"g"}, "c": {"g"}}
    result = b1.project(reaction, mapping, {"R": "g"})
    assert result["support"] == "target_reused_across_roles"
    assert result["draft_gpr"] == "g"
    mapping["b"] = {"h"}
    result = b1.project(reaction, mapping, {})
    assert result["support"] == "covered"
    assert result["witness"] == {"b": "h", "c": "g"}
    assert not result["in_draft"]
    reaction.bounds = (0, 0)
    assert b1.project(reaction, mapping, {})["migration"] == "omitted_closed_in_reference"


def test_replay_refuses_mixed_inputs_without_publishing(evidence, tmp_path, monkeypatch):
    work = tmp_path / "working" / "query"
    work.mkdir(parents=True)
    for path, name in zip(evidence, [
        "query_ss_predictor_filter0.8", "query_ss_0.8_blast_results.csv",
        "bbh_cov.csv", "bbh2_cov.csv",
    ]):
        path.rename(work / name)
    fasta = work / "query.fasta"
    fasta.write_text(">g\nPGKH\n>h\nAGTF\n")
    data = tmp_path / "data_available"
    data.mkdir()
    loci = data / "ref.xlsx"
    pd.DataFrame({"Entry": ["A", "B", "C"],
                  "Gene Names (ordered locus)": ["a", "b", None]}).to_excel(loci)
    template = tmp_path / "ref.xml"
    template.write_text("test")
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    model = cobra.Model("ref")
    reaction = cobra.Reaction("R")
    reaction.gene_reaction_rule = "a"
    model.add_reactions([reaction])
    monkeypatch.setattr(b1, "_template", lambda *args: model)
    (work / "model2query.yml").write_text("reactions: [{id: R, gene_reaction_rule: g}]")
    matrix = work / "matrix_homologquery.xlsx"
    pd.DataFrame([["a", "h"]], columns=[0, 1]).to_excel(matrix)
    hashes = {str(x.relative_to(tmp_path)): file_sha256(x) for x in [loci, fasta]}
    meta = dict(name="query", reference="ref", status="completed", parameters={},
                input_sha256=hashes, matrix_sha256=file_sha256(matrix))
    (work / "plmsearch_parameters.json").write_text(json.dumps(meta))
    result = tmp_path / "results"
    with pytest.raises(ValueError, match="Evidence mismatch"):
        b1.adjudicate(work, template, result, resource_root=tmp_path)
    assert not result.exists()
    fasta.write_text(">g\nNEXT\n")
    with pytest.raises(ValueError, match="Input changed"):
        b1.adjudicate(work, template, result, resource_root=tmp_path)
    assert not result.exists()
