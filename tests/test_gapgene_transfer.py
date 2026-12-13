"""Gapfill genes must use complete tokens and only fresh, successful alignments."""

from pathlib import Path
import json
import subprocess
import sys
from unittest.mock import Mock

import cobra
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / 'src')]
from src import gapfilling
from src.gapfill_gpr import SOURCE, Template, reconcile_gapfill, repeated_and_targets


@pytest.fixture
def work(tmp_path, monkeypatch):
    # COBRA constructs its default solver before Model.solver can be assigned.
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    monkeypatch.chdir(tmp_path)
    work = tmp_path / 'working/test'
    work.mkdir(parents=True)
    (tmp_path / 'data_available').mkdir()
    pd.DataFrame([
        ['ref1', 'ref1', 'YER060W'], ['ref2', 'ref2', 'YER060W-A'],
        ['ref3', 'ref3', 'OTHER'],
    ], columns=['Entry', 'Entry Name', 'Gene Names (ordered locus)']).to_excel(
        tmp_path / 'data_available/yeast.xlsx', index=False)
    return work


def hit(reference, target, score):
    return '\t'.join([reference, target, '100', '100', '0', '0', '1', '100', '1', '100', '0', str(score)]) + '\n'


def model():
    result = cobra.Model('regression')
    reaction = cobra.Reaction('R1')
    reaction.gene_reaction_rule = 'YER060W or (YER060W-A and OTHER)'
    result.add_reactions([reaction])
    return result


def test_full_token_replacement_and_highest_score(work):
    (work / 'outfiletest.csv').write_text(
        '# BLASTP result\n' + hit('sp|ref1|ref1', 'sp|weak|weak', 200)
        + hit('sp|ref1|ref1', 'sp|target|target', 300)
        + hit('sp|ref3|ref3', 'sp|low|low', 199))
    result, unmatched = gapfilling.read_gapgenes(
        model(), ['sp|ref1|ref1', 'sp|ref3|ref3'], ['R1'], 'yeast', 'test')
    assert result.reactions.R1.gpr.genes == {'target', 'YER060W-A', 'OTHER'}
    assert {g.id for g in result.genes} == {'target', 'YER060W-A', 'OTHER'}
    assert unmatched == ['OTHER']


@pytest.mark.parametrize('content', ['', '# BLASTP\n# 0 hits found\n'])
def test_empty_search_is_valid_absent_evidence(work, content):
    (work / 'outfiletest.csv').write_text(content)
    original = model()
    _, unmatched = gapfilling.read_gapgenes(original, ['sp|ref1|ref1'], ['R1'], 'yeast', 'test')
    assert unmatched == ['YER060W']
    assert original.reactions.R1.gpr.genes == {'YER060W', 'YER060W-A', 'OTHER'}


@pytest.mark.parametrize('content', ['truncated\trow\n', hit('ref1', 'target', 'bad'),
                                    hit('ref1', 'target', 'inf')])
def test_malformed_results_fail_instead_of_silently_dropping_genes(work, content):
    (work / 'outfiletest.csv').write_text(content)
    with pytest.raises(ValueError):
        gapfilling.read_gapgenes(model(), ['sp|ref1|ref1'], ['R1'], 'yeast', 'test')


def test_missing_mapping_is_explicit(work):
    (work / 'outfiletest.csv').write_text('')
    with pytest.raises(ValueError, match='missing ordered locus mapping: absent'):
        gapfilling.read_gapgenes(model(), ['sp|absent|absent'], ['R1'], 'yeast', 'test')


@pytest.mark.parametrize('nucleotide', [False, True])
@pytest.mark.parametrize('fail_at', [1, 2])
def test_external_failure_stops_without_publishing_partial_output(work, monkeypatch, nucleotide, fail_at):
    if nucleotide:
        (work / 'test_non_anno.fasta').touch()
    output = work / 'outfiletest.csv'
    output.write_text('previous alignment')
    calls = []

    def run(command, check):
        assert check is True
        calls.append(command)
        if len(calls) == fail_at:
            raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(gapfilling.subprocess, 'run', run)
    with pytest.raises(subprocess.CalledProcessError):
        gapfilling.run_gapgene_alignment('test', 'yeast')
    assert len(calls) == fail_at
    assert output.read_text() == 'previous alignment'
    assert not list(work.glob('gapgene-*'))


@pytest.mark.parametrize('nucleotide', [False, True])
def test_success_publishes_fresh_output(work, monkeypatch, nucleotide):
    if nucleotide:
        (work / 'test_non_anno.fasta').touch()
    calls = []

    def run(command, check):
        calls.append(command)
        if len(calls) == 2:
            option = '-out' if nucleotide else '--out'
            Path(command[command.index(option) + 1]).write_text('# fresh, no hits\n')

    monkeypatch.setattr(gapfilling.subprocess, 'run', run)
    gapfilling.run_gapgene_alignment('test', 'yeast')
    assert calls[0][0] == ('makeblastdb' if nucleotide else 'diamond')
    assert calls[1][0] == ('tblastn' if nucleotide else 'diamond')
    assert (work / 'outfiletest.csv').read_text() == '# fresh, no hits\n'


def test_success_without_output_is_an_error(work, monkeypatch):
    monkeypatch.setattr(gapfilling.subprocess, 'run', Mock())
    with pytest.raises(RuntimeError, match='without producing'):
        gapfilling.run_gapgene_alignment('test', 'yeast')


@pytest.mark.parametrize("source,expected", [
    ("YER060W and absent", ""),
    ("YER060W or absent", "target"),
])
def test_gapfill_export_and_sbml_reload(work, monkeypatch, source, expected):
    """Exercise the actual draft -> gapfill -> export path on a toy network."""
    Path("models").mkdir()
    (work / "test.fasta").write_text(">sp|target|target\nMKK\n")
    Path("data_available/yeast.fasta").write_text(">sp|ref1|ref1\nMKK\n")
    draft = cobra.Model("toy")
    a = cobra.Metabolite("a_e", compartment="e")
    b = cobra.Metabolite("b_c", compartment="c")
    first, last = cobra.Reaction("EX_a_e"), cobra.Reaction("DM_b_c")
    first.add_metabolites({a: -1})
    first.bounds = (-1, 0)
    last.add_metabolites({b: -1})
    draft.add_reactions([first, last])
    draft.objective = last
    cobra.io.save_yaml_model(draft, str(work / "test-GEM_withgaps.yml"))
    added = cobra.Reaction("middle")
    added.add_metabolites({a: -1, b: 1})
    added.gene_reaction_rule = source
    draft.add_reactions([added])
    cobra.io.write_sbml_model(draft, "models/test.xml")
    # Use GLPK in this fixture and supply previously computed hits.
    monkeypatch.setattr(gapfilling, "ensure_solver", lambda: None)
    monkeypatch.setattr(gapfilling, "configure_gapfiller", lambda *args: None)
    monkeypatch.setattr(gapfilling, "has_feasible_incumbent", lambda m: m.solver.status == "optimal")
    monkeypatch.setattr(gapfilling, "run_gapgene_alignment", lambda *args:
                        (work / "outfiletest.csv").write_text(hit("sp|ref1|ref1", "sp|target|target", 250)))
    gapfilling.gapfill("test", "yeast", "test.xml")
    legacy = cobra.io.load_json_model(str(work / "test-GEM.json"))
    assert legacy.reactions.middle.gene_reaction_rule == source.replace("YER060W", "target")
    assert SOURCE not in legacy.reactions.middle.notes
    assert not (work / "test-gapfill-gpr.json").exists()
    prior = {p: p.read_bytes() for p in (work / "test-GEM.json", work / "test-GEM.xml")}
    with monkeypatch.context() as patch:
        patch.setattr(cobra.io, "load_json_model", lambda filename: legacy)
        with pytest.raises(ValueError, match="gene inventory changed"):
            gapfilling.gapfill("test", "yeast", "test.xml", verify_gapfill_gpr=True)
    assert all(p.read_bytes() == old for p, old in prior.items())
    assert not (work / "test-gapfill-gpr.json").exists()
    gapfilling.gapfill("test", "yeast", "test.xml", verify_gapfill_gpr=True)
    audit = json.loads((work / "test-gapfill-gpr.json").read_text())
    decision = audit["decisions"]["middle"]
    assert decision["template_gpr"] == source
    assert decision["after"] == expected
    assert decision["non_target"] == ["absent"]
    for result in (cobra.io.load_json_model(str(work / "test-GEM.json")),
                   cobra.io.read_sbml_model(str(work / "test-GEM.xml"))):
        assert result.slim_optimize() == pytest.approx(1)
        assert {g.id for g in result.genes} == ({"target"} if expected else set())
        assert result.reactions.middle.gene_reaction_rule == expected
        assert result.reactions.middle.notes[SOURCE] == (
            "target_gpr_gapfill" if expected else "model_only_gapfill"
        )


def test_nested_rules_keep_supported_branches_and_shared_genes(work):
    draft = cobra.Reaction("old")
    draft.gene_reaction_rule = "shared"
    added = cobra.Reaction("R1")
    added.gene_reaction_rule = (
        "(shared and missing) or ((a or missing) and b) or (c and d)"
    )
    fresh = cobra.Model("fresh")
    fresh.add_reactions([draft, added])
    template = {"R1": Template("missing or r2 or r3", {})}
    targets = {"shared", "a", "b", "c", "d"}
    reconcile_gapfill(fresh, {"old"}, template, targets)
    rule = fresh.reactions.R1.gpr
    assert rule.genes == {"a", "b", "c", "d"}
    assert rule.eval({"a"}) and rule.eval({"c"})
    assert not rule.eval({"b", "c"}) and not rule.eval({"a", "d"})
    assert {g.id for g in fresh.genes} == targets
    assert draft.gene_reaction_rule == "shared" and not draft.notes
    reconcile_gapfill(fresh, {"old"}, template, targets)
    assert rule.to_string() == fresh.reactions.R1.gene_reaction_rule


def test_role_reuse_in_required_branches_is_visible():
    assert repeated_and_targets("(a or b) and (b or c)") == ["b"]
    assert repeated_and_targets("(a and b) or (a and c)") == []


@pytest.mark.parametrize("old,template,targets,reason", [
    ({"R1"}, {}, {"target"}, "pre-existing"),
    ({"old"}, {}, {"target"}, "incompatible"),
    ({"old"}, {"R1": Template("OTHER", {})}, {"target"}, "absent from"),
    ({"old"}, {"R1": Template("YER060W or YER060W-A or OTHER", {})}, {"OTHER"}, "collision"),
    ({"old"}, {"R1": Template("YER060W or YER060W-A or OTHER", {"a": ("c", 1)})},
     {"target"}, "incompatible"),
])
def test_unproven_attribution_stops_before_mutation(work, old, template, targets, reason):
    result = model()
    original = result.reactions.R1.gene_reaction_rule
    with pytest.raises(ValueError, match=reason):
        reconcile_gapfill(result, old, template, targets)
    assert result.reactions.R1.gene_reaction_rule == original and not result.reactions.R1.notes
