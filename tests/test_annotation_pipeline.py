"""The default dispatch is a complete, isolated original-resource workflow."""

import argparse
import json
from pathlib import Path
import pickle
import subprocess
import sys
import types

import cobra
import pandas as pd
import pytest
from rdflib import Graph, Namespace, URIRef
from rdflib.namespace import RDFS

from src import annotation_pipeline as pipeline
from src import legacy_reaction_insertion


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def original_workflow(tmp_path, monkeypatch):
    original_solver = cobra.Configuration().solver
    cobra.Configuration().solver = "glpk"
    monkeypatch.setattr(legacy_reaction_insertion, "ensure_solver", lambda: "glpk")
    resources, work, output = tmp_path / "old_resources", tmp_path / "saved_species", tmp_path / "rerun"
    for directory in (resources / "rhea", resources / "data_available", resources / "models", work):
        directory.mkdir(parents=True)
    name = "original"
    rh = Namespace("http://rdf.rhea-db.org/")
    graph = Graph()
    for identifier in ("10000", "10001"):
        graph.add((rh[identifier], RDFS.subClassOf, rh.Reaction))
        graph.add((rh[identifier], rh.ec, URIRef("http://purl.uniprot.org/enzyme/1.1.1.1")))
    graph.serialize(destination=str(resources / "rhea/rhea.rdf"), format="xml")
    pd.DataFrame({"ID": ["R00001"], "MASTER_ID": [10000]}).to_csv(
        resources / "data_available/rhea2kegg_reaction.tsv", sep="\t", index=False,
    )
    with (resources / "data_available/general2specific.pkl").open("wb") as handle:
        pickle.dump({"10000": ["20000", "30000"]}, handle)
    pd.DataFrame({0: ["gene1"], "EC": ["1.1.1.1"], "Rec": ["R00001"]}).to_excel(
        work / f"eggec2{name}.xlsx", index=False,
    )
    (work / f"{name}_homoleft_maxsep.csv").write_text("sp|gene1|gene1,EC:1.1.1.1/0.8\n")
    deep_dir = work / f"{name}_deepec_result"
    deep_dir.mkdir()
    pd.DataFrame({"sequence_ID": ["sp|gene1|gene1"], "prediction": ["EC:1.1.1.1"]}).to_csv(
        deep_dir / "DeepECv2_result.txt", sep="\t", index=False,
    )
    pd.DataFrame({"Query": ["sp|gene1|gene1"], "Rhea_id": [20000]}).to_excel(
        work / f"{name}_rheaid_plmsearch.xlsx", index=False,
    )
    # Existing historical results must neither be consumed nor overwritten.
    pd.DataFrame({"rhea": [99999], "reaction": ["stale_gene"]}).to_excel(
        work / f"{name}gpr_score.xlsx", index=False,
    )
    pd.DataFrame({"historical": ["keep"]}).to_excel(work / f"{name}multiple_score.xlsx", index=False)

    def reaction(identifier):
        candidate = cobra.Reaction(identifier)
        candidate.add_metabolites({
            cobra.Metabolite("a_c", name="A", formula="C", charge=0, compartment="c"): -1,
            cobra.Metabolite("b_c", name="B", formula="C", charge=0, compartment="c"): 1,
        })
        return candidate

    draft = cobra.Model("historical_draft")
    draft.add_reactions([reaction("existing")])
    source = cobra.Reaction("source", lower_bound=0, upper_bound=10)
    source.add_metabolites({draft.metabolites.get_by_id("a_c"): 1})
    sink = cobra.Reaction("sink")
    sink.add_metabolites({draft.metabolites.get_by_id("b_c"): -1})
    draft.add_reactions([source, sink])
    draft.objective = sink
    cobra.io.save_yaml_model(draft, str(work / f"model2{name}.yml"))
    reference = cobra.Model("reference")
    reference.add_reactions([reaction("reference_marker")])
    cobra.io.write_sbml_model(reference, str(resources / "models/reference.xml"))
    pool = cobra.Model("original_pool")
    pool.add_reactions([reaction(f"rhea_{identifier}_c") for identifier in ("10000", "10001", "20000", "30000")])
    cobra.io.save_json_model(pool, str(resources / "models/reaction_pool_final.json"))
    yield name, resources, work, output
    cobra.Configuration().solver = original_solver


def test_parser_defaults_to_original_backend():
    parser = argparse.ArgumentParser()
    pipeline.add_pipeline_arguments(parser)
    args = parser.parse_args([])
    assert args.annotation_backend == "legacy"
    assert args.specificity_scores is None
    assert args.ensemble_threshold == 0.4
    assert parser.parse_args(["--annotation-backend", "database"]).annotation_backend == "database"


def test_parser_and_legacy_validation_do_not_load_experimental_assets():
    script = """
import argparse
import importlib.abc
from pathlib import Path
import sys
blocked = {'src.resource_loader', 'src.annotation_database', 'src.ec_specificity',
           'GENERATE_POOL_NEW.mapping_pipeline.resource_loader',
           'src.add_reactions_based_pool', 'sqlite3'}
class RejectExperimental(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname in blocked:
            raise AssertionError('Experimental import: ' + fullname)
sys.meta_path.insert(0, RejectExperimental())
from src.annotation_pipeline import add_pipeline_arguments, validate_annotation_options
def forbid_file_probe(*args, **kwargs):
    raise AssertionError('Default parser/legacy validation probed the filesystem')
Path.is_file = forbid_file_probe
Path.exists = forbid_file_probe
parser = argparse.ArgumentParser()
add_pipeline_arguments(parser)
args = parser.parse_args([])
assert args.annotation_backend == 'legacy'
validate_annotation_options('legacy', annotation_db='/unavailable/annotation.sqlite')
assert blocked.isdisjoint(sys.modules)
"""
    completed = subprocess.run([sys.executable, "-c", script], cwd=REPOSITORY_ROOT,
                               capture_output=True, text=True, timeout=30)
    assert completed.returncode == 0, completed.stdout + completed.stderr


def test_default_runs_old_resources_end_to_end_without_changing_sources(original_workflow):
    name, resources, work, output = original_workflow
    snapshots = {path: path.read_bytes() for root in (resources, work)
                 for path in root.rglob("*") if path.is_file()}
    assert not (resources / "ALPHAGEM-RESOURCES").exists()
    assert not (resources / "GENERATE_POOL_NEW").exists()
    report = pipeline.run_annotation_stage(
        name, "reference.xml", work_dir=work, output_dir=output, resource_root=resources,
        annotation_db=resources / "does-not-exist.sqlite",
    )
    assert report["backend"] == "legacy"
    assert report["ensemble_rows"] == 3
    assert report["gpr_reactions"] == 2
    assert report["insertion"]["counts"] == {"added": 2}
    assert report["insertion"]["objective_before"]["value"] == pytest.approx(10)
    assert report["insertion"]["objective_after"]["value"] == pytest.approx(10)
    result = cobra.io.load_yaml_model(str(output / f"{name}-GEM_withgaps.yml"))
    assert {reaction.id for reaction in result.reactions} == {
        "existing", "source", "sink", "rhea_10001_c", "rhea_20000_c",
    }
    assert result.reactions.get_by_id("rhea_20000_c").gene_reaction_rule == "gene1"
    assert all(path.read_bytes() == content for path, content in snapshots.items())
    assert not (output / f"model2{name}.yml").exists()
    assert not list(output.rglob("*specificity*"))
    assert json.loads((output / "legacy_annotation_run.json").read_text()) == report


def test_legacy_execution_never_imports_experimental_backend(original_workflow):
    name, resources, work, output = original_workflow
    script = """
import importlib.abc
import sys
blocked = {'src.resource_loader', 'src.annotation_database', 'src.ec_specificity',
           'GENERATE_POOL_NEW.mapping_pipeline.resource_loader',
           'src.add_reactions_based_pool', 'src.multiple_annotition_for_nonhomogene',
           'src.general_reactions_to_spe'}
class RejectExperimental(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname in blocked:
            raise AssertionError('Experimental import: ' + fullname)
sys.meta_path.insert(0, RejectExperimental())
import cobra
cobra.Configuration().solver = 'glpk'
from src import legacy_reaction_insertion
legacy_reaction_insertion.ensure_solver = lambda: 'glpk'
from src.annotation_pipeline import run_annotation_stage
name, resources, work, output = sys.argv[1:]
report = run_annotation_stage(name, 'reference.xml', resource_root=resources,
                              work_dir=work, output_dir=output)
assert report['insertion']['counts'] == {'added': 2}
assert blocked.isdisjoint(sys.modules)
"""
    completed = subprocess.run([sys.executable, "-c", script, name, str(resources), str(work), str(output)],
                               cwd=REPOSITORY_ROOT, capture_output=True, text=True, timeout=60)
    assert completed.returncode == 0, completed.stdout + completed.stderr


@pytest.mark.parametrize("entrypoint", ["AlphaGEM", "src.main"])
def test_main_entrypoint_help_never_imports_experimental_backend(entrypoint):
    script = """
import importlib.abc
import runpy
import sys
blocked = {'src.resource_loader', 'src.annotation_database', 'src.ec_specificity',
           'GENERATE_POOL_NEW.mapping_pipeline.resource_loader',
           'src.add_reactions_based_pool', 'src.multiple_annotition_for_nonhomogene',
           'src.general_reactions_to_spe', 'resource_loader', 'annotation_database',
           'ec_specificity', 'add_reactions_based_pool',
           'multiple_annotition_for_nonhomogene', 'general_reactions_to_spe'}
class RejectExperimental(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname in blocked:
            raise AssertionError('Experimental import: ' + fullname)
sys.meta_path.insert(0, RejectExperimental())
entrypoint = sys.argv[1]
sys.argv = [entrypoint, '--help']
try:
    runpy.run_module(entrypoint, run_name='__main__')
except SystemExit as error:
    assert error.code == 0
else:
    raise AssertionError('Help should exit before executing the pipeline')
assert blocked.isdisjoint(sys.modules)
"""
    completed = subprocess.run([sys.executable, "-c", script, entrypoint], cwd=REPOSITORY_ROOT,
                               capture_output=True, text=True, timeout=60)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "--annotation-backend {legacy,database,agd}" in completed.stdout
    assert "(default: legacy)" in " ".join(completed.stdout.split())


def test_legacy_specificity_input_requires_explicit_database_selection(tmp_path):
    with pytest.raises(ValueError, match="requires --annotation-backend database"):
        pipeline.run_annotation_stage("unused", "unused.xml", specificity_scores=tmp_path / "scores.json")


@pytest.mark.parametrize("missing_input", ["draft", "rdf", "pool", "clean"])
def test_missing_legacy_input_fails_before_annotation_or_output(original_workflow, monkeypatch, missing_input):
    from src import legacy_annotation

    name, resources, work, output = original_workflow
    missing = {
        "draft": work / f"model2{name}.yml",
        "rdf": resources / "rhea/rhea.rdf",
        "pool": resources / "models/reaction_pool_final.json",
        "clean": work / f"{name}_homoleft_maxsep.csv",
    }[missing_input]
    missing.rename(missing.with_suffix(".missing"))

    def reject_annotation(*args, **kwargs):
        pytest.fail("Missing inputs must fail before annotation starts")

    monkeypatch.setattr(legacy_annotation, "nonhome", reject_annotation)
    with pytest.raises(FileNotFoundError, match="Legacy annotation inputs missing") as error:
        pipeline.run_annotation_stage(name, "reference.xml", resource_root=resources,
                                      work_dir=work, output_dir=output)
    assert str(missing) in str(error.value)
    assert not output.exists()


@pytest.mark.parametrize("backend,threshold", [("typo", 0.4), ("legacy", -0.1), ("legacy", 0.9)])
def test_invalid_annotation_options_fail_before_backend_io(backend, threshold):
    with pytest.raises(ValueError):
        pipeline.run_annotation_stage("unused", "unused.xml", annotation_backend=backend,
                                      ensemble_threshold=threshold)


def test_database_backend_remains_explicit_opt_in(tmp_path, monkeypatch):
    database, scores = tmp_path / "annotation.sqlite", tmp_path / "scores.json"
    database.touch()
    scores.write_text("{}")
    work = tmp_path / "work"
    annotation_calls, insertion_calls = [], []
    annotation_module = types.ModuleType("src.ec_specificity")
    insertion_module = types.ModuleType("src.add_reactions_based_pool")

    def annotate(*args, **kwargs):
        annotation_calls.append((args, kwargs))
        return {"status": "mocked"}

    def insert(*args, **kwargs):
        insertion_calls.append((args, kwargs))
        return {"status": "mocked"}

    annotation_module.run_annotation = annotate
    insertion_module.model_reaction = insert
    monkeypatch.setitem(sys.modules, annotation_module.__name__, annotation_module)
    monkeypatch.setitem(sys.modules, insertion_module.__name__, insertion_module)
    report = pipeline.run_annotation_stage(
        "test", "ref.xml", annotation_backend="database", annotation_db=database,
        specificity_scores=scores, specificity_threshold=0.85, specificity_margin=0.15,
        ensemble_threshold=0.5, work_dir=work,
    )
    assert report["backend"] == "database"
    assert annotation_calls[0][0] == ("test", database, scores)
    assert annotation_calls[0][1]["specificity_threshold"] == 0.85
    assert annotation_calls[0][1]["specificity_margin"] == 0.15
    assert annotation_calls[0][1]["ensemble_threshold"] == 0.5
    assert insertion_calls == [(("test", "ref.xml"), {"annotation_db": database, "work_dir": work})]


@pytest.mark.parametrize("destination", ["source", "nonempty", "file", "symlink"])
def test_resume_cli_protects_saved_outputs_before_solver_selection(tmp_path, monkeypatch, destination):
    from src import solver_config

    work = tmp_path / "saved"
    work.mkdir()
    sentinel = work / "previous-result.txt"
    sentinel.write_text("keep")
    output = tmp_path / "output"
    if destination == "source":
        output = work
    elif destination == "nonempty":
        output.mkdir()
        (output / "existing.txt").write_text("keep")
    elif destination == "file":
        output.write_text("keep")
    else:
        output.symlink_to(work, target_is_directory=True)

    def reject_solver(*args, **kwargs):
        pytest.fail("Unsafe output must be rejected before solver selection")

    monkeypatch.setattr(solver_config, "select_solver", reject_solver)
    with pytest.raises(SystemExit) as error:
        pipeline.main(["--name", "test", "--refmodel", "ref.xml", "--work-dir", str(work),
                       "--output-dir", str(output)])
    assert error.value.code == 2
    assert sentinel.read_text() == "keep"
