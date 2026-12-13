"""FASTA-only dispatch tests. Heavy downstream reconstruction is not executed."""
import json
from pathlib import Path
import shutil
import sys
from unittest.mock import Mock

import pytest

from src.auto_reference import _scores, installed_references, rank_references
from src.fasta_handle import rename_genes_in_fasta


@pytest.mark.parametrize("sequence", [
    ">a\nMENK\n>sp|a|translated\nARYF\n",
    ">sp||bad\nMENK\n",
    ">only\nACTGTTAG\n",
    ">missing\n",
    ">a\nMEE*TY\n",
    ">empty-after\nMEE\n>b\n",
    ">a\nMA13N\n",
    "",
])
def test_bad_fasta_cannot_overwrite_an_existing_run(tmp_path, sequence):
    original = tmp_path / "input.faa"
    original.write_text(sequence)
    with pytest.raises(ValueError):
        rename_genes_in_fasta(original, original)
    assert original.read_text() == sequence


def test_template_ranking_does_not_double_count_repeated_matches(tmp_path):
    hits = tmp_path / "matches.tsv"
    hits.write_text("q1 yeast_1 100 80 100 100\n"
                    "q1 yeast_2 90 70 100 100\n"
                    "q2 yeast_1 85 65 100 100\n"
                    "q2 human_1 80 50 100 100\n"
                    "q1 human_2 75 50 100 100\n")
    rows = _scores(hits, {"yeast": 2, "human": 2}, 2)
    assert [r["name"] for r in rows] == ["human", "yeast"]
    assert [r["matches"] for r in rows] == [2, 1]
    assert [r["similarity"] for r in rows] == [0.5, 0.4]


def test_missing_reference_resources_are_not_used(tmp_path):
    assert list(installed_references(tmp_path)) == []
    with pytest.raises(ValueError, match="No installed"):
        rank_references(tmp_path / "input", [])


@pytest.fixture
def frontend(tmp_path, monkeypatch):
    import AlphaGEM as cli

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(cli, "select_solver", Mock())
    monkeypatch.setattr(cli, "load_reference_loci", Mock())
    monkeypatch.setattr(cli, "write_solver_manifest", Mock())
    monkeypatch.setattr(cli.plmsearch_embedding, "embedding_generate", Mock())
    monkeypatch.setattr(cli, "run_homolog_search", Mock())
    monkeypatch.setattr(cli.model_build1, "modelbuild", Mock())
    monkeypatch.setattr(cli.model_build2, "modelbuild", Mock())
    monkeypatch.setattr(cli, "prepare_empty_nonhomolog_inputs", lambda name: True)
    monkeypatch.setattr(cli, "run_annotation_stage", Mock())
    monkeypatch.setattr(cli.gapfilling, "gapfill", Mock())
    return cli


@pytest.mark.skipif(not shutil.which("diamond"), reason="DIAMOND executable required")
def test_fasta_only_uses_real_diamond_then_dispatches_plm(frontend, monkeypatch):
    cli = frontend
    # Synthetic sequences, header and filename deliberately hint at the wrong reference.
    seq = "MAEKRVYAGPDEKWSHINFLMANYKRGDPTIEAQVRNKLYDWEKRGVFIASLNTPHRC"
    Path("ecoli.faa").write_text(">ecoli\n" + seq.lower() + "*\n")
    Path("yeast.fa").write_text(">a\n" + seq + "\n")
    Path("other.fa").write_text(">b\n" + seq[::-1] + "\n")
    monkeypatch.setattr(cli, "installed_references", lambda root: [
        ("ecoli", Path("other.fa")), ("yeast", Path("yeast.fa")),
    ])
    monkeypatch.setattr(sys, "argv", ["AlphaGEM.py", "--fasta", "ecoli.faa"])
    names = set()
    for _ in range(2):
        cli.main()
        name, ref, _ = cli.run_homolog_search.call_args.args
        assert ref == "yeast"
        path = Path("working") / name
        assert (path / f"{name}.fasta").read_text().strip() == ">sp|ecoli|ecoli\n" + seq
        assert json.loads((path / "reference_selection.json").read_text())["method"] == "diamond"
        assert cli.gapfilling.gapfill.call_args.args[:3] == (name, "yeast", "yeast-GEM.xml")
        names.add(name)
    assert len(names) == 2


def test_explicit_reference_does_not_run_ranking(frontend, monkeypatch):
    cli = frontend
    Path("input.faa").write_text(">a\nMELQWV\n")
    monkeypatch.setattr(cli, "rank_references", Mock(side_effect=AssertionError))
    monkeypatch.setattr(sys, "argv", ["AlphaGEM.py", "--name", "existing", "--refname", "strco",
                                      "--fasta", "input.faa", "--mode", "plmsearch"])
    cli.main()
    assert cli.run_homolog_search.call_args.args[:2] == ("existing", "strco")
    assert cli.gapfilling.gapfill.call_args.args[:3] == ("existing", "strco", "Sco-GEM.xml")
