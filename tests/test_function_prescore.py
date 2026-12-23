"""Audit EC-only votes with real file layouts but no learned models or AGD assets."""

import csv
import json

from openpyxl import Workbook, load_workbook
import pytest

from src.function_prescore import prescore


def _archive(root):
    work = root / "test"
    plm = root / "plm"
    work.mkdir()
    plm.mkdir()
    (work / "test_homoleft_maxsep.csv").write_text(
        "sp|a|a,EC:1.1.1.1/0.91,EC:1.1.1.2/0.8,EC:1.1.2.1/0.7\n"
        "sp|b|b,EC:2.1.1.3/0.42\n"
        "c,EC:2.1.1.4/0.91,EC:1.3.1.1/1\n"
    )
    (work / "test_deepec_result").mkdir()
    (work / "test_deepec_result/DeepECv2_result.txt").write_text(
        "sequence_ID\tprediction\nsp|a|a\tEC:1.1.1.2;EC:1.1.1.2;EC:1.1.2.1\n"
        "b\tNone\nc\tEC:2.1.1.-;EC:1.3.1.n1;EC:1.3.1.1\n"
    )
    book = Workbook()
    sheet = book.active
    sheet.append([None, 0, "EC", "Rec"])
    sheet.append([0, "a", "1.1.1.3", "R12345"])
    sheet.append([1, "b", "2.1.1.3,2.1.1.3", "R12345"])
    book.save(work / "eggec2test.xlsx")
    (plm / "plmsearch_ec.tsv").write_text(
        "gene_id\tec\tscore\treference_count\trelease\nb\t2.1.1.3\t1.0\t2\tR\n"
        "b\t2.1.1.4\t0.95\t1\tR\n"
    )
    (plm / "plmsearch_ec_hits.tsv").write_text(
        "gene_id\treference_id\tec\tscore\trelease\tidentical\n"
        "b\tx\t2.1.1.3\t1\tR\t1\nb\ty\t2.1.1.3\t0.96\tR\t0\nb\ty\t2.1.1.4\t0.95\tR\t0\n"
    )
    return work, plm


def _read(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter="\t"))


def test_renamed_ec_merges_votes_before_threshold_but_never_crosses_genes(tmp_path):
    work, plm = _archive(tmp_path)
    out = tmp_path / "out"
    aliases = {"1.1.1.1": ("1.1.1.2", "transferred"), "1.3.1.1": (None, "split")}
    result = prescore(work, plm, out, targets={"a", "b", "c"}, allow_unbound=True,
                      normalize=lambda x: aliases.get(x, x))
    assert result == [
        dict(gene_id="a", ec="1.1.1.2", sources=["clean", "deepec"], score=0.4),
        dict(gene_id="b", ec="2.1.1.3", sources=["eggnog", "plmsearch"], score=0.4),
    ]
    scores = _read(out / "function_scores.tsv")
    assert [(r["gene_id"], r["ec"], float(r["score"])) for r in scores] == [
        ("a", "1.1.1.2", 0.4), ("a", "1.1.1.3", 0.3), ("a", "1.1.2.1", 0.2),
        ("b", "2.1.1.3", 0.4), ("b", "2.1.1.4", 0.1), ("c", "2.1.1.4", 0.2),
    ]
    assert len(list(load_workbook(out / "function_scores.xlsx").active.values)) == 1 + len(scores)
    audit = _read(out / "protein_ec_evidence.tsv")
    assert {r["normalization"] for r in audit} >= {"transferred", "split", "invalid"}
    assert {r["status"] for r in audit} == {
        "counted", "no_ec", "below_clean_threshold", "incomplete_or_invalid_ec",
        "unresolved_ec", "duplicate_source",
    }
    hits = [r for r in audit if r["source"] == "plmsearch" and r["ec"] == "2.1.1.3"]
    assert [(r["reference_count"], r["identical_count"], r["weight"]) for r in hits] == [("2", "1", "0.1")]
    assert json.loads((out / "report.json").read_text())["counts"]["passed_genes"] == 2
    with pytest.raises(FileExistsError):
        prescore(work, plm, out, targets={"a", "b", "c"})


def test_untested_or_inconsistent_inputs_never_become_zero_votes(tmp_path):
    work, plm = _archive(tmp_path)
    out = tmp_path / "out"
    with pytest.raises(FileNotFoundError, match="manifest"):
        prescore(work, plm, out, targets={"a", "b", "c"})
    with pytest.raises(ValueError, match="Missing clean"):
        prescore(work, plm, out, targets={"a", "b", "c", "unscored"}, allow_unbound=True)
    hits = plm / "plmsearch_ec_hits.tsv"
    hits.write_text(hits.read_text().replace("1\tR\t1", "0.96\tR\t1"))
    with pytest.raises(ValueError, match="disagrees"):
        prescore(work, plm, out, targets={"a", "b", "c"}, allow_unbound=True)
    assert not out.exists()


def test_empty_worklist_is_distinct_from_missing_inputs(tmp_path):
    work, plm = _archive(tmp_path)
    for path in plm.glob("*.tsv"):
        path.write_text(path.read_text().splitlines()[0] + "\n")
    out = tmp_path / "out"
    assert not prescore(work, plm, out, targets=set(), allow_unbound=True)
    assert not _read(out / "protein_ec_evidence.tsv")
    assert json.loads((out / "report.json").read_text())["status"] == "nothing_to_score"
    (plm / "plmsearch_ec.tsv").unlink()
    with pytest.raises(FileNotFoundError):
        prescore(work, plm, tmp_path / "new", targets=set(), allow_unbound=True)


def _bound_archive(tmp_path):
    from src.ec_specificity import content_digest, file_digest

    work, plm = _archive(tmp_path)
    fasta = work / "test.fasta"
    fasta.write_text(">a\nMGA\n>b\nMGT\n>c\nMGP\n")
    manifest = dict(schema="plmsearch-ec-v1", status="completed", release="R", threshold=0.9,
                    reference_sha256="f" * 64,
                    targets_sha256=content_digest({"a": "MGA", "b": "MGT", "c": "MGP"}),
                    files={p.name: file_digest(p) for p in plm.glob("*.tsv")},
                    counts=dict(targets=3, gene_ec=2, hit_rows=3))
    (plm / "plmsearch_ec_manifest.json").write_text(json.dumps(manifest))
    return work, plm


def test_refresh_only_fills_missing_deepec_and_cannot_vote_as_clean(tmp_path, monkeypatch):
    work, plm = _bound_archive(tmp_path)

    def align(queries, existing, index, stage):
        assert queries == {"a": "MGA", "b": "MGT", "c": "MGP"}
        assert set(existing) == {"a", "c"}
        return [("b", "2.1.1.4")]

    monkeypatch.setattr("src.ec_refresh.refresh_calls", align)
    out = tmp_path / "out"
    kwargs = dict(targets={"a", "b", "c"}, reference_sha256="f" * 64,
                  normalize=lambda ec: (ec, "current"), refresh_index=tmp_path)
    passed = prescore(work, plm, out, **kwargs)
    assert [(x["gene_id"], x["ec"]) for x in passed] == [
        ("a", "1.1.1.2"), ("b", "2.1.1.3"), ("c", "1.3.1.1"),
    ]
    row = next(x for x in _read(out / "function_scores.tsv")
               if x["gene_id"] == "b" and x["ec"] == "2.1.1.4")
    assert row["sources"] == "deepec;plmsearch" and float(row["score"]) == 0.3
    monkeypatch.setattr("src.ec_refresh.refresh_calls", lambda *args: [("a", "1.1.1.1")])
    with pytest.raises(ValueError, match="Invalid DeepEC supplemental"):
        prescore(work, plm, tmp_path / "rejected", **kwargs)


def test_stale_search_cannot_bind_the_same_ids_to_other_sequences(tmp_path):
    work, plm = _bound_archive(tmp_path)
    prescore(work, plm, tmp_path / "bound", targets={"a", "b", "c"}, reference_sha256="f" * 64)
    with pytest.raises(ValueError, match="manifest"):
        prescore(work, plm, tmp_path / "other-db", targets={"a", "b", "c"}, reference_sha256="d" * 64)
    with pytest.raises(ValueError, match="manifest"):
        prescore(work, plm, tmp_path / "other-threshold", targets={"a", "b", "c"}, plm_threshold=0.8)
    (work / "test.fasta").write_text(">a\nMGA\n>b\nMGA\n>c\nMGP\n")
    with pytest.raises(ValueError, match="manifest"):
        prescore(work, plm, tmp_path / "stale", targets={"a", "b", "c"})


def test_fasta_normalization_rejects_duplicate_identifiers_and_internal_stops(tmp_path):
    from src.ec_fasta import _normalize

    source = tmp_path / "raw.fasta"
    source.write_text(">tr|id|description extra\nmka*\n>abc\nMG\n")
    dst = tmp_path / "out.fasta"
    assert _normalize(source, dst) == {"id", "abc"}
    assert dst.read_text() == ">sp|id|id\nMKA\n>sp|abc|abc\nMG\n"
    for i, invalid in enumerate([">sp|a|y\nM\n>a\nM\n", ">b\nM*K\n", ">../path\nM\n", ""]):
        source.write_text(invalid)
        with pytest.raises(ValueError):
            _normalize(source, tmp_path / str(i))


def test_eggnog_reads_column_names_and_distinguishes_no_hit_from_no_output(tmp_path):
    from src.ec_fasta import _egg_table

    raw = tmp_path / "eggnog"
    dest = tmp_path / "out.xlsx"
    raw.write_text("## metadata\n#query\tKEGG_Reaction\tEC\nsp|a|a\tR00001\t1.1.1.1\n")
    assert _egg_table(raw, dest, {"a", "b"}) == 1
    assert list(load_workbook(dest).active.values)[1] == ("a", "1.1.1.1", "R00001")
    raw.write_text("#query\tEC\tKEGG_Reaction\n")
    assert _egg_table(raw, dest, {"a"}) == 0
    raw.write_text("## missing all actual output\n")
    with pytest.raises(ValueError, match="Missing eggNOG"):
        _egg_table(raw, dest, {"a"})


def test_changed_tool_result_is_not_reused_from_a_fasta_archive(tmp_path):
    from src.ec_specificity import file_digest

    work, plm = _archive(tmp_path)
    (work / "test.fasta").write_text(">a\nMGA\n>b\nMGT\n>c\nMGP\n")
    files = {str(path.relative_to(work)): file_digest(path) for path in work.rglob("*") if path.is_file()}
    (work / "ec_fasta_manifest.json").write_text(json.dumps({
        "schema": "ec-fasta-v1", "status": "completed", "files": files,
    }))
    (work / "test_homoleft_maxsep.csv").write_text("a,EC:1.1.1.1/0.95\n")
    with pytest.raises(ValueError, match="archive"):
        prescore(work, plm, tmp_path / "invalid", targets={"a", "b", "c"}, allow_unbound=True)


def test_failed_diamond_call_stops_deepec_child(tmp_path, monkeypatch):
    import subprocess
    from src.deepec_runtime import _diamond

    diamond = tmp_path / "diamond"
    diamond.write_text("#!/bin/sh\nexit 19\n")
    diamond.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(subprocess.CalledProcessError) as exc:
        _diamond(tmp_path, tmp_path)
    assert exc.value.returncode == 19
