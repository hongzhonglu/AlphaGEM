"""Coverage diagnostics must not mix cohorts or infer negatives from missing annotations."""

from collections import Counter
import json
import sqlite3
from types import SimpleNamespace

from openpyxl import Workbook
import pytest

from src import ec_handoff
from src.ec_benchmark_report import (
    _Coverage, _comparison, _pilot_counts, _pilot_row, _project, _run, _validate_cohort,
)
from src.ec_specificity import content_digest, file_digest


def test_old_projection_distinguishes_missing_from_incomplete_and_deduplicates_ec():
    labels = {"A": {"1.1.1.1"}, "B": {"1.1.1.1", "1.1.1.2"}, "C": set()}
    assert _project({"A", "B", "C", "D"}, labels) == ({"1.1.1.1", "1.1.1.2"}, 1, 1)


def test_empty_worklist_has_explicit_zeroes_in_archive_table():
    counts = _comparison({}, {}, {}, {})
    for field in ("old_raw_genes", "old_refs", "missing_refs", "incomplete_refs", "old_projected_genes"):
        assert counts[field] == 0


def test_pilot_partition_must_match_original_archive_and_worklist():
    cases = {"c1": {"蛋白编号": "a", "归档": "w"}, "c2": {"蛋白编号": "b", "归档": "w"}}
    cohort = dict(cases={"a": "c1", "b": "c2"}, reused=["a"], recalculated=["b"])
    original = {"a": "MGT", "other": "MGS"}
    _validate_cohort("w", cohort, cases, original)
    for invalid in [dict(cohort, reused=["a", "b"]), dict(cohort, reused=["b"], recalculated=["a"]),
                    dict(cohort, recalculated=["b", "b"])]:
        with pytest.raises(ValueError, match="partition"):
            _validate_cohort("w", invalid, cases, original)
    with pytest.raises(ValueError, match="Mismatched pilot case"):
        _validate_cohort("wrong", cohort, cases, original)


def test_coverage_comparison_freezes_other_votes_and_only_counts_submitted_targets():
    old = {"g": {"A", "C"}, "outside": {"B"}}
    labels = {"A": {"1.1.1.1", "1.1.1.3"}, "B": {"1.1.1.2"}, "C": {"1.1.1.1"}}
    scores = {("g", "1.1.1.1"): (0.3, "eggnog"),
              ("h", "1.1.1.2"): (0.4, "eggnog;plmsearch"),
              ("g", "1.1.1.3"): (0.5, "clean;deepec;plmsearch")}
    projected_ec = set()
    result = _comparison({"g", "h", "no_hits"}, old, labels, scores, projected_ec=projected_ec)
    assert projected_ec == {"1.1.1.1", "1.1.1.3"}
    assert result["projected_genes"] == result["passed_gene_gain"] == 1
    assert result["passed_genes"] == 2 and result["passed_gene_loss"] == 0
    assert result["targets"] == 3 and result["old_raw_genes"] == 1
    assert result["old_projected_ec"] == result["new_plm_ec"] == 2
    assert result["shared"] == result["old_only"] == result["new_only"] == 1
    assert result["projected_pass"] == result["passed"] == 2
    assert result["pass_gain"] == result["pass_loss"] == result["plm_decisive"] == 1


def test_coverage_unions_references_and_ec_codes_without_merging_archive_targets():
    coverage = _Coverage()
    labels = {"A": {"1.1.1.1"}, "B": {"1.1.1.2"}, "C": set(), "outside": {"1.1.1.9"}}
    # A reference with two labels produces two hit rows, not two unique accessions.
    a, b, c = (("g", f"1.1.1.{i}") for i in (1, 2, 3))
    plm, other = (0.4, "eggnog;plmsearch"), (0.4, "clean;deepec")
    hit = dict(gene_id="g", reference_id="D")
    coverage.add({"g", "zero"}, {"g": {"B", "C", "missing"}, "pilot": {"outside"}},
                 [dict(hit, ec=a[1]), dict(hit, ec=c[1])],
                 {a: plm, b: other, c: (0.1, "plmsearch")}, {a: 27})
    # The same local gene ID occurs in a second archive. A is shared across archives.
    coverage.add({"g"}, {"g": {"A", "B"}}, [dict(hit, reference_id="A", ec=a[1])],
                 {a: plm}, {a: 27})
    result = coverage.summary(labels)
    assert result["references"] == {"old": 4, "new": 2, "shared": 1, "gained": 1, "lost": 3}
    assert result["lost_reference_sources"] == {"absent": 1, "no_valid_ec": 1, "labelled": 1}
    assert result["plm_ec"] == {"old": 2, "new": 2, "shared": 1, "gained": 1, "lost": 1}
    assert (result["targets"], result["passed_genes"], result["mapped_genes"]) == (3, 2, 2)
    assert (result["passed_gene_ec"], result["mapped_gene_ec"]) == (3, 2)
    assert (result["passed_ec"], result["mapped_ec"]) == (2, 1)
    assert result["gene_ec_coverage"] == pytest.approx(2 / 3)
    assert result["ec_coverage"] == 0.5


def test_empty_denominator_is_not_a_zero_retrieval_rate():
    coverage = _Coverage()
    coverage.add({"unannotated"}, {}, [], {}, {})
    result = coverage.summary({})
    assert result["passed_genes"] == result["passed_ec"] == result["passed_gene_ec"] == 0
    assert result["ec_coverage"] is None and result["gene_ec_coverage"] is None


@pytest.mark.parametrize("other_score", [0.0, 0.4])
def test_pilot_exclusion_separates_the_target_from_other_passing_codes(other_score):
    ec = "4.4.1.13"
    case = {"案例": "test", "归档": "archive", "蛋白编号": "g", "泛反应主号": "RHEA:18121",
            "最高来源分上限": "0.1", "具体子式数": "7", "目标同序列子式记录": "无"}
    other = {("g", "1.1.1.1"): (other_score, "clean;deepec")} if other_score else {}
    runs = {"all": ({**other, ("g", ec): (0.4, "eggnog;plmsearch")}, Counter({("g", ec): 27}), {}),
            "exclude": ({**other, ("g", ec): (0.3, "eggnog")}, Counter(), {})}
    row = _pilot_row(case, ec, {"reused": []}, {"g": {"lost"}}, {}, runs, Counter(identical=1))
    result = _pilot_counts([row])
    assert result["self_dependent"] == result["missing_projection"] == 1
    assert result["all"]["target_mapped"] == 1 and not result["exclude"]["target_pass"]
    assert result["exclude"]["any_pass"] == int(bool(other_score))
    assert row["exclude_status"] == "低于0.4"
    reused = dict(row, original_direct_target=True, exclude_passed=True, exclude_equations=27,
                  exclude_status="可检索", exclude_passed_ec=ec, self_dependent=False)
    grouped = _pilot_counts([row, reused])
    assert grouped["all"]["reused_target_pass"] == grouped["all"]["recalculated_target_pass"] == 1
    assert grouped["exclude"]["reused_target_pass"] == 1
    assert grouped["exclude"]["recalculated_target_pass"] == 0


@pytest.fixture
def archive(tmp_path, monkeypatch):
    """Exercise the real handoff with a shared reaction, an unmapped EC and no search hits."""
    work, output = tmp_path / "t", tmp_path / "run"
    work.mkdir()
    for prefix in ("t", "t_homoleft"):
        (work / f"{prefix}.fasta").write_text(">g\nMGT\n")
    (work / "t_homoleft_maxsep.csv").write_text("g,EC:1.1.1.1/1,EC:1.1.1.2/1,EC:1.1.1.3/1\n")
    (work / "t_deepec_result").mkdir()
    (work / "t_deepec_result/DeepECv2_result.txt").write_text(
        "sequence_ID\tprediction\ng\t1.1.1.1;1.1.1.2;1.1.1.3\n")
    book = Workbook()
    book.active.append(["gene", "EC"])
    book.save(work / "eggec2t.xlsx")
    ref = SimpleNamespace(manifest={"reference_sha256": "a" * 64})

    def search(work, reference, folder, *, targets, exclude_self, **kwargs):
        folder.mkdir()
        (folder / "plmsearch_ec.tsv").write_text("gene_id\tec\tscore\trelease\treference_count\n")
        (folder / "plmsearch_ec_hits.tsv").write_text("gene_id\tec\tscore\trelease\treference_id\tidentical\n")
        manifest = dict(schema="plmsearch-ec-v1", status="completed", release="test", threshold=0.9,
                        **reference.manifest, targets_sha256=content_digest(targets), exclude_self=exclude_self,
                        counts=dict(targets=len(targets), gene_ec=0, hit_rows=0),
                        files={p.name: file_digest(p) for p in folder.glob("*.tsv")})
        (folder / "plmsearch_ec_manifest.json").write_text(json.dumps(manifest))
        return manifest

    monkeypatch.setattr(ec_handoff, "search_ec", search)
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            create table meta(key, value);
            insert into meta values ('agd_sha256', 'test');
            create table ec_alias(ec, canonical_ec, reason);
            create table ec_gap(ec, reason);
            create table ec_specific(ec, reaction_id, basis);
            insert into ec_specific values ('1.1.1.1','r','agd'), ('1.1.1.2','r','agd');
            create table term(reaction_id, slot, metabolite_id, role, coefficient);
            create table compound(metabolite_id, smiles);
            insert into compound values ('a','C'), ('b','C');
            insert into term values ('r',1,'a',0,'-1'), ('r',2,'b',0,'1');
        """)
        ec_handoff.prepare_archive(work, db, ref, output, index_sha256="test")
    return output


def test_shared_reaction_counts_once_per_gene_and_once_for_each_supporting_ec(archive):
    _, mapped, info = _run(archive, {"g": "MGT"}, False, set())
    assert mapped == {("g", "1.1.1.1"): 1, ("g", "1.1.1.2"): 1}
    assert info["gene_reactions"] == 1 and info["before_dedup"] == 2
    assert info["unmapped_gene_ec"] == {"no_specific_equation": 1}


@pytest.mark.parametrize("file", ["function_scores.xlsx", "function_scores.tsv", "protein_ec_evidence.tsv",
                                  "plmsearch_ec.tsv", "plmsearch_ec_hits.tsv", "ec_reaction_mapping.tsv"])
def test_changed_files_are_not_accepted_even_when_counts_still_match(archive, file):
    with (archive / file).open("ab") as fh:
        fh.write(b"\n")
    with pytest.raises(ValueError, match="digest"):
        _run(archive, {"g": "MGT"}, False, set())


@pytest.mark.parametrize("key", ["prescore_sha256", "search_sha256", "mapping_sha256"])
def test_rejects_unbound_coverage_inputs(archive, key):
    path = archive / "coverage_report.json"
    info = json.loads(path.read_text())
    info["inputs"][key] = "b" * 64
    path.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="input digest"):
        _run(archive, {"g": "MGT"}, False, set())


@pytest.mark.parametrize("change, error", [
    ("duplicate", "duplicate reaction"), ("unknown", "Unknown"), ("stale", "request digest"),
    ("assignments", "Mapping/request"), ("sequences", "Mapping/request"), ("reactions", "Mapping/request"),
])
def test_rejects_inconsistent_mapping_or_request_even_after_rehashing(archive, change, error):
    request_file, coverage = archive / "ezs_request.json", archive / "coverage_report.json"
    mapping = archive / "ec_reaction_mapping.tsv"
    request = json.loads(request_file.read_text())
    info = json.loads(coverage.read_text())
    if change == "duplicate":
        text = mapping.read_text()
        mapping.write_text(text + text.splitlines()[1] + "\n")
    elif change == "unknown":
        mapping.write_text(mapping.read_text().replace("no_specific_equation", "unknown"))
    elif change == "stale":
        request["sequences"]["g"] = "AAA"
    else:
        request[change].clear()
    if change != "stale":
        request.pop("request_sha256")
        request["inputs"]["mapping_sha256"] = info["inputs"]["mapping_sha256"] = file_digest(mapping)
        request["request_sha256"] = info["request_sha256"] = content_digest(request)
    request_file.write_text(json.dumps(request))
    coverage.write_text(json.dumps(info))
    with pytest.raises(ValueError, match=error):
        _run(archive, {"g": "MGT"}, False, set())
