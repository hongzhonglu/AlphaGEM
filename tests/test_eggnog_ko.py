"""KO evidence cannot self-confirm, multiply an eggNOG vote or cross target IDs."""
import csv
import json

from openpyxl import Workbook
import pytest

from src import eggnog_ko
from src.ec_specificity import file_digest
from src.function_prescore import prescore


@pytest.fixture
def cohort(tmp_path, monkeypatch):
    work = tmp_path / "w"
    work.mkdir()
    index = tmp_path / "ko_ec.tsv"
    index.write_text("ko:K00001\tec:1.1.1.1\nko:K00002\tec:1.1.1.1\n"
                     "ko:K00002\tec:1.1.1.2\nko:K00003\tec:1.1.1.3\n")
    monkeypatch.setattr(eggnog_ko, "KO_SHA256", file_digest(index))
    genes = {"ok", "self", "model", "same", "direct", "multi", "ambiguous", "retired", "unseen", "alias"}
    (work / "w_homoleft_maxsep.csv").write_text("".join(f"{g},EC:2.2.2.2/0.1\n" for g in genes))
    (work / "w_deepec_result").mkdir()
    (work / "w_deepec_result/DeepECv2_result.txt").write_text(
        "sequence_ID\tprediction\n" + "".join(f"{g}\tNone\n" for g in genes))
    book = Workbook()
    book.active.append(["gene", "EC", "Rec"])
    book.active.append(["direct", "3.3.3.3", "R00001"])
    book.save(work / "eggec2w.xlsx")
    raw = work / "testw.emapper.annotations"
    ko = {"multi": "ko:K00001,ko:K00003", "ambiguous": "ko:K00002", "retired": "ko:K00003"}
    with raw.open("w") as out:
        out.write("#query\tKEGG_ko\tEC\n")
        for g in genes - {"unseen"}:
            out.write(f"sp|{g}|{g}\t{ko.get(g,'ko:K00001')}\t{'3.3.3.3' if g == 'direct' else '-'}\n")
    with (work / "plmsearch_ec_hits.tsv").open("w") as hits, (work / "plmsearch_ec.tsv").open("w") as table:
        hits.write("gene_id\treference_id\tec\tscore\trelease\tidentical\tsame_accession\tsame_model_input\n")
        table.write("gene_id\tec\tscore\trelease\treference_count\n")
        for g in genes:
            n = 2 if g == "ok" else 1
            ec = "1.1.1.3" if g == "retired" else "1.1.1.1"
            table.write(f"{g}\t{ec}\t0.99\tver\t{n}\n")
            for j in range(n):
                ref = g if g == "self" else str(j)
                hits.write(f"{g}\t{ref}\t{ec}\t0.99\tver\t{int(g=='same')}\t"
                           f"{int(g=='alias')}\t{int(g=='model')}\n")
    return dict(work=work, plm_dir=work, output=tmp_path / "out", targets=genes, allow_unbound=True,
                ko_index=index, normalize=lambda ec: (ec, "unverified" if ec == "1.1.1.3" else "current"))


def test_single_ko_needs_agd_and_nonself_plm(cohort):
    assert prescore(**cohort) == [
        dict(gene_id="ok", ec="1.1.1.1", score=0.4, sources=["eggnog", "plmsearch"])]
    dest = cohort["output"]
    with (dest / "eggnog_ko.tsv").open() as f:
        rows = {r["gene_id"]: r for r in csv.DictReader(f, delimiter="\t")}
    assert rows["ok"]["nonself_hits"] == "2"
    assert all(rows[g]["status"] == "no_nonself_plm" for g in ("self", "model", "same", "alias"))
    assert rows["direct"]["status"] == "existing_egg_ec"
    assert rows["unseen"]["status"] == "no_eggnog_hit"
    assert rows["multi"]["status"] == "multiple_or_invalid_ko"
    assert rows["ambiguous"]["status"] == "ambiguous_ec"
    assert rows["retired"]["status"] == "not_current"
    report = json.loads((dest / "report.json").read_text())
    assert report["input_sha256"]["ko"] == eggnog_ko.KO_SHA256
    assert report["outputs_sha256"]["eggnog_ko.tsv"] == file_digest(dest / "eggnog_ko.tsv")
    assert sum(report["counts"]["ko"].values()) == len(cohort["targets"])


def test_disagreeing_eggnog_inputs_and_stale_resource_fail_closed(cohort):
    raw = cohort["work"] / "testw.emapper.annotations"
    raw.write_text(raw.read_text().replace("3.3.3.3", "-"))
    with pytest.raises(ValueError, match="disagree"):
        prescore(**cohort)
    cohort["ko_index"].write_text("ko:K00001\tec:2.2.2.2\n")
    with pytest.raises(ValueError, match="pinned"):
        prescore(**cohort)
    assert not cohort["output"].exists()


@pytest.mark.parametrize("also_current", [False, True])
def test_ko_joins_transferred_plm_hits_and_deduplicates_accessions(cohort, also_current):
    work = cohort["work"]
    original = cohort["normalize"]
    cohort["normalize"] = lambda ec: ("1.1.1.1", "transferred") if ec == "1.1.1.9" else original(ec)
    table = work / "plmsearch_ec.tsv"
    hits = work / "plmsearch_ec_hits.tsv"
    table.write_text(table.read_text().replace("ok\t1.1.1.1", "ok\t1.1.1.9"))
    hits.write_text(hits.read_text().replace("ok\t0\t1.1.1.1", "ok\t0\t1.1.1.9")
                    .replace("ok\t1\t1.1.1.1", "ok\t1\t1.1.1.9"))
    if also_current:
        table.write_text(table.read_text() + "ok\t1.1.1.1\t0.99\tver\t1\n")
        hits.write_text(hits.read_text() + "ok\t0\t1.1.1.1\t0.99\tver\t0\t0\t0\n")
    assert prescore(**cohort) == [
        dict(gene_id="ok", ec="1.1.1.1", score=0.4, sources=["eggnog", "plmsearch"])]
    with (cohort["output"] / "eggnog_ko.tsv").open() as f:
        row = next(r for r in csv.DictReader(f, delimiter="\t") if r["gene_id"] == "ok")
    assert row["nonself_hits"] == "2"
