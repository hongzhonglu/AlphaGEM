"""Replay the 18 archived worklists and separate frozen pilot, without changing models."""

import argparse
from collections import Counter
import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from src.agd_ec_coverage import normalize_ec, open_coverage
from src.ec_benchmark_report import summarize
from src.ec_handoff import prepare_archive
from src.ec_reference import ECReference
from src.ec_specificity import file_digest
from src.use_plmsearch_ec import DEFAULT_REFERENCE


def check_files(root, hashes):
    for key, expected in hashes.items():
        if file_digest(root / key) != expected:
            raise ValueError(f"Changed benchmark input: {key}")


def worklists(root, pilot):
    outputs = root / "outputs"
    index = outputs / "v2-start-20261214/index-pin.json"
    sources = json.loads(index.read_text())["models"]
    manifest = json.loads((pilot / "pilot_report.json").read_text())
    intake = json.loads((pilot / "intake.json").read_text())
    check_files(pilot, {"intake.json": manifest["intake_sha256"]})
    check_files(outputs, {"v2-start-20261214/index-pin.json": intake["index_sha256"],
                          "ezspecificity-pilot100-20261216/100例.csv": intake["case_sha256"]})
    if (len(sources) != 18 or manifest["recalculated"] != 71
            or {v["name"] for v in intake["archives"].values()} != manifest["outputs"].keys()):
        raise ValueError("Unexpected archive or pilot cohort")
    runs = []
    for tag, entry in sources.items():
        model = Path(entry["file"])
        work = root / "working" / model.parent.name
        check_files(work, {model.name: entry["sha256"]})
        if tag in intake["archives"]:
            check_files(work, intake["archives"][tag]["sha256"])
            check_files(pilot / work.name, manifest["outputs"][work.name]["sha256"])
            runs.extend((f"pilot/{mode}", pilot / work.name) for mode in ("all", "exclude"))
    return runs + [("archives", root / "working" / Path(r["file"]).parent.name) for r in sources.values()]


def reference_coverage(root, db):
    """Compare label space separately from search hits. Never use old IDs to select proteins."""
    ref = root / DEFAULT_REFERENCE
    catalogue = json.loads((ref / "catalogue.json").read_text())
    check_files(ref, catalogue["files"])
    baseline = "rhea/rhea2uniprot_sprot.tsv"
    # Verified against the union of the six archived PLMSearch shard headers.
    digest = "b5e3927284ae0f6fed10a68c7709d75f8445043bf12d0dfa11cc2b71739c78ef"
    check_files(root, {baseline: digest})
    with (root / baseline).open(encoding="utf-8") as fh:
        legacy = {row["ID"] for row in csv.DictReader(fh, delimiter="\t")}
    proteins = Counter()
    ecs, prior = set(), set()
    with (ref / "protein_ec.tsv").open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            proteins[row["accession"]] += 1
            ecs.add(row["ec"])
            if row["accession"] in legacy:
                prior.add(row["ec"])
    actual = dict(ecs=len(ecs), labelled=len(proteins), pairs=sum(proteins.values()),
                  multi_ec=sum(n > 1 for n in proteins.values()))
    if not actual.items() <= catalogue["counts"].items():
        raise ValueError("EC reference table is incomplete")
    normalized = {normalize_ec(db, ec) for ec in ecs} - {None}
    previous = {normalize_ec(db, ec) for ec in prior} - {None}
    current = {r[0] for r in db.execute("SELECT DISTINCT ec FROM ec_specific")}
    return dict(complete_ec=len(ecs), normalized=len(normalized), agd=len(current),
                counts=catalogue["counts"], legacy_accessions=len(legacy), legacy_sha256=digest,
                shared_accessions=len(legacy & proteins.keys()), legacy_projected_ec=len(previous),
                gained_ec=sorted(normalized - previous), gained_with_agd=sorted((normalized - previous) & current),
                shared=len(normalized & current), absent_from_agd=sorted(normalized - current),
                absent_from_reference=sorted(current - normalized))


def validate(root, pilot, index, output):
    if os.path.lexists(output):
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    runs = worklists(root, pilot)
    ref = ECReference(root / DEFAULT_REFERENCE)
    expected = file_digest(index)
    with open_coverage(index) as db, TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "validation"
        coverage = reference_coverage(root, db)
        if coverage["counts"] != ref.manifest["counts"]:
            raise ValueError("Reference catalogue differs from the verified search release")
        for cohort, work in runs:
            result = prepare_archive(work, db, ref, stage / cohort / work.name, index_sha256=expected,
                                     resource_root=root, exclude_self=cohort == "pilot/exclude")
            print(cohort, work.name, result["mapped_gene_ec"], result["gene_reactions"], flush=True)
        data = summarize(root, pilot, stage, db, reference_label="完整 Swiss-Prot EC 参考库")
        if (data["reference_sha256"] != ref.manifest["reference_sha256"]
                or data["index_sha256"] != expected or file_digest(index) != expected
                or data["archives"]["targets"] != 98351 or data["pilot"]["cases"] != 100):
            raise ValueError("Validation resources or cohort changed")
        worklists(root, pilot)
        (stage / "reference_coverage.json").write_text(json.dumps(coverage, indent=2) + "\n")
        with (stage / "报告.md").open("a", encoding="utf-8") as fh:
            fh.write(
                "\n## 参考库本身的覆盖\n\n"
                f"用当前 Swiss-Prot 标签回查旧库的 {coverage['legacy_accessions']:,} 个编号，"
                f"其中 {coverage['shared_accessions']:,} 个有完整 EC，共 {coverage['legacy_projected_ec']:,} 个规范 EC。"
                f"新库共 {coverage['normalized']:,} 个规范 EC，新增 {len(coverage['gained_ec']):,} 个，"
                f"其中 {len(coverage['gained_with_agd']):,} 个能在 AGD 检索到具体式。"
                f"全库覆盖 AGD 的 {coverage['shared']:,}/{coverage['agd']:,} 个规范 EC"
                f"（{coverage['shared']/coverage['agd']:.2%}）。"
                "这里统计可检索的参考标签，不代表任一蛋白命中。详见 [差异清单](reference_coverage.json)。\n"
            )
        stage.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("resource-root", "pilot", "index", "output-dir"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    validate(args.resource_root.resolve(), args.pilot.resolve(), args.index.resolve(), args.output_dir)


if __name__ == "__main__":
    main()
