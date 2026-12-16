"""Replay the 18 archived worklists and separate frozen pilot, without changing models."""

import argparse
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


def reference_coverage(ref, db):
    with (ref.root / "protein_ec.tsv").open(encoding="utf-8") as fh:
        ecs = {row["ec"] for row in csv.DictReader(fh, delimiter="\t")}
    if len(ecs) != ref.manifest["counts"]["ecs"]:
        raise ValueError("EC reference table is incomplete")
    normalized = {normalize_ec(db, ec) for ec in ecs} - {None}
    current = {r[0] for r in db.execute("SELECT DISTINCT ec FROM ec_specific")}
    return dict(complete_ec=len(ecs), normalized=len(normalized), agd=len(current),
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
        coverage = reference_coverage(ref, db)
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
        stage.rename(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("resource-root", "pilot", "index", "output-dir"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    validate(args.resource_root.resolve(), args.pilot.resolve(), args.index.resolve(), args.output_dir)


if __name__ == "__main__":
    main()
