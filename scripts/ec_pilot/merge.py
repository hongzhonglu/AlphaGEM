"""Merge only the 71 missing predictions with the frozen 29 inside the pilot."""
import csv
import json
import sys
from pathlib import Path
from prepare import sha, dump


def extract(path, deep=False):
    with path.open(newline="") as f:
        rows = csv.reader(f, delimiter="\t" if deep else ",")
        if deep and next(rows)[:2] != ["sequence_ID","prediction"]:
            raise ValueError(f"Unexpected DeepEC header: {path}")
        result = {}
        for row in rows:
            gene = row[0].split("|")[1]
            if gene in result:
                raise ValueError(f"Duplicate output gene: {gene}")
            result[gene] = row[:2] if deep else row
        return result


def merge(root, out):
    intake = json.loads((out / "intake.json").read_text())
    rerun = {g for info in intake["archives"].values() for g in info["recalculated"]}
    clean = out / "_tools/clean/results/inputs/missing_maxsep.csv"
    deep = out / "_tools/deepec/DeepECv2_result.txt"
    new_clean, new_deep = extract(clean), extract(deep, True)
    if set(new_clean) != rerun or set(new_deep) != rerun:
        raise ValueError("Missing or unexpected prediction identifiers")
    models = ["tools/DeepProZyme/model/model.pth","tools/DeepProZyme/model/swissprot_enzyme_diamond.dmnd",
              "tools/CLEAN/app/data/pretrained/split100.pth", "tools/CLEAN/app/data/pretrained/100.pt",
              "tools/CLEAN/app/data/pretrained/gmm_ensumble.pkl", "tools/CLEAN/app/data/split100.csv"]
    report = {"intake_sha256":sha(out/"intake.json"),"recalculated":len(rerun),
              "tool_files":{p:sha(root / p) for p in models},
              "new_clean_sha256":sha(clean), "new_deepec_sha256":sha(deep),
              "outputs":{}}
    for info in intake["archives"].values():
        original = Path(info["original"])
        for filename,expected in info["sha256"].items():
            if sha(original / filename) != expected:
                raise ValueError(f"Upstream archive changed: {filename}")
        name = info["name"]
        dest = out / name
        names = [f"{name}_homoleft_maxsep.csv",f"{name}_deepec_result/DeepECv2_result.txt"]
        for i, new in enumerate((new_clean,new_deep)):
            saved = names[i]
            old = extract(original / saved, deep=bool(i))
            path = dest / saved
            path.parent.mkdir(exist_ok=True)
            with path.open("w", newline="") as f:
                writer = csv.writer(f, delimiter="\t" if i else ",", lineterminator="\n")
                if i:
                    writer.writerow(["sequence_ID","prediction"])
                for g in info["cases"]:
                    if (g in old) != (g in info["reused"]):
                        raise ValueError(f"Unexpected archive coverage: {g}")
                    writer.writerow(old[g] if g in old else new[g])
            if set(extract(path, bool(i))) != set(info["cases"]):
                raise ValueError("Incomplete pilot tool result")
        paths = names + [f"eggec2{name}.xlsx", f"{name}.fasta", f"{name}_embedding.pkl", f"{name}_embedding.manifest.json"]
        report["outputs"][name] = {"counts":{"targets":len(info["cases"]),"old":len(info["reused"]),
                                             "new":len(info["recalculated"]),
                                             "egg_missing":len(info["no_eggnog_hit"])},
                                    "sha256":{p:sha(dest/p) for p in paths}}
    dump(out / "pilot_report.json",report)
    print({k:v["counts"] for k,v in report["outputs"].items()})


if __name__ == "__main__":
    merge(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
