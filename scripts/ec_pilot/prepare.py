"""Extract frozen pilot inputs into a fresh sibling folder, retaining archive checksums."""
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import pickle
import sys
from Bio import SeqIO
import pandas as pd
import torch


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def dump(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")


def run(root, out):
    pin = root / "outputs/v2-start-20261214/index-pin.json"
    cases = root / "outputs/ezspecificity-pilot100-20261216/100例.csv"
    groups = defaultdict(dict)
    with cases.open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            groups[row["归档"]][row["蛋白编号"]] = row["案例"]
    models = json.loads(pin.read_text())["models"]
    out.mkdir(parents=True, exist_ok=True)
    job = out / "_tools"
    job.mkdir()
    clean = job / "clean/data"
    (clean / "esm_data").mkdir(parents=True)
    (clean / "inputs").mkdir()
    (clean.parent / "results/inputs").mkdir(parents=True)
    for item in ("pretrained", "split100.csv"):
        (clean / item).symlink_to(root / "tools/CLEAN/app/data" / item)
    more, long = {}, []
    snapshot = {"case_sha256": sha(cases), "index_sha256": sha(pin), "archives": {}}
    for tag, group in groups.items():
        work = root / "working" / Path(models[tag]["file"]).parent.name
        name = work.name
        archive = out / name
        archive.mkdir()
        fasta = work / f"{name}.fasta"
        seqs = {s.id.split("|")[1]:s for s in SeqIO.parse(fasta, "fasta")}
        left_file = work / f"{name}_homoleft.fasta"
        left = {s.id.split("|")[1] for s in SeqIO.parse(left_file, "fasta")}
        matrix = work / f"matrix_homolog{name}.xlsx"
        if left != seqs.keys() - set(pd.read_excel(matrix, dtype=str, keep_default_na=False).iloc[:, 2]):
            raise ValueError(f"Worklist mismatch: {tag}")
        stored = work / f"{name}_embedding.pkl"
        manifest = stored.with_suffix(".manifest.json")
        desc = json.loads(manifest.read_text())
        if (desc["status"] != "completed" or desc["embedding_sha256"] != sha(stored)
                or desc["inputs"]["fasta_sha256"] != sha(fasta)
                or desc["inputs"]["model"]["identifier"] != "esm1b_t33_650M_UR50S"
                or desc["inputs"]["model"]["checkpoint_sha256"] != "0569754efaff7dcb7e068c27367bc73f10afb4b450ea30aac30d9bc60783a8b1"
                or desc["inputs"]["recipe"]["version"] != "esm1b_legacy_mean_layer33_v1"):
            raise ValueError(f"Unverified vector cache: {tag}")
        with stored.open("rb") as f:
            vec = pickle.load(f)
        if len(vec) != len(seqs):
            raise ValueError("Vector count mismatch")
        keep = [seqs[g] for g in group]
        chosen = {s.id:vec[s.id].detach().cpu().clone() for s in keep}
        if any(t.shape != (1280,) or not torch.isfinite(t).all() for t in chosen.values()):
            raise ValueError("Invalid ESM1b vector")
        del vec
        saved = archive / fasta.name
        SeqIO.write(keep, saved, "fasta")
        SeqIO.write(keep, archive / left_file.name, "fasta")
        with (archive / stored.name).open("xb") as f:
            pickle.dump(chosen, f, protocol=pickle.HIGHEST_PROTOCOL)
        subset = {**desc, "sequence_count":len(chosen), "embedding_sha256":sha(archive / stored.name),
                  "inputs":{**desc["inputs"],"fasta_sha256":sha(saved)}, "fasta_path":str(saved),
                  "parent_manifest_sha256":sha(manifest)}
        dump(archive / manifest.name, subset)
        for gene in group.keys() - left:
            seq = seqs[gene]
            if seq.id in more:
                raise ValueError("Repeated pilot identifier")
            more[seq.id] = seq
            if len(seq.seq) > 1022:
                long.append(seq)
            else:
                torch.save(chosen[seq.id], clean / "esm_data" / f"{seq.id}.pt")
        raw_egg = work / f"test{name}.emapper.annotations"
        egg = {}
        with raw_egg.open() as source:
            for line in source:
                if line.startswith("#query"):
                    cols = line.rstrip().split("\t")
                if not line.strip() or line.startswith("#"):
                    continue
                row = dict(zip(cols, line.rstrip("\n").split("\t")))
                g = row["#query"].split("|")[1]
                if g not in group:
                    continue
                if g in egg:
                    raise ValueError("Duplicate raw eggNOG annotation")
                egg[g] = (g, row["EC"], row["KEGG_Reaction"])
        pd.DataFrame(egg.values(), columns=["gene", "EC", "Rec"]).to_excel(archive / f"eggec2{name}.xlsx")
        files = [matrix, fasta, left_file, manifest, stored, raw_egg, work / f"{name}_homoleft_maxsep.csv",
                 work / f"{name}_deepec_result/DeepECv2_result.txt"]
        snapshot["archives"][tag] = dict(
            name=name, original=str(work), cases=group, reused=sorted(group.keys() & left),
            recalculated=sorted(group.keys() - left), no_eggnog_hit=sorted(group.keys() - egg.keys()),
            sha256={str(p.relative_to(work)): sha(p) for p in files})
    if sum(map(len,groups.values()))!=100 or len(more)!=71:
        raise ValueError("Prior benchmark cohort changed")
    SeqIO.write([more[k] for k in sorted(more)], clean / "inputs/missing.fasta", "fasta")
    SeqIO.write(long, clean / "inputs/long.fasta", "fasta")
    snapshot["reextract_clean_ids"]=[s.id for s in long]
    dump(out / "intake.json", snapshot)
    print("Extracted pilot", len(groups), "archives", len(more), "missing", len(long), "long")


if __name__ == "__main__":
    run(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
