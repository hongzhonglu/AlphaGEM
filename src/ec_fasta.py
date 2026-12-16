"""Prepare an isolated, full-proteome EC work directory without rebuilding a model."""

import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


def _normalize(fasta, normalized):
    from Bio import SeqIO
    from Bio.Seq import Seq

    targets = set()
    with normalized.open("x") as out:
        for record in SeqIO.parse(fasta, "fasta"):
            label = record.id.split("SerialNumber")[-1]
            gene = label.split("|")[1] if "|" in label else label
            sequence = str(record.seq).upper().rstrip("*")
            if (not gene or gene in targets or any(c in gene for c in "/\\")
                    or not re.fullmatch("[A-Z]+", sequence)):
                raise ValueError(f"Invalid sequence or non-unique normalized FASTA ID: {record.id}")
            targets.add(gene)
            record.id = f"sp|{gene}|{gene}"
            record.name = record.description = ""
            record.seq = Seq(sequence)
            SeqIO.write(record, out, "fasta")
    if not targets:
        raise ValueError("Empty protein FASTA")
    return targets


def _call(cmd, cwd, log):
    with log.open("x") as handle:
        proc = subprocess.run(cmd, cwd=cwd, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
                              stdout=handle, stderr=subprocess.STDOUT)
    if proc.returncode:
        tail = log.read_text(errors="replace")[-1200:]
        raise RuntimeError(f"{log.stem} failed with exit {proc.returncode}: {tail}")


def _egg_table(source, dest, targets):
    import pandas as pd
    from .ec_specificity import gene_id

    genes = {}
    header = None
    with source.open() as handle:
        for line in handle:
            if line.startswith("#query\t"):
                header = line.rstrip("\r\n").split("\t")
                if not {"EC", "KEGG_Reaction"} <= set(header):
                    raise ValueError("Missing eggNOG EC and KEGG columns")
            if line.startswith("#") or not line.strip():
                continue
            if not header:
                raise ValueError("Missing eggNOG annotation header")
            row = dict(zip(header, line.rstrip("\r\n").split("\t"), strict=True))
            gene = gene_id(row["#query"])
            if gene not in targets or gene in genes:
                raise ValueError(f"Unexpected or duplicate eggNOG target: {gene}")
            genes[gene] = (gene, row["EC"], row["KEGG_Reaction"])
    if not header:
        raise ValueError("Missing eggNOG annotation header")
    pd.DataFrame(genes.values(), columns=["gene", "EC", "Rec"]).to_excel(dest, index=False)
    return len(genes)


def _eggnog(stage, sandbox, root, targets):
    name = stage.name
    tools = root / "tools/eggnog_mapper"
    sandbox.mkdir()
    (sandbox / "input.fasta").symlink_to(stage / f"{name}.fasta")
    # Some distributions flatten the shipped auto -> all symlink into the
    # literal text "all". emapper resolves files in cwd before its package.
    scopes = tools / "eggnogmapper/annotation/tax_scopes"
    if (scopes / "auto").is_file() and (scopes / "auto").read_text().strip() == "all":
        (sandbox / "auto").symlink_to(scopes / "all")
    threads = os.environ.get("ALPHAGEM_EGGNOG_THREADS", "2")
    _call([sys.executable, str(tools / "emapper.py"), "-m", "diamond", "-i", "input.fasta",
           "-o", "results", "--tax_scope", "auto", "--cpu", threads, "--data_dir", str(tools / "data"),
           "--dmnd_db", str(tools / "data/eggnog_proteins.dmnd"), "--temp_dir", "."],
          sandbox, stage / "eggnog.log")
    raw = stage / f"test{name}.emapper.annotations"
    (sandbox / "results.emapper.annotations").rename(raw)
    return _egg_table(raw, stage / f"eggec2{name}.xlsx", targets)


def _deepec(stage, sandbox, root):
    tools = root / "tools/DeepProZyme"
    sandbox.mkdir()
    for asset in ("model", "Rostlab"):
        (sandbox / asset).symlink_to(tools / asset)
    (sandbox / "input.fasta").symlink_to(stage / f"{stage.name}.fasta")
    conda = os.getenv("CONDA_EXE") or "conda"
    _call([conda, "run", "--no-capture-output", "-n", "deepectransformer", "python", "-B",
           str(Path(__file__).resolve()), "deepec", str(tools)], sandbox, stage / "deepec.log")
    # DeepProZyme internally uses subprocess.call for its optional fallback.
    # A failed search must not be silently counted as a negative prediction.
    tmp = sandbox / "results/tmp"
    if (tmp / "temp_seq.fa").exists() and not (tmp / "blast_tmp_result.txt").is_file():
        raise RuntimeError("DeepEC fallback search did not complete")
    (sandbox / "results").rename(stage / f"{stage.name}_deepec_result")


def _deep_worker(tools):
    """Only the bundled fallback's subprocess.call may ignore a nonzero DIAMOND exit."""
    import runpy
    from types import SimpleNamespace

    sys.path.insert(0, str(tools))
    from deepec import homology

    # Isolate the compatibility shim in this child; retain the tool's own CLI,
    # DIAMOND arguments and merge logic. Do not patch global subprocess.call.
    homology.subprocess = SimpleNamespace(call=subprocess.check_call, STDOUT=subprocess.STDOUT)
    sys.argv = [str(tools / "run_deepectransformer.py"), "-i", "input.fasta", "-o", "results",
                "-g", "cpu", "-b", "4", "-cpu", "2"]
    runpy.run_path(sys.argv[0], run_name="__main__")


def _clean_worker(app, stage):
    """Child-only entry point: CLEAN expects relative paths and imports from its app."""
    import pickle
    import torch
    from Bio import SeqIO

    sys.path.insert(0, str(app / "src"))
    from CLEAN.infer import infer_maxsep

    for resource in ("pretrained", "split100.csv"):
        (Path("data") / resource).symlink_to(app / "data" / resource)
    Path("esm").symlink_to(app / "esm")
    vectors = stage / f"{stage.name}_embedding.pkl"
    with vectors.open("rb") as handle:
        embeddings = pickle.load(handle)
    long_sequences = []
    with Path("data/inputs/query.csv").open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Entry", "EC number", "Sequence"])
        for record in SeqIO.parse(stage / f"{stage.name}.fasta", "fasta"):
            writer.writerow([record.id, " ", " "])
            # Beyond the ESM limit legacy PLM pooling may include the end token;
            # CLEAN pools only the first 1022 residues. Use its own extractor there.
            if len(record.seq) > 1022:
                long_sequences.append(record)
            else:
                torch.save(embeddings[record.id], Path("data/esm_data") / f"{record.id}.pt")
    if long_sequences:
        SeqIO.write(long_sequences, "data/inputs/long.fasta", "fasta")
        subprocess.run([sys.executable, "-B", str(Path(__file__).with_name("use_clean.py")),
                        "esm-extraction", "data/inputs/long.fasta"], check=True)
    infer_maxsep("split100", "inputs/query", report_metrics=False, pretrained=True,
                 gmm="./data/pretrained/gmm_ensumble.pkl")


def _clean(stage, sandbox, root):
    for subdir in ("data/inputs", "data/esm_data", "results/inputs"):
        (sandbox / subdir).mkdir(parents=True)
    _call([sys.executable, "-B", str(Path(__file__).resolve()), "clean", str(root / "tools/CLEAN/app"), str(stage)],
          sandbox, stage / "clean.log")
    (sandbox / "results/inputs/query_maxsep.csv").rename(stage / f"{stage.name}_homoleft_maxsep.csv")


def prepare_fasta(fasta: Path, work: Path, root: Path):
    """Run the three non-PLM sources on all genes and prepare the shared PLM cache."""
    from .ec_specificity import file_digest, gene_id
    from .function_prescore import _clean as clean_rows, _deep as deep_rows
    from .plmsearch_embedding import _generate_cached_embeddings

    work = Path(work).absolute()
    fasta, root = Path(fasta).resolve(strict=True), Path(root).resolve(strict=True)
    if os.path.lexists(work):
        raise FileExistsError(work)
    digest = file_digest(fasta)
    work.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=work.parent) as temp:
        sandbox = Path(temp)
        stage = sandbox / "archive" / work.name
        stage.mkdir(parents=True)
        target = stage / f"{work.name}.fasta"
        ids = _normalize(fasta, target)
        shutil.copyfile(target, stage / f"{work.name}_homoleft.fasta")
        cache = stage / f"{work.name}_embedding.pkl"
        _generate_cached_embeddings(target, cache, "esm1b_t33_650M_UR50S", False)
        manifest = cache.with_suffix(".manifest.json")
        info = json.loads(manifest.read_text())
        info["fasta_path"] = target.name
        manifest.write_text(json.dumps(info, indent=2) + "\n")
        _clean(stage, sandbox / "clean", root)
        _deepec(stage, sandbox / "deepec", root)
        n_egg = _eggnog(stage, sandbox / "eggnog", root, ids)
        for reader, source in [(clean_rows, stage / f"{work.name}_homoleft_maxsep.csv"),
                               (deep_rows, stage / f"{work.name}_deepec_result/DeepECv2_result.txt")]:
            if {gene_id(row[0]) for row in reader(source)} != ids:
                raise ValueError(f"Incomplete target coverage: {source.name}")
        if digest != file_digest(fasta):
            raise RuntimeError("Input FASTA changed during annotation")
        files = {str(p.relative_to(stage)): file_digest(p) for p in stage.rglob("*") if p.is_file()}
        summary = dict(schema="ec-fasta-v1", status="completed", fasta_sha256=digest,
                       targets=len(ids), eggnog_rows=n_egg, tax_scope="auto", files=files)
        (stage / "ec_fasta_manifest.json").write_text(json.dumps(summary, indent=2) + "\n")
        stage.rename(work)
    return summary


if __name__ == "__main__":
    if sys.argv[1:2] == ["deepec"]:
        _deep_worker(Path(sys.argv[2]))
    elif sys.argv[1:2] == ["clean"]:
        _clean_worker(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raise SystemExit("Use prepare_fasta() to prepare the EC work directory")
