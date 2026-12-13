import os
import numpy as np
import pandas as pd
from Bio import SeqIO
import shutil
import subprocess
import sys
import runpy
from contextlib import contextmanager


def activate_clean_env():
    try:
        subprocess.run("source activate clean", shell=True, check=True)
        print("Switched to CLEAN environment.")
    except subprocess.CalledProcessError as e:
        print(f"Error switching to CLEAN environment: {e}")


def activate_alphagem_env():
    try:
        subprocess.run("source activate AlphaGEM", shell=True, check=True)
        print("Switched to AlphaGEM environment.")
    except subprocess.CalledProcessError as e:
        print(f"Error switching to AlphaGEM environment: {e}")
path=os.getcwd()
clean_path=os.getcwd()+'/tools/CLEAN/app'
def get_fasta(name):
    fasta_file=open(f'working/{name}/{name}.fasta')
    fasta=SeqIO.parse(fasta_file,'fasta')
    path = os.getcwd()
    tary = pd.read_excel(f'working/{name}/{name}.xlsx')
    homo = pd.read_excel(f'working/{name}/matrix_homolog{name}.xlsx')
    homo2 = []
    left = []
    records_left=[]
    for i in range(len(homo.index)):
        homo2.append(homo.iat[i, 2])
    for i in range(len(tary.index)):
        if tary.iat[i, 0] not in homo2:
            left.append(tary.iat[i, 0])
    for records in fasta:
        if records.id.split('|')[1] in left:
            records_left.append(records)
    fasta_out=open(f'{clean_path}/data/inputs/{name}_homoleft.fasta','w')
    SeqIO.write(records_left,fasta_out,'fasta')
    fasta_out.close()
    fasta_out = open(f'working/{name}/{name}_homoleft.fasta', 'w')
    SeqIO.write(records_left, fasta_out, 'fasta')
    fasta_out.close()

def clean(name):
    subprocess.run(
        [sys.executable, os.path.abspath(__file__), "clean-inference", f"{name}_homoleft"],
        cwd=clean_path,
        check=True,
    )
    shutil.move(f'{clean_path}/results/inputs/{name}_homoleft_maxsep.csv', f'working/{name}/{name}_homoleft_maxsep.csv')


def _run_clean_inference(fasta_data):
    """Keep CLEAN's ESM child in the same interpreter and propagate failures."""
    sys.path.insert(0, os.path.abspath("src"))
    from CLEAN import utils

    def extract_esm(fasta_name):
        env = os.environ.copy()
        if env.get("ALPHAGEM_CLEAN_STREAM_GPU") == "1":
            visible = env.pop("ALPHAGEM_CLEAN_CUDA_DEVICES", None)
            if visible is not None:
                env["CUDA_VISIBLE_DEVICES"] = visible
        subprocess.run(
            [sys.executable, "-u", os.path.abspath(__file__), "esm-extraction",
             f"data/{fasta_name}.fasta"],
            env=env,
            check=True,
        )

    utils.retrive_esm1b_embedding = extract_esm
    sys.argv = ["CLEAN_infer_fasta.py", "--fasta_data", fasta_data]
    runpy.run_path("CLEAN_infer_fasta.py", run_name="__main__")


@contextmanager
def _optional_clean_stream(torch):
    if os.environ.get("ALPHAGEM_CLEAN_STREAM_GPU") != "1":
        yield None
        return
    project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    if project_root not in sys.path:
        sys.path.insert(0, project_root)
    from esm import ProteinBertModel
    from src.esm_streaming import MIN_FREE_MIB, prepare_streamed_model, streamed_device_lock

    if not torch.cuda.is_available():
        yield False
        return
    wait_seconds = float(os.environ.get("ALPHAGEM_CLEAN_STREAM_WAIT_SECONDS", "1200"))
    if wait_seconds:
        print(f"CLEAN can wait up to {wait_seconds:g} seconds for AlphaGEM's CUDA lock.", flush=True)
    with streamed_device_lock(blocking=False, wait_seconds=wait_seconds) as acquired:
        if acquired and torch.cuda.mem_get_info()[0] >= MIN_FREE_MIB * 1024 ** 2:
            original = ProteinBertModel.cuda
            ProteinBertModel.cuda = prepare_streamed_model
            try:
                yield True
            finally:
                ProteinBertModel.cuda = original
            return
    # A CPU extraction can run for hours and does not need the CUDA lock.
    yield False


def _run_esm_extraction(fasta_file):
    """Allow only the Namespace stored in ESM1b's legacy checkpoint."""
    import argparse
    from contextlib import nullcontext
    import torch

    argv = ["esm/scripts/extract.py", "esm1b_t33_650M_UR50S",
            fasta_file, "data/esm_data", "--include", "mean"]
    # PyTorch >= 2.6 loads weights only by default; older releases lack this API.
    context = (torch.serialization.safe_globals([argparse.Namespace])
               if hasattr(torch.serialization, "safe_globals") else nullcontext())
    streaming = None
    script = argv[0]
    with context:
        try:
            with _optional_clean_stream(torch) as streaming:
                sys.argv = argv.copy()
                if streaming is False:
                    print("CLEAN streamed CUDA unavailable; using original CPU extraction.", flush=True)
                    sys.argv.append("--nogpu")
                elif streaming is True:
                    print("CLEAN ESM1b uses float32 CUDA layer streaming.", flush=True)
                runpy.run_path(script, run_name="__main__")
        except torch.cuda.OutOfMemoryError:
            if streaming is not True:
                raise
        else:
            return
        print("CLEAN streamed CUDA ran out of memory; rerunning the complete input on CPU.", flush=True)
        torch.cuda.empty_cache()
        sys.argv = argv + ["--nogpu"]
        runpy.run_path(script, run_name="__main__")
    

def clean_result(name):
    get_fasta(name)
    clean(name)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Internal CLEAN subprocess launcher")
    parser.add_argument("mode", choices=("clean-inference", "esm-extraction"))
    parser.add_argument("input")
    args = parser.parse_args()
    if args.mode == "clean-inference":
        _run_clean_inference(args.input)
    else:
        _run_esm_extraction(args.input)
