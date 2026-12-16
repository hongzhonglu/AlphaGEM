"""Reproduce: conda run -n AlphaGEM python -B replay.py RESOURCE_ROOT NEW_OUTPUT"""
import os
import shutil
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from src.ec_fasta import _deepec

root, out = (Path(p).resolve() for p in sys.argv[1:])
if out.exists():
    raise FileExistsError("A fresh output path is required")
scripts = Path(__file__).resolve().parent
env = dict(os.environ, CUDA_VISIBLE_DEVICES="", ALPHAGEM_CLEAN_STREAM_GPU="0", OMP_NUM_THREADS="4",
           MKL_NUM_THREADS="4", OPENBLAS_NUM_THREADS="2", PYTHONDONTWRITEBYTECODE="1")


def run(name):
    subprocess.run([sys.executable, "-B", str(scripts / name), str(root), str(out)],
                   env=env, check=True)


run("prepare.py")
with TemporaryDirectory(dir=out) as tmp:
    work = Path(tmp) / "missing"
    work.mkdir()
    shutil.copyfile(out / "_tools/clean/data/inputs/missing.fasta", work / "missing.fasta")
    _deepec(work, Path(tmp) / "sandbox", root)
    (work / "missing_deepec_result").rename(out / "_tools/deepec")
run("run_clean.py")
run("merge.py")
