"""Legacy non-homolog worklist adapter for the shared AlphaGEM DeepEC runtime."""

from pathlib import Path

if __package__:
    from .deepec_runtime import run_deepec
else:  # AlphaGEM.py imports legacy modules directly from src/.
    from deepec_runtime import run_deepec


def use_deepectransformer(name):
    root = Path.cwd()
    work = root / "working" / name
    run_deepec(work / f"{name}_homoleft.fasta", work / f"{name}_deepec_result",
               root / "tools/DeepProZyme", log=work / "deepec.log")
