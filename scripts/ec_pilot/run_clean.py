"""Run the upstream CLEAN inference using the archived target embeddings in the isolated job."""
import json
import os
from pathlib import Path
import subprocess
import sys

root = Path(sys.argv[1]).resolve()
out = Path(sys.argv[2]).resolve()
app = root / "tools/CLEAN/app"
stage = out / "_tools/clean"
os.chdir(stage)
if not Path("esm").is_symlink():
    Path("esm").symlink_to(app / "esm")
if json.loads((out / "intake.json").read_text())["reextract_clean_ids"]:
    subprocess.run([sys.executable, "-B", str(Path(__file__).resolve().parents[2] / "src/use_clean.py"), "esm-extraction",
                    "data/inputs/long.fasta"], check=True)
sys.path.insert(0, str(app / "src"))
from CLEAN import utils
from CLEAN.infer import infer_maxsep


def verify_embeddings(name):
    import torch
    for row in Path("data", name + ".fasta").read_text().splitlines():
        if row.startswith(">"):
            tensor = utils.load_esm(row[1:])
            if tensor.shape != (1,1280) or not torch.isfinite(tensor).all():
                raise ValueError("Missing or corrupt CLEAN input")


utils.retrive_esm1b_embedding = verify_embeddings
utils.prepare_infer_fasta("inputs/missing")
infer_maxsep("split100","inputs/missing",report_metrics=False,pretrained=True,
             gmm="./data/pretrained/gmm_ensumble.pkl")
