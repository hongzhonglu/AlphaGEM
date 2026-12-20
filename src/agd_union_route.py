"""Batch local Qwen metadata routing, independent of the chemical admission gate."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import socket
import subprocess
import time

import requests

from .agd_formula_trace import _check
from .plmsearch_pipeline import file_sha256


_MODEL = "a3de86cd1c132c822487ededd47a324c50491393e6565cd14bafa40d0b8e686f"
_LANES = ("publisher", "structure", "stereo", "stoichiometry", "compartment", "equivalence")
_INSTRUCTION = (
    "Prioritize one evidence check for each numbered class of archived biochemical records. "
    "The fields give the database, original status, structural evidence and site count class. "
    "0 source document/scope; 1 identity or generic structure; 2 stereochemistry; "
    "3 signed formula/charge arithmetic; 4 compartment topology; 5 whole equation equivalence. "
    "Return one digit per class joined without spaces. Do not assign enzyme activity.\n"
)


def _digest(data):
    return sha256(json.dumps(data, ensure_ascii=False, sort_keys=True).encode()).hexdigest()


def _request(batch):
    lines = "\n".join(f"{i}. {profile}" for i, profile in enumerate(batch, 1))
    prompt = ("<|im_start|>system\nReview evidence only.<|im_end|>\n<|im_start|>user\n" +
              _INSTRUCTION + lines + "\n/no_think<|im_end|>\n<|im_start|>assistant\n<think>\n\n</think>\n\n")
    return dict(prompt=prompt, temperature=0., cache_prompt=True, n_predict=len(batch) + 5,
                seed=1337, stream=False, grammar="root ::= " + " ".join(["label"] * len(batch)) +
                "\nlabel ::= [0-5]")


def route(root, work, scope, profiles):
    """The classifier sees only shared evidence flags, not structures or source identities."""
    model_dir = root / "var/reaction-integration/local-models/qwen3-8b"
    server = model_dir / "llama-b12913/llama-server"
    model = _check(model_dir / "Qwen3-8B.Q4_K_M.gguf", _MODEL)
    keys = sorted(profiles)
    run = _digest([scope, _MODEL, file_sha256(server), file_sha256(Path(__file__)), keys])
    output = work / run
    output.mkdir(exist_ok=True, parents=True)
    process = None
    routes = {}
    with (output / "server.log").open("a") as log, requests.Session() as client:
        client.trust_env = False
        try:
            for i in range(0, len(keys), 24):
                batch = keys[i:i+24]
                payload = _request(batch)
                path = output / f"{i:05}.json"
                if not path.exists():
                    if process is None:
                        with socket.socket() as sock:
                            sock.bind(("127.0.0.1", 0))
                            port = sock.getsockname()[1]
                        url = f"http://127.0.0.1:{port}"
                        process = subprocess.Popen([
                            str(server), "-m", str(model), "--host", "127.0.0.1", "--port", str(port),
                            "-ngl", "0", "-t", "12", "-tb", "18", "-np", "1", "-c", "4096",
                            "--reasoning", "off"], stdout=log, stderr=subprocess.STDOUT)
                        for _ in range(90):
                            if process.poll() is not None:
                                raise RuntimeError("Local Qwen exited before readiness")
                            try:
                                if client.get(url + "/health", timeout=2).ok:
                                    break
                            except requests.ConnectionError:
                                pass
                            time.sleep(1)
                        else:
                            raise RuntimeError("Local Qwen not ready")
                    answer = client.post(url + "/completion", json=payload, timeout=180)
                    answer.raise_for_status()
                    data = answer.json()
                    text = data["content"].strip()
                    if data.get("truncated") or not re.fullmatch("[0-5]{%d}" % len(batch), text):
                        raise ValueError("Incomplete model response")
                    receipt = dict(run=run, model=_MODEL, prompt_sha256=_digest(payload), request=payload,
                                   answer=text, timings=data["timings"])
                    tmp = path.with_suffix(".part")
                    tmp.write_text(json.dumps(receipt, ensure_ascii=False, indent=2))
                    tmp.replace(path)
                r = json.loads(path.read_bytes())
                if (r["run"] != run or r["model"] != _MODEL or r["prompt_sha256"] != _digest(payload)
                        or r["request"] != payload or not re.fullmatch("[0-5]{%d}" % len(batch), r["answer"])):
                    raise ValueError("Changed route receipt")
                for key, digit in zip(batch, r["answer"], strict=True):
                    routes[key] = (_LANES[int(digit)], r["prompt_sha256"], digit)
        finally:
            if process and process.poll() is None:
                process.terminate()
                process.wait(timeout=30)
    if len(routes) != len(keys) or not routes:
        raise ValueError("Missing evidence profiles")
    return output, routes, dict(model=_MODEL, run=run, profiles=len(keys), records=sum(profiles.values()),
                                lanes=dict(Counter(r[0] for r in routes.values())))
