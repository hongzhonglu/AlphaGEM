"""Verify structures and route classes of frozen, signed source equations."""
from collections import Counter
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_formula_trace import _check
from .agd_formula_verify import _graph
from .agd_union_route import route
from .plmsearch_pipeline import file_sha256


PACKS = ("mnx", "models", "external", "projection")


def lines(path):
    with path.open(encoding="utf-8") as f:
        for line in f:
            yield json.loads(line)


def dump(data):
    return json.dumps(data, sort_keys=True, ensure_ascii=False, separators=(",", ":"))


def digest(data):
    return sha256(dump(data).encode()).hexdigest()


def _molecule(record):
    mid, source = record["id"], record["source"]
    g, z, f = record["smiles"], record["charge"], record["formula"]
    keys = record.get("inchikey") or record.get("graph_inchikey") or []
    keys = [keys] if isinstance(keys, str) else keys
    keys = {v.removeprefix("InChIKey=") for v in keys}
    result = ""
    with rdBase.BlockLogs():
        if not f or z is None or z == 10000000:
            issue = "missing_composition"
        elif not g or "*" in g or "." in g:
            issue = "missing_or_generic_structure"
        else:
            raw = dump({"representative_legacy_id": "item",
                        "source_members": {"item": {"cross_references": {"smiles": g}}}})
            checked = _graph(f, z, raw)
            if not checked:
                issue = "graph_formula_charge_or_stereo"
            elif keys and {Chem.MolToInchiKey(Chem.MolFromSmiles(checked[0]))} != keys:
                issue = "source_key_disagreement"
            else:
                issue, result = "", checked[0]
    return [source, mid, result, issue]


def profile(record, flags):
    terms = record["terms"]
    source = record["source"]
    reasons = {flags[source, m] for m, k, q in terms} - {""}
    original = record["issue"] or "typed"
    site = "multi" if len({k for m, k, q in terms}) > 1 else "single"
    if not terms:
        site = "no_terms"
    status = " and ".join(sorted(reasons)) or ("concrete" if terms else "no_structure")
    return f"{source}, {original}, {status}, {site}"


def prepare(root, inputs, cache, module):
    path = inputs / module
    fingerprint = {p: file_sha256(path / p) for p in ("compounds.jsonl", "sources.jsonl")}
    scope = dict(inputs=fingerprint, code=file_sha256(Path(__file__)),
                 verifier=file_sha256(Path(__file__).with_name("agd_formula_verify.py")), rdkit=rdBase.rdkitVersion)
    folder = cache / module / digest(scope)
    folder.mkdir(exist_ok=True, parents=True)
    graphs = folder / "checked.jsonl"
    meta = folder / "checks.json"
    if not meta.exists():
        with Pool(8) as pool, graphs.open("w") as out:
            for row in pool.imap(_molecule, lines(path / "compounds.jsonl"), chunksize=128):
                out.write(dump(row) + "\n")
        meta.write_text(dump(dict(scope=scope, checksum=file_sha256(graphs))))
    verified = json.loads(meta.read_bytes())
    if verified["scope"] != scope:
        raise ValueError("Stale molecule proof")
    _check(graphs, verified["checksum"])
    flags = {}
    for source, mid, g, issue in lines(graphs):
        if (source, mid) in flags or bool(g) == bool(issue):
            raise ValueError("Invalid molecule ledger")
        flags[source, mid] = issue
    counts = Counter()
    for row in lines(path / "sources.jsonl"):
        counts[profile(row, flags)] += 1
    receipts, routes, stats = route(root, cache / "qwen", scope, counts)
    print(module, len(flags), stats, flush=True)
    return graphs, receipts, routes, dict(proofs=verified, routing=stats)
