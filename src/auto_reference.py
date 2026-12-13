"""Select a reference from installed PLM bundles without looking up the target name."""
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from src.fasta_handle import proteins

REFERENCE_MODELS = {
    "ecoli": "ecoli-GEM.xml", "yeast": "yeast-GEM.xml", "strco": "Sco-GEM.xml",
    "human": "Human-GEM.xml", "synechocystis": "iSynCJ816.xml",
}


def installed_references(root):
    root = Path(root)
    for ref, filename in REFERENCE_MODELS.items():
        fasta = root / "data_available" / f"{ref}.fasta"
        resources = (fasta, fasta.with_suffix(".xlsx"), root / "models" / filename,
                     root / "working" / f"{ref}_embedding.pkl",
                     *(Path(str(fasta) + "." + ext) for ext in ("phr", "pin", "psq")))
        if all(p.is_file() and p.stat().st_size for p in resources):
            yield ref, fasta


def _proteins(source, dest, prefix):
    count = 0
    for _, seq in proteins(source):
        dest.write(f">{prefix}_{count}\n{seq}\n")
        count += 1
    return count


def _scores(hits, counts, n_target):
    """Greedy one-to-one matches per template, weighted by identity and coverage."""
    candidates = {ref: [] for ref in counts}
    with hits.open() as stream:
        for line in stream:
            q, s, bit, identical, qlen, slen = line.split()
            ref = s.rsplit("_", 1)[0]
            fraction = int(identical) / max(int(qlen), int(slen))
            candidates[ref].append((-float(bit), -fraction, q, s))
    rows = []
    for ref, pairs in candidates.items():
        targets, subjects = set(), set()
        total = 0.0
        for _, negative_weight, q, s in sorted(pairs):
            if q not in targets and s not in subjects:
                targets.add(q)
                subjects.add(s)
                total -= negative_weight
        rows.append({"name": ref, "matches": len(targets), "reference_proteins": counts[ref],
                     "similarity": 2 * total / (n_target + counts[ref])})
    return sorted(rows, key=lambda row: (-row["similarity"], row["name"]))


def rank_references(target, panel):
    panel = dict(panel)
    if not panel:
        raise ValueError("No installed PLM reference bundle with BLAST indices")
    with TemporaryDirectory(prefix="alphagem-reference-") as folder:
        base = Path(folder)
        query, refs, db, hits = [base / f for f in ("q.faa", "refs.faa", "ref.dmnd", "hits.tsv")]
        with query.open("w") as out:
            n_target = _proteins(target, out, "query")
        with refs.open("w") as out:
            counts = {key: _proteins(panel[key], out, key) for key in sorted(panel)}
        subprocess.run(["diamond", "makedb", "--in", refs, "--db", db, "--quiet"], check=True)
        subprocess.run(["diamond", "blastp", "--db", db, "-q", query, "-o", hits,
                        "-p", "4", "-k", "0", "--evalue", "1e-5", "--quiet",
                        "--outfmt", "6", "qseqid", "sseqid", "bitscore", "nident", "qlen", "slen"],
                       check=True)
        rows = _scores(hits, counts, n_target)
    if not rows[0]["matches"]:
        raise ValueError("No sequence evidence for any installed model reference")
    for row in rows:
        row["sha256"] = sha256(Path(panel[row["name"]]).read_bytes()).hexdigest()
    return {"reference": rows[0]["name"], "ranking": rows, "target_proteins": n_target,
            "fasta_sha256": sha256(Path(target).read_bytes()).hexdigest()}
