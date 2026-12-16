"""Build and validate a sequence-keyed, EC-labelled Swiss-Prot PLMSearch reference."""

import argparse
from collections import defaultdict
from contextlib import closing, nullcontext
import csv
import fcntl
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import pickle
import re
import sqlite3
from tempfile import NamedTemporaryFile, TemporaryDirectory
from time import monotonic

import numpy as np

from .plmsearch_pipeline import file_sha256


RELEASE = "2026_04"
SOURCE_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?compressed=true&fields=accession%2Cec%2Csequence"
    "&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28ec%3A%2A%29"
)
# Hash the uncompressed stream so timestamps in the gzip envelope do not matter.
SOURCE_SHA = "964465d80fc33333b8d371cb8fff4418841fe89fc58582c5f263974c53d8a278"
SOURCE_ROWS = 279887
TAXONOMY_URL = SOURCE_URL.replace("ec%2Csequence", "organism_id%2Corganism_name")
TAXONOMY_SHA = "2542bc19ad70376de27b113e9b5654dcb08709008209ff9a3f6315da9e913be8"
MODEL = "esm1b_t33_650M_UR50S"
CHECKPOINT_SHA = "0569754efaff7dcb7e068c27367bc73f10afb4b450ea30aac30d9bc60783a8b1"
SCOPE = {"version": "esm1b_legacy_mean_layer33_v1", "representation_layer": 33,
         "truncation_seq_length": 1022}
SIZE = 1024
WIDTH = 1280
EC = re.compile(r"[1-7]\.\d+\.\d+\.\d+")
SCHEMA = "alphagem-ec-reference-v1"


def _digest(data):
    return sha256(json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def _write(path, save):
    with NamedTemporaryFile(dir=path.parent, prefix=".", delete=False) as fp:
        tmp = Path(fp.name)
        try:
            save(fp)
            fp.flush()
            os.fsync(fp.fileno())
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)


def _json(path, data):
    _write(path, lambda fp: fp.write((json.dumps(data, indent=2, sort_keys=True) + "\n").encode()))


def _taxonomy(path):
    digest = sha256()
    taxonomy = {}
    with gzip.open(path, "rb") as fp:
        header = next(fp, b"")
        if header.rstrip() != b"Entry\tOrganism (ID)\tOrganism":
            raise ValueError("Invalid UniProt taxonomy header")
        digest.update(header)
        for line in fp:
            digest.update(line)
            accession, tax_id, name = line.decode("utf-8").rstrip("\r\n").split("\t")
            if accession in taxonomy or not tax_id.isdigit() or not name.strip():
                raise ValueError(f"Invalid or duplicate taxonomy for {accession}")
            taxonomy[accession] = (tax_id, name)
    if len(taxonomy) != SOURCE_ROWS or digest.hexdigest() != TAXONOMY_SHA:
        raise ValueError("Unexpected or incomplete UniProt taxonomy release")
    return taxonomy


def _download(root):
    from urllib.request import urlopen
    from shutil import copyfileobj

    root.mkdir(parents=True, exist_ok=True)
    for filename, url, digest in [("source.tsv.gz", SOURCE_URL, SOURCE_SHA),
                                  ("taxa.tsv.gz", TAXONOMY_URL, TAXONOMY_SHA)]:
        path = root / filename
        if path.exists():
            continue
        with urlopen(url, timeout=120) as response:
            if response.headers.get("x-uniprot-release") != RELEASE:
                raise ValueError("UniProt release changed; use a verified archived source")

            def save(fp):
                copyfileobj(response, fp)
                fp.flush()
                value = sha256()
                with gzip.open(fp.name, "rb") as stream:
                    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                        value.update(chunk)
                if value.hexdigest() != digest:
                    raise ValueError(f"Invalid or incomplete download: {filename}")

            _write(path, save)


def _identity(manifest):
    return _digest({k: v for k, v in manifest.items() if k not in {"status", "reference_sha256"}})


class ECReference:
    """Verified EC-labelled sequences, addressed by full sequence SHA-256."""

    def __init__(self, root):
        self.root = Path(root)
        data = json.loads((self.root / "manifest.json").read_text())
        if data.get("status") != "completed":
            raise ValueError("Incomplete EC reference; resume the build first")
        if (data.get("schema") != SCHEMA or data.get("release") != RELEASE
                or data.get("source_sha256") != SOURCE_SHA or data.get("taxonomy_sha256") != TAXONOMY_SHA
                or not _compatible(data) or data.get("reference_sha256") != _identity(data)):
            raise ValueError("EC reference release or fingerprint mismatch")
        sequences, self._records, counts = _source(self.root / "source.tsv.gz")
        size = data["shard_size"]
        if type(size) is not int or size < 1 or data["counts"] != counts:
            raise ValueError("Inconsistent EC reference counts")
        self._parts = list(_parts(sequences, size))
        shards = data["shards"]
        if len(shards) != len(self._parts):
            raise ValueError("Incomplete EC shard list")
        for (name, keys), shard in zip(self._parts, shards):
            if (name != shard["id"] or shard["count"] != len(keys)
                    or file_sha256(self.root / (name + ".npz")) != shard["sha256"]):
                raise ValueError(f"Invalid EC reference shard: {name}")
        self.manifest = data

    def records(self, sequence_sha256):
        """Return every accession and all its EC labels, without collapsing conflicts."""
        return tuple(dict(row) for row in self._records[sequence_sha256])

    def iter_shards(self):
        """Load only one verified CPU tensor matrix at a time; no unpickling."""
        import torch
        for (_, keys), shard in zip(self._parts, self.manifest["shards"]):
            values = _read_part(self.root, shard, keys)
            yield shard["id"], dict(zip(keys, torch.from_numpy(values)))


def _source(path):
    taxonomy = _taxonomy(path.with_name("taxa.tsv.gz"))
    digest = sha256()
    seen, codes = set(), set()
    sequences, records = {}, defaultdict(list)
    multiple = labels = excluded = 0
    with gzip.open(path, "rb") as fp:
        header = next(fp, b"")
        if header.rstrip() != b"Entry\tEC number\tSequence":
            raise ValueError("Invalid UniProt TSV header")
        digest.update(header)
        for line in fp:
            digest.update(line)
            acc, raw, seq = line.decode("ascii").rstrip("\r\n").split("\t")
            if acc in seen or not re.fullmatch("[A-Z0-9]{6,10}", acc) or not re.fullmatch("[A-Z]+", seq):
                raise ValueError(f"Invalid or duplicate UniProt entry: {acc}")
            seen.add(acc)
            if acc not in taxonomy:
                raise ValueError(f"Missing taxonomy for {acc}")
            tax_id, organism = taxonomy[acc]
            ecs = tuple(sorted({ec.strip() for ec in raw.split(";") if EC.fullmatch(ec.strip())}))
            if not ecs:
                excluded += 1
                continue
            multiple += len(ecs) > 1
            labels += len(ecs)
            codes.update(ecs)
            key = sha256(seq.encode()).hexdigest()
            sequences[key] = seq
            inp = sha256(seq[:SCOPE["truncation_seq_length"]].encode()).hexdigest()
            records[key].append(dict(accession=acc, ecs=ecs, sequence_sha256=key,
                                     length=len(seq), input_sha256=inp,
                                     organism_id=tax_id, organism_name=organism))
    if len(seen) != SOURCE_ROWS or digest.hexdigest() != SOURCE_SHA:
        raise ValueError("Unexpected or incomplete UniProt release; verify the pinned source")
    counts = dict(entries=len(seen), excluded=excluded, labelled=len(seen)-excluded,
                  multi_ec=multiple, pairs=labels, ecs=len(codes), sequences=len(sequences))
    return sequences, dict(records), counts


def _catalogue(root, sequences, records, counts):
    """Materialize portable exact-sequence, accession and EC lookups before vector generation."""
    marker = root / "catalogue.json"
    files = ("proteins.fasta", "protein_ec.tsv", "ec_reference.sqlite")
    identity = dict(release=RELEASE, source_sha256=SOURCE_SHA,
                    taxonomy_sha256=TAXONOMY_SHA, counts=counts)
    if marker.exists():
        catalog = json.loads(marker.read_text())
        if (any(catalog.get(k) != v for k, v in identity.items()) or
                catalog.get("files") != {name: file_sha256(root / name) for name in files}):
            raise ValueError("EC catalogue changed; use an unused directory")
        return
    with TemporaryDirectory(dir=root) as tmp:
        stage = Path(tmp)
        with (stage / files[0]).open("w", encoding="ascii") as fasta:
            for key, seq in sequences.items():
                fasta.write(f">{key}\n{seq}\n")
        fields = ("accession", "ec", "sequence_sha256", "input_sha256", "length",
                  "organism_id", "organism_name", "release")
        with (stage / files[1]).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            for rows in records.values():
                for row in rows:
                    for ec in row["ecs"]:
                        writer.writerow([row["accession"], ec, *(row[k] for k in fields[2:-1]), RELEASE])
        with closing(sqlite3.connect(stage / files[2])) as db, db:
            db.executescript("""
                PRAGMA foreign_keys=ON;
                CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT NOT NULL) WITHOUT ROWID;
                CREATE TABLE sequence(sequence_sha256 TEXT PRIMARY KEY, input_sha256 TEXT NOT NULL,
                    length INTEGER NOT NULL, sequence TEXT NOT NULL) WITHOUT ROWID;
                CREATE TABLE protein(accession TEXT PRIMARY KEY,
                    sequence_sha256 TEXT NOT NULL REFERENCES sequence, organism_id TEXT NOT NULL,
                    organism_name TEXT NOT NULL) WITHOUT ROWID;
                CREATE TABLE protein_ec(accession TEXT NOT NULL REFERENCES protein, ec TEXT NOT NULL,
                    PRIMARY KEY(accession, ec)) WITHOUT ROWID;
            """)
            db.executemany("INSERT INTO meta VALUES(?, ?)",
                           ((k, v) for k, v in identity.items() if k != "counts"))
            db.executemany("INSERT INTO sequence VALUES(?, ?, ?, ?)",
                           ((k, records[k][0]["input_sha256"], len(s), s) for k, s in sequences.items()))
            db.executemany("INSERT INTO protein VALUES(?, ?, ?, ?)",
                           ((r["accession"], k, r["organism_id"], r["organism_name"])
                            for k, rows in records.items() for r in rows))
            db.executemany("INSERT INTO protein_ec VALUES(?, ?)",
                           ((r["accession"], ec) for rows in records.values() for r in rows for ec in r["ecs"]))
            db.execute("CREATE INDEX ec_lookup ON protein_ec(ec, accession)")
            db.execute("CREATE INDEX sequence_lookup ON protein(sequence_sha256)")
            if db.execute("PRAGMA foreign_key_check").fetchone() or db.execute("PRAGMA integrity_check").fetchone() != ("ok",):
                raise ValueError("EC catalogue failed integrity checks")
        identity["files"] = {name: file_sha256(stage / name) for name in files}
        for name in files:
            dest = root / name
            if dest.exists() and file_sha256(dest) != identity["files"][name]:
                raise FileExistsError(f"Unrelated existing file: {dest}")
        for name in files:
            (stage / name).replace(root / name)
        _json(marker, identity)


def _link_shards(root, shards):
    """Publish the named embeddings directory as a zero-copy view of validated shards."""
    target = root / "embeddings"
    target.mkdir(exist_ok=True)
    for shard in shards:
        name = shard["id"] + ".npz"
        src, dest = root / name, target / name
        if not dest.exists():
            os.link(src, dest)
        elif not dest.samefile(src):
            raise ValueError(f"Unexpected embedding path: {dest}")


def catalogue(root):
    """Publish the sequence catalogue independently of a long-running GPU build."""
    root = Path(root)
    seqs, records, counts = _source(root / "source.tsv.gz")
    _catalogue(root, seqs, records, counts)
    manifest = root / "manifest.json"
    if manifest.exists():
        data = json.loads(manifest.read_text())
        shards = data["shards"]
        parts = list(_parts(seqs, data["shard_size"]))
        if len(shards) > len(parts) or data.get("source_sha256") != SOURCE_SHA:
            raise ValueError("Incompatible shard set")
        for (name, keys), shard in zip(parts, shards):
            if name != shard["id"]:
                raise ValueError("Invalid shard order")
            _read_part(root, shard, keys)
        _link_shards(root, shards)
    print("Verified EC catalogue:", counts)


def _parts(sequences, size):
    # Partition by true length before padding; keys in every shard are reproducible.
    keys = sorted(sequences, key=lambda k: (len(sequences[k]), k))
    for start in range(0, len(keys), size):
        yield f"{start // size:05d}", keys[start:start + size]


def _compatible(inputs):
    return (inputs.get("model", {}).get("checkpoint_sha256") == CHECKPOINT_SHA
            and all(inputs.get("recipe", {}).get(k) == v for k, v in SCOPE.items()))


def _cached(work, needed):
    """Only inspect trusted, local AlphaGEM caches explicitly selected by the operator."""
    if not work or not needed:
        return {}, []
    from esm.data import FastaBatchedDataset
    vectors, sources = {}, []
    for path in sorted(work.glob("*/*_embedding.manifest.json")):
        meta = json.loads(path.read_text())
        if (meta.get("schema_version") != 1 or meta.get("status") != "completed"
                or not _compatible(meta.get("inputs", {}))):
            continue
        src = path.parent / Path(meta["fasta_path"]).name
        cache = path.with_name(path.name.removesuffix(".manifest.json") + ".pkl")
        if not src.is_file() or not cache.is_file() or file_sha256(src) != meta["inputs"]["fasta_sha256"]:
            continue
        dataset = FastaBatchedDataset.from_file(str(src))
        hits = {}
        for label, seq in dataset:
            key = sha256(seq.encode()).hexdigest()
            if key in needed and key not in vectors:
                hits[key] = label
        if not hits or file_sha256(cache) != meta["embedding_sha256"]:
            continue
        with cache.open("rb") as fp:
            values = pickle.load(fp)
        if len(values) != len(dataset) or len(values) != meta["sequence_count"]:
            raise ValueError(f"Invalid embedding cache: {cache}")
        for key, label in hits.items():
            vector = values[label].detach().cpu().numpy()
            if vector.shape != (WIDTH,) or vector.dtype != np.float32 or not np.isfinite(vector).all():
                raise ValueError(f"Invalid cached vector: {label}")
            vectors[key] = vector.copy()
        del values
        sources.append(dict(manifest_sha256=file_sha256(path), count=len(hits)))
    return vectors, sources


class _Model:
    def __init__(self, recipe):
        import torch
        from esm import pretrained
        from .esm_streaming import prepare_streamed_model

        torch.set_num_threads(4)
        torch.set_float32_matmul_precision("highest")
        self.device = "cuda" if torch.cuda.is_available() else "cpu"
        self.budget = recipe["token_budget"]
        self.net, alphabet = pretrained.load_model_and_alphabet(MODEL)
        self.net.eval()
        if recipe["execution"].startswith("cuda-layer-stream"):
            self.net = prepare_streamed_model(self.net)
        else:
            self.net.to(self.device)
        self.convert = alphabet.get_batch_converter(recipe["truncation_seq_length"])

    def embed(self, ids, sequences, vectors):
        import torch

        start = 0
        with torch.inference_mode():
            while start < len(ids):
                stop = start + 1
                while stop < len(ids):
                    width = min(len(sequences[ids[stop]]), SCOPE["truncation_seq_length"]) + 2
                    if width * (stop - start + 1) > self.budget:
                        break
                    stop += 1
                batch = ids[start:stop]
                _, seqs, tokens = self.convert([(key, sequences[key]) for key in batch])
                out = self.net(tokens.to(self.device), repr_layers=[33], return_contacts=False)
                reps = out["representations"][33]
                # Reproduce AlphaGEM's query pooling, including the legacy slice for long proteins.
                means = torch.stack([reps[i, 1:len(seq)+1].mean(0) for i, seq in enumerate(seqs)])
                vectors.update(zip(batch, means.cpu().numpy()))
                del out, reps, means, tokens
                start = stop


def _read_part(root, shard, keys):
    path = root / (shard["id"] + ".npz")
    if shard["count"] != len(keys) or file_sha256(path) != shard["sha256"]:
        raise ValueError(f"Invalid EC reference shard: {path.name}")
    with np.load(path, allow_pickle=False) as data:
        if data["keys"].tolist() != keys:
            raise ValueError(f"Wrong EC reference keys: {path.name}")
        values = data["values"]
    if (values.dtype != np.float32 or values.shape != (len(keys), WIDTH)
            or not np.isfinite(values).all() or not np.all(values.any(axis=1))):
        raise ValueError(f"Invalid EC vectors: {path.name}")
    return values


def _build(root, work, size, budget):
    from .plmsearch_embedding import _input_fingerprint
    import torch

    start = monotonic()
    path = root / "source.tsv.gz"
    taxonomy_file = root / "taxa.tsv.gz"
    taxonomy_digest = file_sha256(taxonomy_file)
    sequences, records, counts = _source(path)
    _catalogue(root, sequences, records, counts)
    del records
    print("Reviewed EC reference:", counts, flush=True)
    snapshot = _input_fingerprint(path, MODEL)
    if not _compatible(snapshot):
        raise ValueError("Need AlphaGEM's local pinned ESM1b checkpoint and pooling recipe")
    recipe = snapshot["recipe"]
    recipe.setdefault("execution", "cuda-resident-fp32-v1" if torch.cuda.is_available() else "cpu-fp32-v1")
    recipe["token_budget"] = budget
    base = dict(schema=SCHEMA, release=RELEASE, source_url=SOURCE_URL, source_sha256=SOURCE_SHA,
                model=snapshot["model"], recipe=recipe, counts=counts, shard_size=size)
    manifest_path = root / "manifest.json"
    manifest = dict(base, status="building", shards=[])
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        if any(manifest.get(k) != v for k, v in base.items()):
            raise ValueError("EC build inputs changed; start in a new directory")
    parts = list(_parts(sequences, size))
    shards = manifest["shards"]
    if len(shards) > len(parts):
        raise ValueError("Too many EC shards")
    for (name, keys), shard in zip(parts, shards):
        if name != shard["id"]:
            raise ValueError("Invalid EC shard order")
        _read_part(root, shard, keys)
    _link_shards(root, shards)
    if manifest["status"] == "completed":
        if (len(shards) != len(parts) or manifest.get("taxonomy_sha256") != TAXONOMY_SHA
                or manifest.get("reference_sha256") != _identity(manifest)):
            raise ValueError("Invalid completed EC reference")
        print("Existing complete reference verified", flush=True)
        return
    if manifest["status"] != "building":
        raise ValueError("Invalid EC build state")
    manifest.update(taxonomy_sha256=TAXONOMY_SHA, taxonomy_url=TAXONOMY_URL)
    _json(manifest_path, manifest)
    pending = parts[len(shards):]
    remaining = {k for _, keys in pending for k in keys}
    cache, sources = _cached(work, remaining)
    print(f"Pending {len(remaining)}; verified cache {len(cache)}; shards {len(parts)}", flush=True)
    engine = None
    done = 0
    for name, keys in pending:
        vectors = {k: cache[k] for k in keys if k in cache}
        missing = [k for k in keys if k not in vectors]
        if missing:
            if engine is None:
                engine = _Model(recipe)
            engine.embed(missing, sequences, vectors)
        values = np.stack([vectors[k] for k in keys])
        filename = root / (name + ".npz")
        _write(filename, lambda fp: np.savez(fp, keys=keys, values=values))
        shard = dict(id=name, count=len(keys), sha256=file_sha256(filename), reused=len(keys)-len(missing))
        if shard["reused"]:
            shard["cache_sources"] = sources
        _read_part(root, shard, keys)
        shards.append(shard)
        _json(manifest_path, manifest)
        _link_shards(root, [shard])
        done += len(keys)
        print(f"Shard {len(shards)}/{len(parts)}: {done} processed; max length {len(sequences[keys[-1]])}; "
              f"{monotonic()-start:.1f}s", flush=True)
    current = _input_fingerprint(path, MODEL)
    if current["fasta_sha256"] != snapshot["fasta_sha256"] or current["model"] != snapshot["model"]:
        raise RuntimeError("Source or model changed while embedding")
    if file_sha256(taxonomy_file) != taxonomy_digest:
        raise RuntimeError("Taxonomy changed while embedding")
    for (_, keys), shard in zip(parts, shards):
        _read_part(root, shard, keys)
    manifest.update(status="completed", reference_sha256=_identity(manifest))
    _json(manifest_path, manifest)
    print("Complete", manifest["reference_sha256"], flush=True)


def build(root, *, work=None, size=SIZE, budget=4096):
    if size < 1 or budget < SCOPE["truncation_seq_length"] + 2:
        raise ValueError("Invalid shard size or token budget")
    from .esm_streaming import streamed_device_lock

    root = Path(root)
    with (root / ".build.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lock_gpu = os.environ.get("ALPHAGEM_ESM_STREAM_GPU") == "1"
        with streamed_device_lock() if lock_gpu else nullcontext():
            _build(root, Path(work) if work else None, size, budget)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--download", action="store_true", help="Fetch the two pinned Swiss-Prot TSV files")
    parser.add_argument("--catalogue-only", action="store_true", help="Export protein, EC and taxonomy tables without inference")
    parser.add_argument("--cache-root", type=Path, help="Optional trusted local AlphaGEM working directory")
    parser.add_argument("--shard-size", type=int, default=SIZE)
    parser.add_argument("--token-budget", type=int, default=4096)
    args = parser.parse_args()
    if args.download:
        _download(args.root)
    if args.catalogue_only:
        catalogue(args.root)
    else:
        build(args.root, work=args.cache_root, size=args.shard_size, budget=args.token_budget)


if __name__ == "__main__":
    main()
