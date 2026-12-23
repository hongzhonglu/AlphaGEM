"""Versioned whole-protein Swiss-Prot alignment fallback for missing DeepEC calls."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
from tempfile import TemporaryDirectory

from .ec_specificity import content_digest, file_digest

DEFAULT_INDEX = Path("data_available/ec_reference/uniprot_2026_04/refresh")
_CATALOGUE_SHA = "3556bd87d30361ca6f6c345623808bcafdd923bd0bcb77077d28a2ddfa38fa0d"
_R36_SHA = "dc7cefc7276102d48bda3192785b81cb65bc012647df76e798f5706c7e185ef8"
_FILES = ("reference.dmnd", "labels.tsv")
_VERSION = "ec-refresh-v1"
_RECIPE = dict(identity=65, query_coverage=90, subject_coverage=90, evalue=1e-20,
               relative_bitscore=0.95)


def _diamond_version():
    return subprocess.check_output(["diamond", "version"], text=True).strip()


def _dump(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, indent=2, sort_keys=True)
        stream.write("\n")


def _read(path):
    return closing(sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True))


def build_index(resource_root):
    """Bind DIAMOND and the labels to the same sequence catalogue and R36 EC registry."""
    out = Path(resource_root) / DEFAULT_INDEX
    if os.path.lexists(out):
        raise FileExistsError(out)
    root = out.parent
    catalogue = root / "catalogue.json"
    agd = Path(resource_root) / "data_available/agd/AGD-v2.7-R36/ec.sqlite"
    if file_digest(catalogue) != _CATALOGUE_SHA or file_digest(agd) != _R36_SHA:
        raise ValueError("Unexpected Swiss-Prot catalogue or AGD EC registry")
    meta = json.loads(catalogue.read_bytes())
    fasta = root / "proteins.fasta"
    db = root / "ec_reference.sqlite"
    for path in (fasta, db):
        if file_digest(path) != meta["files"][path.name]:
            raise ValueError(f"Unexpected sequence catalogue file: {path}")
    with _read(agd) as conn:
        current = dict(conn.execute("SELECT ec,canonical_ec FROM ec_alias WHERE canonical_ec IS NOT NULL"))
    with TemporaryDirectory(dir=root) as tmp:
        stage = Path(tmp) / "index"
        stage.mkdir()
        with _read(db) as conn, (stage / "labels.tsv").open("x") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["sequence_sha256", "input_sha256", "accession", "ec"])
            labels = set()
            for seq, inp, acc, ec in conn.execute("""
                    SELECT sequence_sha256,input_sha256,accession,ec
                    FROM sequence JOIN protein USING(sequence_sha256)
                    JOIN protein_ec USING(accession) ORDER BY sequence_sha256, accession, ec"""):
                # Retain a sequence even when no unambiguous EC survives normalization.
                mapped = current.get(ec, "")
                writer.writerow((seq, inp, acc, mapped))
                if mapped:
                    labels.add(mapped)
        subprocess.run(["diamond", "makedb", "--in", fasta, "--db", stage / "reference.dmnd",
                        "--threads", "4", "--quiet"], check=True)
        _dump(stage / "manifest.json", dict(version=_VERSION, diamond=_diamond_version(),
              release=meta["release"], catalogue_sha256=_CATALOGUE_SHA, registry_sha256=_R36_SHA,
              labels=len(labels), files={k: file_digest(stage / k) for k in _FILES}))
        stage.rename(out)
    return out


def _validate(index):
    data = json.loads((index / "manifest.json").read_text())
    if (data["version"] != _VERSION or data["catalogue_sha256"] != _CATALOGUE_SHA
            or data["registry_sha256"] != _R36_SHA or data["release"] != "2026_04"
            or data["diamond"] != _diamond_version()
            or data["files"] != {k: file_digest(index / k) for k in _FILES}):
        raise ValueError("Incompatible or modified EC refresh index")
    return data


def _search(index, queries, temp):
    """Use opaque query IDs; input order must never change the assignment."""
    fasta = temp / "input.faa"
    result = temp / "hits.tsv"
    with fasta.open("x") as out:
        for i, seq in enumerate(queries):
            if not re.fullmatch("[A-Z]+", seq):
                raise ValueError(f"Invalid sequence at EC refresh query {i}")
            out.write(f">q{i}\n{seq}\n")
    subprocess.run(["diamond", "blastp", "-d", index / "reference.dmnd", "-q", fasta, "-o", result,
                    "--id", str(_RECIPE["identity"]), "--query-cover", str(_RECIPE["query_coverage"]),
                    "--subject-cover", str(_RECIPE["subject_coverage"]), "--evalue", str(_RECIPE["evalue"]),
                    "--max-target-seqs", "0", "--max-hsps", "1", "--threads", "8", "--quiet",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "bitscore", "evalue"],
                   check=True)
    matches = defaultdict(dict)
    with result.open() as src:
        for query, key, identity, qcov, scov, bits, expect in csv.reader(src, delimiter="\t"):
            i = int(query.removeprefix("q"))
            if not 0 <= i < len(queries) or query != f"q{i}" or key in matches[i]:
                raise ValueError("Invalid or duplicate DIAMOND target")
            matches[i][key] = dict(bits=float(bits), identity=float(identity), query_coverage=float(qcov),
                                   subject_coverage=float(scov), evalue=float(expect))
    return matches


def _labels(index, wanted):
    """Group by sequence first: duplicated accessions can never manufacture agreement."""
    result = {}
    if wanted:
        with (index / "labels.tsv").open() as f:
            next(f)
            for key, inp, acc, ec in csv.reader(f, delimiter="\t"):
                if key in wanted:
                    _, records = result.setdefault(key, (inp, defaultdict(set)))
                    codes = records[acc]
                    if ec:
                        codes.add(ec)
        if result.keys() != wanted:
            raise ValueError("Missing sequence labels for DIAMOND result")
    return result


def _adjudicate(hits, labels, blocked_ids, blocked_inputs):
    eligible = {}
    for key, hit in hits.items():
        prefix, records = labels[key]
        if prefix in blocked_inputs or not blocked_ids.isdisjoint(records):
            continue
        eligible[key] = hit
    if not eligible:
        return ("self_only" if hits else "no_hit"), [], {}
    floor = max(h["bits"] for h in eligible.values()) * _RECIPE["relative_bitscore"]
    selected = {}
    sets = []
    for key, hit in sorted(eligible.items()):
        if hit["bits"] >= floor:
            records = labels[key][1]
            selected[key] = dict(hit, accessions={a: sorted(v) for a, v in records.items()})
            sets.extend(records.values())
    # Taking the common subset can erase the true function of a multidomain
    # neighbour. Require the complete sets to agree across all near ties.
    agreed = sets[0]
    if not agreed or any(codes != agreed for codes in sets[1:]):
        return "conflicting_labels", [], selected
    if len(agreed) > 1 and len(selected) < 2:
        return "singleton_multifunction", [], selected
    return "consensus", sorted(agreed), selected


def _input_digest(seq):
    return sha256(seq[:1022].encode("ascii")).hexdigest()


def refresh_calls(sequences, existing, index, output):
    """Return extra (gene, EC) pairs for the DeepEC slot; publish audit into a private stage."""
    index, output = Path(index), Path(output)
    meta = _validate(index)
    genes = sorted(g for g in sequences if not existing.get(g))
    query = [sequences[g] for g in genes]
    with TemporaryDirectory(dir=output) as tmp:
        hits = _search(index, query, Path(tmp)) if genes else {}
    labels = _labels(index, {key for row in hits.values() for key in row})
    audit = output / "ec_refresh.tsv"
    calls = []
    status = Counter()
    with audit.open("x") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene", "result", "ecs", "hit_count", "witnesses"))
        for i, gene in enumerate(genes):
            matches = hits.get(i, {})
            reason, codes, witnesses = _adjudicate(matches, labels, {gene}, {_input_digest(query[i])})
            status[reason] += 1
            calls.extend((gene, ec) for ec in codes)
            writer.writerow((gene, reason, ";".join(codes), len(matches), json.dumps(witnesses, sort_keys=True)))
    _dump(output / "ec_refresh.json", dict(index=meta, recipe=_RECIPE, counts=status, gene_ec=len(calls),
          targets=len(sequences), existing_skipped=len(sequences) - len(genes),
          sequences_sha256=content_digest(sequences), audit_sha256=file_digest(audit)))
    return calls


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build the EC refresh index")
    parser.add_argument("--resource-root", required=True, type=Path)
    print(build_index(parser.parse_args().resource_root))
