"""Build a protein-scoped activity supplement to the immutable AGD R36 index."""
import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from .agd_ec_coverage import normalize_ec_reason
from .agd_ez_catalogue import _SPROT, _SPROT_SHA
from .agd_leaf import load_leaf_policy
from .agd_reaction_database import AGDReactionDatabase
from .agd_source_resolution import _AUDIT_FILE, _audit_index, resolve_rhea
from .agd_union_interface import open_handoff_index
from .ec_reference import EC, RELEASE, SOURCE_ROWS, SOURCE_SHA
from .ec_specificity import file_digest

ACTIVITIES = "https://rest.uniprot.org/uniprotkb/stream?compressed=true&fields=accession%2Ccc_catalytic_activity&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28ec%3A%2A%29"
_ACTIVITY_SHA = "dbd8d82855e48dc8ab848b8c38483fddf9628c9c1875354a4b69ad2ccd738f65"
_PROTEINS_SHA = "5a82f6af104963ccdf919fd2942f2bcb08271374d850f9a9337f9d90fc19dc33"
_SCHEMA = """
CREATE TABLE activity(
    accession TEXT, sequence_sha256 TEXT, master TEXT, reaction_id TEXT, pmids TEXT,
    protein_ecs TEXT, lookup_ec TEXT, basis TEXT, result TEXT,
    PRIMARY KEY(accession,master)) WITHOUT ROWID;
CREATE INDEX by_sequence ON activity(sequence_sha256);
CREATE INDEX by_ec ON activity(lookup_ec,accession);
CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT) WITHOUT ROWID;
"""


def clauses(text):
    """Evidence and EC must belong to the same reaction, not its direction or neighbours."""
    for block in text.split("CATALYTIC ACTIVITY: ")[1:]:
        part = block.split("; PhysiologicalDirection=")[0]
        masters = re.findall(r"Rhea:RHEA:(\d+)", part)
        labels = re.findall(r"; EC=([^;]+)(?=;|$)", part)
        pmids = set(re.findall(r"ECO:0000269\|PubMed:([1-9]\d*)\b", part))
        if len(masters) == 1 and pmids:
            yield masters[0], labels, pmids


def lookup_key(protein_ecs, labels):
    if labels:
        if len(labels) == 1 and labels[0] in protein_ecs:
            return labels[0], "activity_ec"
        return "", "label_conflict"
    complete = [s for s in protein_ecs if EC.fullmatch(s)]
    if len(complete) == 1:
        ec = complete[0]
        # A compatible partial label is not a second EC and never earns a vote.
        prefixes = {".".join(ec.split(".")[:n] + ["-"] * (4 - n)) for n in range(1, 5)}
        if protein_ecs <= prefixes:
            return ec, "single_protein_ec"
    return "", "ambiguous_protein_ec"


def _sources(root, cc):
    proteins = root / "data_available/ec_reference/uniprot_2026_04/protein_ec.tsv"
    if file_digest(proteins) != _PROTEINS_SHA or file_digest(root / _SPROT) != _SPROT_SHA:
        raise ValueError("Unexpected Swiss-Prot EC catalogue or Rhea release")
    keys, seq = defaultdict(set), {}
    with proteins.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            acc = row["accession"]
            seq[acc] = row["sequence_sha256"]
            keys[acc].add(row["ec"])
    # The search catalogue omits partial and provisional numbers. They still
    # matter when deciding whether a protein has a unique functional scope.
    digest = sha256()
    with gzip.open(proteins.with_name("source.tsv.gz"), "rb") as f:
        digest.update(next(f))
        for line in f:
            digest.update(line)
            acc, raw, sequence = line.decode("ascii").rstrip().split("\t")
            if acc in keys:
                if seq[acc] != sha256(sequence.encode()).hexdigest():
                    raise ValueError("Protein sequence mismatch")
                keys[acc].update(v.strip() for v in raw.split(";") if v.strip())
    if digest.hexdigest() != SOURCE_SHA:
        raise ValueError("Wrong raw protein EC release")
    pubs = defaultdict(set)
    with (root / _SPROT).open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            pubs[row["ID"]].add(row["MASTER_ID"])
    links = defaultdict(set)
    digest, seen = sha256(), set()
    with gzip.open(cc, "rb") as f:
        header = next(f)
        if header.rstrip() != b"Entry\tCatalytic activity":
            raise ValueError("Unexpected catalytic activity columns")
        digest.update(header)
        for line in f:
            digest.update(line)
            acc, text = line.decode().rstrip("\r\n").split("\t")
            if acc in seen:
                raise ValueError("Repeated Swiss-Prot entry")
            seen.add(acc)
            if acc not in keys:
                continue
            for mid, labels, pmids in clauses(text):
                if mid in pubs[acc]:
                    ec, reason = lookup_key(keys[acc], labels)
                    links[acc, mid, ec, reason].update(pmids)
    if digest.hexdigest() != _ACTIVITY_SHA or len(seen) != SOURCE_ROWS or not keys.keys() <= seen:
        raise ValueError("Incomplete or wrong Swiss-Prot 2026_04 activity release")
    return keys, seq, links

def _compile(root, db, catalogue, data):
    keys, seq, links = data
    policy = load_leaf_policy(db)
    missing = {rid: "retrieved" if strict and ready else
               "non_strict_structure" if not strict else "not_ez_ready"
               for rid, strict, ready in db.execute("""
        SELECT id,strict_structure,ez_ready FROM agd.replay_equation
        WHERE partition='metabolic' AND id IN (SELECT origin FROM agd.unlabelled_route)
        AND id NOT IN (SELECT reaction_id FROM annotation_pair)""")}
    # R36 already has whole-equation decisions for imported or closed records.
    approved = defaultdict(set)
    for mid, rid in db.execute("""SELECT accession,equation_id FROM agd.annotation_source
            WHERE source='Rhea' AND decision IN ('exact','verified_form','new_closed')"""):
        approved[mid].add(policy.canonical(rid))
    path = root / _AUDIT_FILE
    st = path.stat()
    ledger = _audit_index(path, (st.st_ino, st.st_size, st.st_ctime_ns))
    hits, counts = [], Counter()
    cache = {}
    for (acc, mid, ec, basis), papers in sorted(links.items()):
        if mid not in cache:
            source = ledger[mid]
            ids = set(approved.get(mid, ()))
            if (source["rhea_status"] == "Approved" and source["complete_structure"]
                    and source["balance_state"] == "balanced" and not source["source_transport"]
                    and not source["known_source_locations"] and not source["source_parse_issues"]
                    and not source["chemistry_issues"]):
                resolution = resolve_rhea(catalogue, mid, resource_root=root)
                if resolution["status"] == "resolved" and resolution["equation_check"] == "verified":
                    ids.add(policy.canonical(resolution["reaction_id"]))
                cache[mid] = next(iter(ids)) if len(ids) == 1 else ""
            else:
                cache[mid] = ""
        rid = cache[mid]
        if rid not in missing:
            counts["not_unique_unlabelled_equation"] += 1
            continue
        if policy.reason(rid, mid):
            counts["non_leaf"] += 1
            continue
        if ec:
            canonical, reason = normalize_ec_reason(db, ec)
            if reason not in {"current", "transferred"} or not canonical or canonical.startswith("7."):
                ec, basis = "", "unverified_ec"
            else:
                ec = canonical
        counts[basis] += 1
        hits.append((acc, seq[acc], mid, rid, ";".join(sorted(papers)),
                     ";".join(sorted(keys[acc])), ec, basis, missing[rid]))
    return hits, counts, policy.metadata


def build(root, cc, index, output):
    if output.exists():
        raise FileExistsError(output)
    data = _sources(root, cc)
    with open_handoff_index(index) as db, AGDReactionDatabase(index.with_name("alphagem_master.sqlite")) as cat:
        hits, counts, leaf = _compile(root, db, cat, data)
    if not hits:
        raise ValueError("No experimental activity links")
    output.parent.mkdir(parents=True, exist_ok=True)
    meta = dict(schema="agd-activity-1", release=RELEASE, source=_ACTIVITY_SHA, proteins=_PROTEINS_SHA,
                index=file_digest(index), leaf=leaf["mask_sha256"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "activity.sqlite"
        with closing(sqlite3.connect(stage)) as con, con:
            con.executescript(_SCHEMA)
            con.executemany("INSERT INTO activity VALUES(?,?,?,?,?,?,?,?,?)", hits)
            con.executemany("INSERT INTO meta VALUES(?,?)", meta.items())
            if con.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
                raise ValueError("Invalid activity supplement")
            n, m, k = con.execute("""SELECT count(distinct accession), count(distinct reaction_id),
                  count(distinct lookup_ec) FROM activity WHERE lookup_ec<>''""").fetchone()
        stage.rename(output)
    return dict(counts=counts, proteins=n, reactions=m, ecs=k, sha256=file_digest(output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("resource-root", "activities", "index", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.resource_root, args.activities, args.index, args.output), indent=2))
