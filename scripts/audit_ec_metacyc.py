"""Audit MetaCyc labels on the original EC gaps. Never assign an equation from an ID."""

import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from hashlib import sha1, sha256
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

from src.agd_ec_coverage import normalize_ec, open_coverage
from src.agd_ez_index import _check_frozen
from src.agd_reaction_database import AGDReactionDatabase
from src.agd_references import _AGD_27
from src.plmsearch_pipeline import file_sha256


_TREE = "fb980c79c119f7e29ccfdd7ce88e01a42d2650cc"
_PATH = "Biochemistry/Provenance/MetaCyc/MetaCyc_reactions.tsv"
_BLOB = "f803157b3fd294962acb71f6fdb1ab1686de38f0"
_SHA = "0959abe127b0075b97baa1e44403dcf11bb3e6cb4aded5856c2796937a01dffa"

_METRICS = ("direct_ids", "citation_ids", "master_agrees", "master_other_ec_only",
            "index_agrees", "index_other_ec_only", "citation_index_agrees",
            "citation_index_other_ec_only", "disjoint_target_sets", "multiple_targets")


def _source(base):
    tree = json.loads((base / "modelseed-2026/raw/github-tree.json").read_text())
    entry, = (item for item in tree["tree"] if item["path"] == _PATH)
    path = base / "full/modelseed-metacyc-independent-review/MetaCyc_reactions.tsv"
    data = path.read_bytes()
    git_blob = sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
    if (tree["sha"] != _TREE or entry["size"] != len(data) or git_blob != entry["sha"]
            or git_blob != _BLOB or sha256(data).hexdigest() != _SHA):
        raise ValueError("Unexpected MetaCyc provenance snapshot")
    records = {}
    for row in csv.DictReader(io.StringIO(data.decode()), delimiter="\t", quoting=csv.QUOTE_NONE):
        accession = row["id"]
        if not accession or accession in records or not row["equation"] or None in row:
            raise ValueError("Invalid MetaCyc source record")
        records[accession] = set(row["enzymes"].split("|")) - {""}
    return records


def _join(values):
    return ";".join(sorted(values))


def compare(db, agd, records):
    """Preserve one row per *original* gap, even if several numbers share a successor."""
    canonical = lru_cache(maxsize=None)(lambda ec: normalize_ec(db, ec))
    exact, normalized, direct, cited = (defaultdict(set) for _ in range(4))
    master, index = defaultdict(set), defaultdict(set)
    for accession, labels in records.items():
        for raw in labels:
            exact[raw].add(accession)
            if code := canonical(raw):
                normalized[code].add(accession)
    for accession, rid in agd.execute(
        "SELECT accession,reaction_id FROM reaction_accession WHERE namespace='metacyc'"
    ):
        direct[accession].add(rid)
    for label, rid, authority in agd.execute("SELECT ec,reaction_id,evidence_source FROM reaction_ec_evidence"):
        if code := canonical(label):
            master[rid].add(code)
            if authority and authority.startswith("metacyc:"):
                cited[code, authority.split(":", 1)[1]].add(rid)
    for code, rid in db.execute("SELECT ec,reaction_id FROM ec_specific"):
        index[rid].add(code)

    gaps, matches = [], []
    for raw, code, normalization, outcome in db.execute(
        "SELECT ec,canonical_ec,normalization,outcome FROM ec_gap ORDER BY ec"
    ):
        if code != canonical(raw):
            raise ValueError(f"EC normalization changed: {raw}")
        ids = normalized[code] if code else set()
        counts = dict.fromkeys(_METRICS, 0)
        for acc in sorted(ids):
            x, c = direct[acc], cited[code, acc]
            targets = x | c
            # A citation records an EC's provenance, not an independent equation match.
            detail = dict(direct_ids=_join(x), citation_ids=_join(c),
                          master_agrees=_join(r for r in x if code in master[r]),
                          master_other_ec_only=_join(r for r in x if master[r] and code not in master[r]),
                          index_agrees=_join(r for r in x if code in index[r]),
                          index_other_ec_only=_join(r for r in x if index[r] and code not in index[r]),
                          citation_index_agrees=_join(r for r in c if code in index[r]),
                          citation_index_other_ec_only=_join(r for r in c if index[r] and code not in index[r]),
                          disjoint_target_sets=int(bool(x and c and not x & c)),
                          multiple_targets=int(len(targets) > 1))
            for metric in _METRICS:
                counts[metric] += int(bool(detail[metric]))
            matches.append(dict(ec=raw, canonical_ec=code, accession="metacyc:" + acc,
                                source_labels=_join(records[acc]), **detail))
        scope = ("unusable_ec" if not code else "no_source_match" if not ids else
                 "direct_xref" if counts["direct_ids"] else
                 "citation_only" if counts["citation_ids"] else "source_only")
        gaps.append(dict(ec=raw, canonical_ec=code or "", normalization=normalization,
                         index_outcome=outcome, comparison=scope, exact_raw_ids=len(exact[raw]),
                         normalized_ids=len(ids), **counts, added=0))
    return gaps, matches


def _export(path, records):
    with path.open("x", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(records[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def audit(root, index, output):
    if os.path.lexists(output):
        raise FileExistsError(output)
    base = root / "var/reaction-integration"
    master = base / "full/alphagem-agd-id-v2.7/alphagem_master.sqlite"
    _check_frozen(master)
    records = _source(base)
    digest = file_sha256(index)
    with open_coverage(index) as db, AGDReactionDatabase(master) as agd:
        gaps, matches = compare(db, agd.db, records)
    if len(gaps) != 2038 or not matches or digest != file_sha256(index):
        raise ValueError("Incomplete gap cohort or modified EC index")
    _check_frozen(master)
    measures = ("exact_raw_ids", "normalized_ids", *_METRICS)
    summary = dict(schema="agd-metacyc-crosscheck-v1", agd_sha256=_AGD_27, index_sha256=digest,
                   modelseed_tree=_TREE, source_path=_PATH, source_blob=_BLOB, source_sha256=_SHA,
                   source_reactions=len(records), gaps=len(gaps), comparisons=len(matches),
                   scope=dict(Counter(r["comparison"] for r in gaps)),
                   gap_counts={k: sum(bool(r.get(k)) for r in gaps) for k in measures},
                   whole_equation_verified=False, added=0)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        _export(stage / "gaps.tsv", gaps)
        _export(stage / "matches.tsv", matches)
        summary["files"] = {p.name: file_sha256(p) for p in stage.iterdir()}
        (stage / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        stage.rename(output)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, required=True)
    parser.add_argument("--index", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.resource_root, args.index, args.output_dir), indent=2))
