"""Build the EC-first projection of the frozen AGD index. No reactions are edited."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
import csv
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from .agd_ec_index import _eligible, verify
from .agd_ez_index import _check_destination, _check_frozen
from .agd_reaction_database import AGDReactionDatabase
from .agd_ec_sources import gap_evidence
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .agd_specificity import open_index
from .plmsearch_pipeline import file_sha256


_EC = re.compile(r"[1-7](?:\.[1-9][0-9]*){3}")
_TRANSFER = re.compile(r"Transferred entry: ([1-7](?:\.[1-9][0-9]*){3})\.")
_MNX = "var/reaction-integration/full/reference-snapshots/mnx45-reac_prop.tsv"
_SEED = "var/reaction-integration/modelseed-2026/raw/snapshot.json"
_PINS = {
    "enzyme.dat": "8864b3b5312248ffbc30dbc8443f925d71a031eec62886648f2415f38ed06942",
    "kegg-ec-reaction.tsv": "c7046b57bad97d455fd8e73658ea213c95745fe9d92fa5ae5e752dec83ab9b94",
    "swissprot_ec_counts": "61d81ce67f10628d2e8e2651b1517213baeefbd7c44a71a3ec8adc4a2c725fcf",
    _SEED: "d3afe63ecffbf7ee625e7a1b20b63ad3825919cb4fb020638fa57c98b644e250",
    _MNX: "8582cc187d03ce127f8e914f8f298282ac9036f1448918117af044ac55b980db",
    _AUDIT_FILE: _AUDIT_SHA,
}
_COVERAGE_RELEASE = "068056585625e37e930a990ef9b222ba7b2d26d6d01b67ebe59576a1ad1c6837"

_SCHEMA = """
ALTER TABLE ec_specific RENAME TO ec_specific_baseline;
CREATE TABLE ec_specific (
    ec TEXT NOT NULL, reaction_id TEXT NOT NULL REFERENCES catalogue,
    basis TEXT NOT NULL, PRIMARY KEY(ec, reaction_id)
) WITHOUT ROWID;
CREATE TABLE ec_alias (
    ec TEXT PRIMARY KEY, canonical_ec TEXT, reason TEXT NOT NULL, definition TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE coverage_meta (key TEXT PRIMARY KEY, value TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE ec_gap (
    ec TEXT PRIMARY KEY, reason TEXT NOT NULL, canonical_ec TEXT, normalization TEXT NOT NULL,
    outcome TEXT NOT NULL, reaction_count INTEGER NOT NULL, reviewed_proteins INTEGER NOT NULL
) WITHOUT ROWID;
CREATE TABLE ec_gap_source (
    ec TEXT NOT NULL REFERENCES ec_gap, source TEXT NOT NULL, accession TEXT NOT NULL,
    result TEXT NOT NULL, targets TEXT NOT NULL, PRIMARY KEY(ec, source, accession, result, targets)
) WITHOUT ROWID;
CREATE TABLE ec_origin (
    ec TEXT NOT NULL, reaction_id TEXT NOT NULL, source TEXT NOT NULL, accession TEXT NOT NULL,
    PRIMARY KEY(ec, reaction_id, source, accession),
    FOREIGN KEY(ec,reaction_id) REFERENCES ec_specific(ec,reaction_id)
) WITHOUT ROWID;
"""
_GAPS = """
SELECT ec, CASE WHEN max(status='metabolic') THEN 'chemically_excluded'
                WHEN max(status='transport') THEN 'transport'
                WHEN max(status='closed') THEN 'closed'
                ELSE 'annotation_only' END
FROM ec_link JOIN catalogue USING(reaction_id)
WHERE ec NOT IN (SELECT ec FROM ec_specific_baseline)
GROUP BY ec ORDER BY ec
"""


def _compact(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def _definitions(text):
    """ExPASy ENZYME DE lines can wrap; provisional n-numbers are not full ECs."""
    result = {}
    for block in text.split("\n//\n"):
        match = re.search(r"^ID   (.+)$", block, re.MULTILINE)
        if match and _EC.fullmatch(match[1]):
            definition = " ".join(re.findall(r"^DE   (.+)$", block, re.MULTILINE))
            if not definition or match[1] in result:
                raise ValueError(f"Invalid ENZYME registration for {match[1]}")
            result[match[1]] = definition
    return result


def _resolve(definitions, ec):
    seen = set()
    while ec in definitions:
        if ec in seen:
            raise ValueError("Cycle in ENZYME transfers")
        seen.add(ec)
        entry = definitions[ec]
        if entry.startswith("Deleted entry"):
            return None, "deleted"
        if not entry.startswith("Transferred entry"):
            return ec, "current" if len(seen) == 1 else "transferred"
        target = _TRANSFER.fullmatch(entry)
        if target is None:
            return None, "split"
        ec = target[1]
    return None, "missing_transfer_target"


def normalize_ec_reason(db, raw):
    """Return (canonical EC or None, reason). Unlisted complete IDs retain only their own ID."""
    ec = str(raw).strip().removeprefix("EC:").strip()
    if not _EC.fullmatch(ec):
        return None, "invalid"
    row = db.execute("SELECT canonical_ec,reason FROM ec_alias WHERE ec=?", (ec,)).fetchone()
    return tuple(row) if row else (ec, "unverified")


def normalize_ec(db, raw):
    return normalize_ec_reason(db, raw)[0]


def _digest(db):
    h = sha256()
    for table in ("ec_specific_baseline", "ec_trace", "ec_alias", "ec_specific",
                  "ec_origin", "ec_gap", "ec_gap_source", "coverage_meta"):
        h.update(table.encode())
        cols = list(db.execute(f"PRAGMA table_info({table})"))
        if not cols:
            raise ValueError(f"Missing coverage table: {table}")
        order = ",".join(str(i + 1) for i in range(len(cols)))
        for row in db.execute(f"SELECT * FROM {table} ORDER BY {order}"):
            h.update(_compact(row).encode() + b"\n")
    return h.hexdigest()


@contextmanager
def open_coverage(path):
    """Read immutable data only; validate the original projection and this release."""
    with open_index(path) as db:
        if _digest(db) != _COVERAGE_RELEASE:
            raise ValueError("Expected the verified AGD v2.7 EC coverage index")
        yield db


def _verify(path, expected):
    if file_sha256(path) != expected:
        raise ValueError(f"Unexpected version of {path.name}")


def _reviewed(path):
    counts = Counter()
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            counts.update(set(x.strip() for x in row["EC number"].split(";")))
    if sha256(_compact(counts).encode()).hexdigest() != _PINS["swissprot_ec_counts"]:
        raise ValueError("Unexpected Swiss-Prot EC counts; expected 2026_04")
    return counts


def _canonical_pairs(db):
    """Keep all original paths. Direct support takes precedence over an equivalent alias."""
    pairs, origins = {}, set()
    for ec, rid, basis in db.execute("SELECT ec,reaction_id,basis FROM ec_specific_baseline"):
        canonical = normalize_ec(db, ec)
        if canonical:
            origins.add((canonical, rid, basis, ec))
            if canonical == ec:
                pairs[canonical, rid] = basis
            else:
                pairs.setdefault((canonical, rid), "enzyme_transfer")
    return pairs, origins



def _adjudicate(evidence, eligible, assigned, verified_ec):
    """Assess jointly so iteration order cannot hide competing EC assignments."""
    proposed = defaultdict(set)
    for ec, _, _, result, targets in evidence:
        if result == "verified" and len(targets) == 1:
            proposed[targets[0]].add(ec)
    for ec, source, name, result, targets in evidence:
        if result == "verified":
            if ec not in verified_ec:
                result = "not_current_ec"
            elif len(targets) != 1 or targets[0] not in eligible:
                result = "no_unique_eligible_equation"
            elif (assigned.get(targets[0], set()) - {ec} or proposed[targets[0]] != {ec}):
                result = "conflicting_ec"
        yield ec, source, name, result, targets


def _populate(db, master, root, enzyme, kegg, reviewed):
    _verify(enzyme, _PINS["enzyme.dat"])
    _verify(kegg, _PINS["kegg-ec-reaction.tsv"])
    for resource in (_AUDIT_FILE, _MNX, _SEED):
        _verify(root / resource, _PINS[resource])
    proteins = _reviewed(reviewed)
    definitions = _definitions(enzyme.read_text(encoding="utf-8"))
    db.executescript(_SCHEMA)
    db.executemany("INSERT INTO ec_alias VALUES(?,?,?,?)", (
        (ec, *_resolve(definitions, ec), desc) for ec, desc in sorted(definitions.items())))
    db.executemany("INSERT INTO coverage_meta VALUES(?,?)", sorted(dict(
        _PINS, schema="agd-ec-coverage-v1", enzyme_release="04-Nov-2026",
        uniprot_release="2026_04").items()))
    pairs, origins = _canonical_pairs(db)
    covered = {ec for ec, _ in pairs}
    assigned = defaultdict(set)
    for ec, rid in pairs:
        assigned[rid].add(ec)
    gaps = dict(db.execute(_GAPS))
    normalized = {ec: normalize_ec_reason(db, ec) for ec in gaps}
    wanted = {canonical or raw for raw, (canonical, _) in normalized.items()}
    eligible = _eligible(db)
    verified_ec = {ec for ec in wanted if normalize_ec_reason(db, ec)[1] == "current"}
    audit = defaultdict(set)
    evidence = list(gap_evidence(db, master, root, kegg, root / _MNX, root / _SEED, wanted))
    for ec, source, name, result, targets in _adjudicate(evidence, eligible, assigned, verified_ec):
        audit[ec].add((source, name, result, _compact(targets)))
        if result == "verified":
            rid, = targets
            pairs.setdefault((ec, rid), source)
            origins.add((ec, rid, source, name))
    db.executemany("INSERT INTO ec_specific VALUES (?,?,?)",
                   ((ec, rid, basis) for (ec, rid), basis in sorted(pairs.items())))
    db.executemany("INSERT INTO ec_origin VALUES (?,?,?,?)", sorted(origins))
    counts = Counter(ec for ec, _ in pairs)
    for raw, reason in gaps.items():
        canonical, status = normalized[raw]
        if canonical in covered:
            outcome = "retrieved_by_normalization"
        elif counts[canonical]:
            outcome = "verified_equation"
        elif canonical is None:
            outcome = status
        else:
            outcome = "no_verified_equation"
        key = canonical or raw
        db.execute("INSERT INTO ec_gap VALUES(?,?,?,?,?,?,?)",
                   (raw, reason, canonical, status, outcome, counts[canonical], proteins[key]))
        db.executemany("INSERT INTO ec_gap_source VALUES(?,?,?,?,?)",
                       ((raw, *line) for line in sorted(audit[key])))
    if len(gaps) != 2038 or not all(rid in eligible for _, rid in pairs):
        raise ValueError("Unexpected gap inventory or ineligible EC target")


def summary(db):
    coverage = db.execute("""
        SELECT count(*), count(distinct ec), count(distinct reaction_id) FROM ec_specific
    """).fetchone()
    # Report both raw and canonical denominators. Many-to-one transfers are not losses.
    normalization = {}
    for level, key in (("ecs", "ec"), ("pairs", "ec,reaction_id")):
        before = db.execute(f"""
            SELECT coalesce(reason,'unverified'), count(*) FROM
                (SELECT DISTINCT {key} FROM ec_specific_baseline)
            LEFT JOIN ec_alias USING(ec) GROUP BY 1
        """)
        totals = dict(before)
        canonical = db.execute(f"""
            SELECT count(*) FROM (SELECT DISTINCT {key} FROM ec_origin
            WHERE source IN ('agd','rhea_subclass','structure_substitution'))
        """).fetchone()[0]
        duplicate = sum(totals.get(k, 0) for k in ("current", "unverified", "transferred")) - canonical
        target = coverage[1] if level == "ecs" else coverage[0]
        normalization[level] = dict(raw=totals, collapsed=duplicate, normalized=canonical,
                                    added=target-canonical, final=target)
    return dict(
        version=dict(db.execute("SELECT * FROM coverage_meta")),
        projection_sha256=_digest(db),
        normalized=dict(db.execute("SELECT reason,count(*) FROM ec_alias GROUP BY reason")),
        projection_changes=normalization,
        original_gaps=dict(db.execute("SELECT reason,count(*) FROM ec_gap GROUP BY reason")),
        gap_outcomes=dict(db.execute("SELECT outcome,count(*) FROM ec_gap GROUP BY outcome")),
        gap_source_hits=dict(db.execute("""
            SELECT source,count(distinct ec) FROM ec_gap_source GROUP BY source
        """)),
        pairs=coverage[0], distinct_ec=coverage[1], distinct_reactions=coverage[2],
        by_basis=dict(db.execute("SELECT basis,count(*) FROM ec_specific GROUP BY basis")),
        reviewed_gaps=db.execute("SELECT count(*) FROM ec_gap WHERE reviewed_proteins>0").fetchone()[0],
    )


def build(root, master, index, enzyme, kegg, reviewed, output):
    """Publish only the verified projection. Do not overwrite inputs or a previous result."""
    dest = Path(output).absolute()
    _check_destination(dest)
    _check_frozen(master)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as scratch:
        path = Path(scratch) / "coverage.sqlite"
        with open_index(index) as source, AGDReactionDatabase(master) as catalogue:
            verify(source)
            with closing(sqlite3.connect(path)) as db:
                source.backup(db)
                db.execute("PRAGMA foreign_keys=ON")
                with db:
                    _populate(db, catalogue, root, enzyme, kegg, reviewed)
                if db.execute("PRAGMA foreign_key_check").fetchone() or (
                        db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]):
                    raise ValueError("Invalid coverage database")
        _check_frozen(master)
        with open_coverage(path) as checked:
            result = summary(checked)
        _check_destination(dest)
        os.link(path, dest)
    return result


def write_gap_report(db, path):
    with path.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        rows = db.execute("""
            SELECT ec_gap.*, count(distinct s.accession) FILTER(WHERE s.source='kegg') AS kegg,
                   count(distinct s.accession) FILTER(WHERE s.source='mnx') AS mnx,
                   count(distinct s.accession) FILTER(WHERE s.source='seed') AS modelseed,
                   count(distinct s.accession) FILTER(WHERE s.source='rhea_equation') AS rhea,
                   count(distinct s.accession) FILTER(WHERE s.source='family') AS agd_families
            FROM ec_gap LEFT JOIN ec_gap_source s USING(ec)
            GROUP BY ec_gap.ec ORDER BY ec_gap.ec
        """)
        writer.writerow([c[0] for c in rows.description])
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    create = modes.add_parser("build")
    create.add_argument("--resource-root", type=Path, default=Path.cwd())
    for flag in ("db", "index", "enzyme", "kegg", "reviewed", "output"):
        create.add_argument("--" + flag, required=True, type=Path)
    check = modes.add_parser("audit")
    check.add_argument("--index", type=Path, required=True)
    check.add_argument("--gaps-csv", type=Path)
    args = parser.parse_args(argv)
    if args.mode == "build":
        result = build(args.resource_root, args.db, args.index, args.enzyme, args.kegg,
                       args.reviewed, args.output)
    else:
        with open_coverage(args.index) as db:
            result = summary(db)
            if args.gaps_csv:
                write_gap_report(db, args.gaps_csv)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
