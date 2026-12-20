"""Offline same-activity audit of approved Rhea originals in the R15 no-EC ledger.

R7 scoped the initial reference set to R6. R13 registered new primary
equations; R14 separately reviewed unusual chemistry. A historical alias,
a direction xref, and another activity in the same record are not labels.
This audit does not insert any EC or modify any equation.
"""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re

from .agd_ec_coverage import _definitions, _PINS, _resolve
from .agd_ez_catalogue import _DIRECTIONS, _read, _SPROT, _SPROT_SHA
from .agd_expand_ec import _CC, _CC_SHA, _ENZYME, _HEADERS_SHA
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .agd_union_prepare import dump


_REVIEW = "outputs/agd-structure-boundaries-20261220/source-review"
_EXTRA = "outputs/agd-structure-domains-20261220/cc-extra"
_AUDIT = _REVIEW + "/reaction_audit.csv"
_AUDIT_PIN = "32cd9f6ff44a7f22616debd93778751526802a49b13c0ef4347fe81dbdf5b918"
_BATCHES = {
    _CC: (_CC_SHA, _HEADERS_SHA),
    _REVIEW: ("71d2fb76d3e706279841f1897e57b5eb41160c34cf30926acf77f2d437e60dfc",
              "2fffe51a4f41b58e1e8bb1bca978c87ffb56e4aefdfaff12d9a01818e5ea8b9f"),
    _EXTRA: ("a9ff8dc801e42a81f8867fb5bf74a9a04c6d174118dd6a7c059eb6e7de3d1b0b",
             "1c9eaa478718e91b234c9004f5f62203220afb251bcdc479e22d995aa28358a8"),
}
_RELEASE = "2026_04"
_SCHEMA = (
    """CREATE TABLE domain_reference(
        equation_id TEXT REFERENCES annotation_equation(id), accession TEXT,
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,accession)) WITHOUT ROWID""",
    """CREATE TABLE domain_block(
        equation_id TEXT, accession TEXT, entry TEXT, ordinal INTEGER CHECK(ordinal>0),
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,accession,entry,ordinal),
        FOREIGN KEY(equation_id,accession) REFERENCES domain_reference) WITHOUT ROWID""",
)


def _rows(raw, sep="\t"):
    return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter=sep)


def _records(root):
    """Check each original response as well as the complete batch and its receipts."""
    records = {}
    for directory, pins in _BATCHES.items():
        bodies, receipts = sha256(), sha256()
        for path in sorted((root / directory).glob("*.tsv")):
            content = path.read_bytes()
            receipt = path.with_suffix(".json").read_bytes()
            bodies.update(content)
            receipts.update(receipt)
            meta = json.loads(receipt)
            rows = _rows(content)
            if (meta["release"] != _RELEASE or meta["sha256"] != sha256(content).hexdigest()
                    or rows.fieldnames != ["Entry", "Catalytic activity"]):
                raise ValueError(f"Swiss-Prot receipt or field mismatch: {path.name}")
            found = set()
            for row in rows:
                entry = row["Entry"]
                if not entry or entry in records or None in row:
                    raise ValueError(f"Malformed or repeated Swiss-Prot entry {entry}")
                found.add(entry)
                records[entry] = (str(path.relative_to(root)), meta["sha256"], row["Catalytic activity"])
            if (len(found) != int(meta["count"]) or set(meta.get("requested", found)) != found
                    or meta.get("extra") or meta.get("missing")):
                raise ValueError("Incomplete Swiss-Prot batch: " + path.name)
        if (bodies.hexdigest(), receipts.hexdigest()) != pins:
            raise ValueError("Changed Swiss-Prot snapshot: " + directory)
    return records


def _labels(labels, definitions):
    if not labels:
        return "no_ec", None
    if len(labels) != 1:
        return "ambiguous_ec", None
    ec, = labels
    if re.fullmatch(r"[1-7]\.\d+\.\d+\.n\d+", ec):
        return "provisional", None
    if not re.fullmatch(r"[1-7](?:\.\d+){3}", ec):
        return "partial_or_invalid", None
    if ec not in definitions:
        return "unlisted", None
    resolved, status = _resolve(definitions, ec)
    return status, resolved


def _activities(text):
    """Ordinal includes all activities, including ones without an EC or Rhea."""
    for ordinal, raw in enumerate(text.split("CATALYTIC ACTIVITY: ")[1:], 1):
        block = raw.split("; PhysiologicalDirection=", 1)[0]
        ids = re.findall(r"Rhea:RHEA:(\d+)\b", block)
        if len(ids) > 1:
            raise ValueError("Multiple Rhea cross-references in an activity")
        if not ids:
            continue
        equations = re.findall(r"(?:^|: |; )Reaction=([^;]*)(?=;|$)", block)
        if len(equations) != 1:
            raise ValueError(f"Ambiguous Swiss-Prot equation: {ids[0]}")
        labels = re.findall(r"; EC=([^;]*)(?=;|$)", block)
        yield ids[0], ordinal, equations[0], labels, raw


def _scope(root, db):
    gaps = {rid for rid, in db.execute("SELECT id FROM witness_outcome WHERE ec=''")}
    if len(gaps) != 39681:
        raise ValueError("Expected the frozen R15 no-EC ledger")
    scope = {}
    for rid, acc in db.execute("""SELECT s.equation_id,s.accession FROM annotation_source s
            JOIN r7_ec_decision r USING(equation_id) WHERE s.source='Rhea'
            AND s.decision IN ('exact','verified_form','new_closed')"""):
        if rid in gaps:
            scope[rid, acc] = "r7"
    for rid, acc in db.execute("""SELECT child,accession FROM recovery_registration
            WHERE source='Rhea' AND decision='new_instance'"""):
        if rid in gaps:
            scope[rid, acc] = "r13"
    # A previous alias by itself is not proof. These 21 equations have a
    # separate R14 original-column receipt outside the standard source API.
    for row in _rows(_read(root, _AUDIT, _AUDIT_PIN), ","):
        rid = row["equation_id"]
        if rid not in gaps:
            continue
        for acc in json.loads(row["rhea_originals"]):
            if "Rhea:" + acc not in json.loads(row["verified_originals"]):
                raise ValueError("Unverified R14 reaction " + acc)
            scope[rid, acc] = "r14"
    if (Counter(scope.values()) != {"r7": 3492, "r13": 12, "r14": 21}
            or len({rid for rid, _ in scope}) != 3524 or len({a for _, a in scope}) != len(scope)):
        raise ValueError("Missing or ambiguous Rhea origin")
    return scope


def _originals(root, db, wanted):
    originals = {}
    for line in _read(root, _AUDIT_FILE, _AUDIT_SHA).splitlines():
        row = json.loads(line)
        key = row["master_id"]
        if key in wanted and row["rhea_status"] == "Approved":
            originals[key] = row
    if originals.keys() != wanted:
        raise ValueError("Unapproved Rhea origin or missing master")
    packets = {}
    for key, payload in db.execute("SELECT accession,packet FROM annotation_source WHERE source='Rhea'"):
        if key not in originals:
            continue
        packet = json.loads(payload)
        if (packet["status"] != "Approved" or packet["id"] != key or not packet["equation"]
                or packet["equation"] != originals[key]["equation"]):
            raise ValueError("Changed Rhea equation: " + key)
        packets[key] = packet
    if packets.keys() != wanted:
        raise ValueError("Incomplete AGD source packets")
    references = defaultdict(lambda: defaultdict(set))
    for row in _rows(_read(root, _SPROT, _SPROT_SHA)):
        acc, alias, direction = row["MASTER_ID"], row["RHEA_ID"], row["DIRECTION"]
        if acc not in originals:
            continue
        if originals[acc]["direction_aliases"][_DIRECTIONS.index(direction)] != alias:
            raise ValueError("Rhea direction cross-reference mismatch: " + acc)
        references[acc][row["ID"]].add((alias, direction))
    return originals, references


def _match(master, equation, text, definitions):
    """Keep all repeat blocks. Never count a repeated block as another reference."""
    matches = []
    for key, ordinal, observed, labels, raw in _activities(text):
        if key != master:
            continue
        if not equation or observed != equation:
            raise ValueError(f"Swiss-Prot/Rhea equation mismatch: {master}, block {ordinal}")
        decision, canonical = _labels(labels, definitions)
        matches.append((ordinal, decision, dict(raw=raw, equation=observed,
                                                raw_ec=labels, current_ec=canonical)))
    if not matches:
        raise ValueError("Missing same-reaction activity: " + master)
    return matches


def _decision(statuses):
    if not statuses:
        return "no_swiss_reference"
    if len(statuses) > 1:
        return "mixed_blocks"
    return next(iter(statuses))


def audit(root, db):
    """Record raw reaction references in the caller's new release, offline."""
    root = Path(root)
    scope = _scope(root, db)
    originals, refs = _originals(root, db, {a for _, a in scope})
    records = _records(root)
    definitions = _definitions(_read(root, _ENZYME, _PINS["enzyme.dat"]).decode())
    for sql in _SCHEMA:
        db.execute(sql)
    counts, block_counts, by_stage = Counter(), Counter(), defaultdict(Counter)
    labels, entries = Counter(), set()
    for (rid, acc), stage in sorted(scope.items()):
        equation = originals[acc]["equation"]
        rows, statuses = [], Counter()
        by_stage[stage]["masters"] += 1
        for entry, directions in sorted(refs[acc].items()):
            if entry not in records:
                raise ValueError(f"No Swiss-Prot receipt: {acc} {entry}")
            path, digest, text = records[entry]
            matches = _match(acc, equation, text, definitions)
            entries.add(entry)
            by_stage[stage]["references"] += 1
            by_stage[stage]["blocks"] += len(matches)
            if len(matches) > 1:
                by_stage[stage]["repeat_references"] += 1
            for ordinal, decision, detail in matches:
                detail.update(directions=sorted(directions), file=path, sha256=digest)
                rows.append((rid, acc, entry, ordinal, decision, dump(detail)))
                labels.update(detail["raw_ec"])
                statuses[decision] += 1
        outcome = _decision(statuses)
        counts[outcome] += 1
        block_counts.update(statuses)
        info = dict(origin=stage, equation=equation, references=len(refs[acc]),
                    blocks=len(rows), statuses=dict(statuses))
        db.execute("INSERT INTO domain_reference VALUES(?,?,?,?)", (rid, acc, outcome, dump(info)))
        db.executemany("INSERT INTO domain_block VALUES(?,?,?,?,?,?)", rows)
    return dict(release=_RELEASE, equations=len({rid for rid, _ in scope}), masters=len(scope),
                entries=len(entries), references=sum(len(items) for items in refs.values()),
                blocks=sum(block_counts.values()), decisions=dict(counts), block_status=dict(block_counts),
                raw_ec=dict(labels), stages={k: dict(v) for k, v in by_stage.items()},
                sha256={_SPROT: _SPROT_SHA, _AUDIT_FILE: _AUDIT_SHA, _ENZYME: _PINS["enzyme.dat"],
                        _AUDIT: _AUDIT_PIN, **dict(_BATCHES)})
