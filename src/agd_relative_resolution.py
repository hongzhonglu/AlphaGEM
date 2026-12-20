"""R28: preserve verified relative roles in a separate closed transport catalogue."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from rdkit import rdBase

from . import agd_relative_series as series
from .agd_annotation_union import _table
from .agd_expand_sides import _check, _classify, _currency
from .agd_formula_trace import _check as check_file
from .agd_paired_register import _bind
from .agd_paired_resolution import publish
from .agd_series_resolution import _artifacts as export_prior
from .agd_union_interface import _RELATIVE
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-structural-series-20261221/AGD-v2.7-R27"
_PIN = "a08a5892c11181fe151b0eafe51f5277c40b42aa4c568f581eb54122425fc2bd"
_ASSAY = "outputs/agd-structural-series-20261221/limits/negative/evidence.json"
_ASSAY_PIN = "595f9a900c5ac768acf0488eaae51586b9226294ac35098596b96dcb18eb9fd3"
_SCHEMA = (
    """CREATE TABLE relative_source(accession TEXT PRIMARY KEY,status TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE relative_trial(accession TEXT REFERENCES relative_source,n INTEGER,
       equation_id TEXT NOT NULL,chemical_key TEXT NOT NULL UNIQUE,decision TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(accession,n,chemical_key)) WITHOUT ROWID""",
    """CREATE TABLE relative_equation(id TEXT PRIMARY KEY,name TEXT NOT NULL,
       partition TEXT NOT NULL CHECK(partition='transport'),kind TEXT NOT NULL CHECK(kind='derived'),
       terms TEXT NOT NULL CHECK(json_valid(terms)),strict_structure INTEGER NOT NULL CHECK(strict_structure=1),
       ez_ready INTEGER NOT NULL CHECK(ez_ready=0),flux_id TEXT CHECK(flux_id IS NULL),
       chemical_key TEXT NOT NULL UNIQUE) WITHOUT ROWID""",
    """CREATE TABLE relative_term(equation_id TEXT REFERENCES relative_equation,slot INTEGER,mid TEXT NOT NULL,
       role INTEGER NOT NULL CHECK(role IN (0,1)),q TEXT NOT NULL,PRIMARY KEY(equation_id,slot),
       UNIQUE(equation_id,mid,role)) WITHOUT ROWID""",
    """CREATE TABLE relative_side(equation_id TEXT REFERENCES relative_equation,side TEXT,
       status TEXT NOT NULL CHECK(status='transport'),detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(equation_id,side)) WITHOUT ROWID""",
    """CREATE TABLE relative_observation(equation_id TEXT,ec TEXT,chemical_key TEXT,
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
)


def _observation(root, db, master):
    raw = json.loads(check_file(root / _ASSAY, _ASSAY_PIN).read_bytes())
    article, assay = raw["article"], raw["assay"]
    if (not raw["policy"]["assay_level_only"] or raw["policy"]["propagate_to_ec"]
            or raw["policy"]["change_historical_label"] or raw["agd"]["master_sha256"] != master
            or any(sha256(v["text"].encode()).hexdigest() != v["text_sha256"] for v in article["excerpts"])):
        raise ValueError("Invalid scope of the conditional observation")
    for item in assay["matched"]:
        row = db.execute("""SELECT t.detail FROM paired_trial t JOIN annotation_lookup l USING(equation_id)
            WHERE t.accession=? AND t.n=? AND t.equation_id=? AND l.ec=? AND t.chemical_key=?""",
                         (item["accession"], item["n"], item["equation_id"], assay["ec"],
                          item["chemical_key"])).fetchone()
        if (not row or item["n"] not in assay["negative_n"] or item["donor"] != assay["donor"]
                or json.loads(row[0])["equation"] != item["equation"]):
            raise ValueError("Unmatched donor, length or chemical graph")
        db.execute("INSERT INTO relative_observation VALUES(?,?,?,?)",
                   (item["equation_id"], assay["ec"], item["chemical_key"],
                    dump(dict(assay=assay, article=article, policy=raw["policy"], receipt=_ASSAY_PIN))))
    return len(assay["matched"])


def _transport(db, item, specs, currency):
    rid = "R28t_" + item["chemical_key"]
    if (item["partition"] != "transport" or item["pair_proof"]["roles"] != {"In": 0, "Out": 1}
            or {t["role"] for t in item["terms"]} != {0, 1}
            or any({"In": 0, "Out": 1}[t["location"]] != t["role"] or not t["exact"] for t in item["terms"])
            or series._key(item["terms"]) != item["chemical_key"]):
        raise ValueError("Unknown location, structure or coefficient")
    slots = [_bind(db, t, specs, defaultdict(set)) for t in item["terms"]]
    checks = {m: _check(specs[m][3], specs[m][1], specs[m][2], currency) for m, _, _ in slots}
    name = f"Rhea {item['accession']} (n={item['n']}, relative In/Out)"
    db.execute("INSERT INTO relative_equation VALUES(?,?,?,?,?,?,?,?,?)",
               (rid, name, "transport", "derived", dump(slots), 1, 0, None, item["chemical_key"]))
    db.executemany("INSERT INTO relative_term VALUES(?,?,?,?,?)", ((rid, i, *s) for i, s in enumerate(slots)))
    for sign, label in ((-1, "negative"), (1, "positive")):
        half = [s for s in slots if sign * Fraction(s[2]) > 0]
        status, detail = _classify(half, checks, "transport")
        if not half or not detail["strict_structure"] or detail["assay_direction"] is not None:
            raise ValueError("Unverified side: " + rid)
        db.execute("INSERT INTO relative_side VALUES(?,?,?,?)", (rid, label, status, dump(detail)))
    evidence = dict(source="Rhea", accession=item["accession"], n=item["n"], lookup_ec="",
                    handoff_ec=[], handoff_reason="separate_transport", pair_proof=item["pair_proof"])
    db.execute("INSERT INTO acid_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
               (rid, name, "derived", "transport", "relative_series", 1, "", "no_source_ec", 0, 0, dump(evidence)))
    return rid


def _names(db, specs):
    aliases = {}
    for raw, in db.execute("""SELECT t.detail FROM paired_trial t JOIN series_source USING(accession)
            WHERE reason='verified_structure' ORDER BY t.accession,n,chemical_key"""):
        for term in json.loads(raw)["terms"]:
            evidence = term["evidence"].get("name_audit")
            if not evidence:
                continue
            for mid in term["exact"]:
                old, _, _, graph = specs[mid]
                name = evidence["name"]
                if graph != term["graph"] or graph != evidence["graph"] or name != term["name"]:
                    raise ValueError("Unmatched display evidence: " + mid)
                if old == name:
                    continue
                if mid in aliases and aliases[mid][1] != name:
                    raise ValueError("Conflicting verified names: " + mid)
                aliases[mid] = old, name, dump(evidence)
    db.executemany("INSERT INTO paired_display VALUES(?,?,?,?)", ((m, *v) for m, v in sorted(aliases.items())))
    return len(aliases)


def _review(root, db, report):
    result = series.review(root, db)
    for sql in _SCHEMA:
        db.execute(sql)
    observations = _observation(root, db, report["previous_master"])
    old = {k: r for r, k in db.execute("SELECT id,chemical_key FROM replay_equation WHERE strict_structure")}
    specs = {m: (name, f, z, g) for m, name, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    displayed = _names(db, specs)
    currency = _currency(db)
    for row in result["decisions"]:
        code = row["accession"]
        raw, priority, sha = db.execute("""SELECT packet,priority,prompt_sha256 FROM annotation_source
            WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
        packet = json.loads(raw)
        if not (packet["id"] == code and priority and sha):
            raise ValueError("Missing source or routing record")
        row.update(priority=priority, prompt_sha256=sha, source_ec=packet["ec"])
        db.execute("INSERT INTO relative_source VALUES(?,?,?)", (code, row["status"], dump(row)))
    added = 0
    with rdBase.BlockLogs():
        for item in result["instances"]:
            key = item["chemical_key"]
            if key in old:
                rid = old[key]
                if item["represented_by"] != [rid]:
                    raise ValueError("Changed relative key: " + rid)
                verdict = "reused"
            else:
                if item["represented_by"] or item["related_by"]:
                    raise ValueError("Unreconciled relative form")
                rid = _transport(db, item, specs, currency)
                verdict = "new_closed"
                added += 1
            db.execute("INSERT INTO relative_trial VALUES(?,?,?,?,?,?)",
                       (item["accession"], item["n"], rid, key, verdict, dump(item)))
    for view, table in (("replay_equation", "relative_equation"), ("acid_active_term", "relative_term"),
                        ("acid_active_side", "relative_side")):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        db.execute("DROP VIEW " + view)
        db.execute(sql + " UNION ALL SELECT * FROM " + table)
    report.update(relative=result["stats"], inputs=result["sha256"],
                  delta=dict(added=added, conditional_observations=observations, verified_display_names=displayed))


def _validate(db, base):
    n = check_previous_tables(db, base, append=("paired_display", "acid_outcome"))
    for sql in (
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup""",
        """SELECT id,formula,charge,smiles FROM previous.acid_active_compound
           EXCEPT SELECT id,formula,charge,smiles FROM main.acid_active_compound""",
        """SELECT mid,name FROM main.paired_display EXCEPT SELECT id,name FROM main.acid_active_compound""",
        """SELECT id FROM main.annotation_inventory EXCEPT SELECT id FROM previous.annotation_inventory
           EXCEPT SELECT id FROM relative_equation""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT equation_id,chemical_key FROM relative_trial
           EXCEPT SELECT id,chemical_key FROM main.replay_equation WHERE strict_structure""",
        """SELECT id FROM relative_equation EXCEPT SELECT equation_id FROM relative_term
           GROUP BY 1 HAVING count(DISTINCT role)=2""",
        """SELECT id FROM relative_equation EXCEPT SELECT equation_id FROM relative_side
           GROUP BY 1 HAVING count(DISTINCT side)=2""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure GROUP BY 1 HAVING count(*)!=1""",
        """SELECT accession FROM relative_source r WHERE json_extract(detail,'$.instances')!=
           (SELECT count(*) FROM relative_trial t WHERE t.accession=r.accession)""",
    ):
        if db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("R28 relative evidence mismatch: " + sql)
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("source", "trial", "equation", "side", "term", "observation"):
        _table(db, stage / ("relative_" + name + ".csv"), f"SELECT * FROM relative_{name} ORDER BY 1,2,3")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_RELATIVE, previous="r27", version="r28",
                   review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
