"""Materialize independently witnessed columns; preserve all R24 originals."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from . import agd_acid_register as acid
from . import agd_paired_scope as scope
from .agd_ez_index import _composition
from .agd_union_prepare import dump, digest

_SCHEMA = (
    """CREATE TABLE paired_display(mid TEXT PRIMARY KEY,previous_name TEXT NOT NULL,
       name TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE paired_source(accession TEXT PRIMARY KEY,status TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE paired_trial(accession TEXT REFERENCES paired_source,n INTEGER CHECK(n>0),
       chemical_key TEXT, equation_id TEXT NOT NULL, decision TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(accession,n,chemical_key)) WITHOUT ROWID""",
    """CREATE TABLE paired_label(equation_id TEXT REFERENCES paired_equation,ec TEXT,
       accession TEXT REFERENCES paired_source,ready INTEGER NOT NULL CHECK(ready IN (0,1)),
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
    """CREATE TABLE paired_hypothesis(id TEXT PRIMARY KEY, accession TEXT REFERENCES paired_source,
       detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
)


def _bind(db, term, specs, available, prefix="P25"):
    graph, formula, z = term["graph"], term["formula"], term["charge"]
    ids = set(term["exact"]) | available[graph]
    ids = {m for m in ids if specs[m][0] != "PMF"}
    if len(ids) > 1:
        raise ValueError("Ambiguous registered molecule: " + term["mid"])
    if ids:
        mid, = ids
        _, f, charge, old = specs[mid]
        if (charge, old) != (z, graph) or _composition(f) != _composition(formula):
            raise ValueError("Inconsistent molecular assignment: " + mid)
    else:
        mid = prefix + "m_" + digest(graph)
        if mid in specs:
            raise ValueError("Duplicate molecule: " + mid)
        specs[mid] = term["name"], formula, z, graph
        db.execute("INSERT INTO paired_compound VALUES(?,?,?,?,?)", (mid, *specs[mid]))
        available[graph].add(mid)
    return [mid, term["role"], str(Fraction(term["q"]))]


def _write_equation(db, item, specs, available, currency, prefix="P25"):
    key = item["chemical_key"]
    rid = prefix + "r_" + key
    slots = [_bind(db, t, specs, available, prefix) for t in item["terms"]]
    drawings, sides = acid._sides(slots, key, specs, currency)
    if ([t[3] for t in drawings] != [t["graph"] for t in item["terms"]]
            or any(s[1] != 0 for s in slots)):
        raise ValueError("Lost a signed structure: " + rid)
    ready = any(state == "materials_ready" for _, state, _ in sides)
    name = " + ".join(_names(item, -1)) + " = " + " + ".join(_names(item, 1))
    db.execute("INSERT INTO paired_equation VALUES(?,?,?,?,?,?,?,?,?)",
               (rid, name, "metabolic", "derived", dump(slots), 1, ready, None, key))
    db.executemany("INSERT INTO paired_term VALUES(?,?,?,?,?)",
                   ((rid, i, *s) for i, s in enumerate(slots)))
    db.executemany("INSERT INTO paired_side VALUES(?,?,?,?)",
                   ((rid, k, s, dump(d)) for k, s, d in sides))
    return rid, ready


def _names(item, sign):
    for t in item["terms"]:
        q = Fraction(t["q"]) * sign
        if q > 0:
            yield ("" if q == 1 else str(q) + " ") + t["name"]

def _grant(db, item, source, rid, ready, current):
    record = {}
    for ec, proof in source["scope"].items():
        if proof["decision"] not in ("main_clause", "reviewed_clause"):
            record[ec] = proof["decision"]
            continue
        represented = sorted(m for m in item["related_by"] if m in current[ec])
        entry = dict(source="Rhea", basis=item["basis"], scope=proof, n=item["n"],
                     represented_by=represented, specific_activity_inferred=False, assay_direction=None,
                     source_synonym=False, flux_transfer=False, parent_ec_transfer=False)
        handoff = bool(ready and not represented)
        db.execute("INSERT INTO paired_label VALUES(?,?,?,?,?)",
                   (rid, ec, source["accession"], handoff, dump(entry)))
        record[ec] = "retrieval" if handoff else ("represented_ion" if represented else "no_materials")
    return record


def _displays(db, instances, specs):
    # Preserve historical names in the original tables. A deposited graph
    # labelled with a variable n, or an incompatible terminal bond, must not
    # mislabel a new finite equation that reuses the same atoms.
    conflicts = {m for m, in db.execute(
        "SELECT mid FROM paired_linkage WHERE decision='terminal_bond_conflict'")}
    displays = {}
    for item in instances:
        for term in item["terms"]:
            if "polymer" not in term["evidence"]:
                continue
            for m in term["exact"]:
                name, _, _, g = specs[m]
                if m not in conflicts and not name.endswith((")n", ")n polyanion")):
                    continue
                if (g != term["graph"] or not term["evidence"].get("authority")
                        or displays.setdefault(m, term["name"]) != term["name"]):
                    raise ValueError("Conflicting finite name: " + m)
                db.execute("INSERT OR IGNORE INTO paired_display VALUES(?,?,?,?)",
                           (m, name, term["name"], dump(term["evidence"])))
    return len(displays)


def register(db, data, ctx):
    for sql in acid._SCHEMA:
        if any("CREATE TABLE acid_" + s + "(" in sql for s in ("term", "compound", "equation", "side")):
            db.execute(sql.replace("acid_", "paired_"))
    for sql in _SCHEMA:
        db.execute(sql)
    sources = {}
    for row in data["decisions"]:
        source = scope.assess(db, ctx, row)
        sources[row["accession"]] = source
        db.execute("INSERT INTO paired_source VALUES(?,?,?)", (row["accession"], row["status"], dump(source)))
    for row in data.get("hypotheses", []):
        db.execute("INSERT INTO paired_hypothesis VALUES(?,?,?)",
                   ("P25h_" + digest(row), row["accession"], dump(row)))
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    available, currency = defaultdict(set), acid._currency(db)
    current = defaultdict(set)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup WHERE ez_ready
            AND NOT unverified_only AND NOT scope_conflict EXCEPT SELECT equation_id,ec FROM paired_withheld"""):
        current[ec].add(rid)
    known = {key: rid for rid, key in db.execute("SELECT id,chemical_key FROM replay_equation WHERE strict_structure")}
    totals = Counter()
    totals["active_names"] = _displays(db, data["instances"], specs)
    with rdBase.BlockLogs():
        for item in sorted(data["instances"], key=lambda x: (x["accession"], x["n"], x["chemical_key"])):
            key, code = item["chemical_key"], item["accession"]
            source = sources[code]
            if not all(t["evidence"].get("authority") for t in item["terms"] if "polymer" in t["evidence"]):
                raise ValueError("No independent finite witness")
            if key in known:
                rid = known[key]
                if item["represented_by"] != [rid]:
                    raise ValueError("Ambiguous chemical column: " + key)
                state = "reused"
                item["labels"] = {}
            else:
                if item["represented_by"]:
                    raise ValueError("Missing prior structure: " + key)
                rid, ready = _write_equation(db, item, specs, available, currency)
                state = "new_closed"
                known[key] = rid
                item["labels"] = _grant(db, item, source, rid, ready, current)
            item["scope_decision"] = ("no_source_ec" if not source["source_ec"] else
                                      "existing_evidence_only" if state == "reused" else "source_review")
            totals[state] += 1
            db.execute("INSERT INTO paired_trial VALUES(?,?,?,?,?,?)",
                       (code, item["n"], key, rid, state, dump(item)))
    totals["compounds"] = sum(map(len, available.values()))
    totals["hypotheses"] = len(data.get("hypotheses", []))
    for table, name, field in (("paired_label", "grants", "ready"), ("paired_withheld", "withdrawals", "was_ready")):
        n, ready = db.execute(f"SELECT count(*),coalesce(sum({field}),0) FROM {table}").fetchone()
        totals[name] = n
        totals[name + "_handoff"] = ready
    return dict(totals)
