"""Append source-indexed instances. Retain scope per (equation, EC) pair."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from . import agd_series_family as family
from . import agd_series_member as member
from . import agd_series_scope as scope
from .agd_broad_scope import _adverse
from .agd_expand_sides import _currency, get_sides
from .agd_paired_register import _write_equation
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE series_slot(mid TEXT PRIMARY KEY,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE series_source(accession TEXT PRIMARY KEY,reason TEXT NOT NULL) WITHOUT ROWID""",
    """CREATE TABLE series_label(equation_id TEXT,ec TEXT,accession TEXT REFERENCES paired_source,
        ready INTEGER NOT NULL CHECK(ready IN (0,1)),detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
)


def _materials(db, rid):
    sides = get_sides(db, rid)
    if ({s["side"] for s in sides} != {"negative", "positive"}
            or any(not s["detail"]["strict_structure"] or s["detail"]["assay_direction"] is not None
                   for s in sides)):
        raise ValueError("Unverified structural column: " + rid)
    return any(s["status"] == "materials_ready" and s["detail"]["graphs"] for s in sides)


def _grant(db, rid, item, source, labels, eligible, parents, blocks):
    verdicts = {}
    for ec, proof in source["scope"].items():
        if (rid, ec) in labels:
            verdicts[ec] = "prior_link"
            continue
        if proof["decision"] not in ("main_clause", "reviewed_clause", "verified_pair"):
            verdicts[ec] = proof["decision"]
            continue
        if proof["decision"] == "verified_pair" and item["pair_proof"]["core"] not in (
                "quinone", "fused_quinone"):
            verdicts[ec] = "different_redox_pair"
            continue
        if any(blocks.get((p, ec)) for p in parents[rid] | {rid}):
            verdicts[ec] = "prior_counterevidence"
            continue
        reps = sorted(set(item["related_by"]) & eligible[ec])
        ready = bool(not reps and _materials(db, rid))
        detail = dict(source="Rhea", scope=proof, represented_by=reps, n=item["n"], basis=item["basis"],
                      chemical_key=item["chemical_key"], assay_direction=None, specific_activity_inferred=False,
                      parent_ec_transfer=False, flux_transfer=False)
        db.execute("INSERT INTO series_label VALUES(?,?,?,?,?)",
                   (rid, ec, item["accession"], ready, dump(detail)))
        verdicts[ec] = "retrieval" if ready else ("represented_ion" if reps else "no_materials")
    return verdicts


def _existing(db):
    labels, eligible, parents, blocks = set(), defaultdict(set), defaultdict(set), _adverse(db)
    for rid, ec, active, veto in db.execute("""SELECT equation_id,ec,ez_ready,
            scope_conflict OR unverified_only FROM annotation_lookup"""):
        labels.add((rid, ec))
        if veto:
            blocks[rid, ec].add("excluded_label")
        elif active:
            eligible[ec].add(rid)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM original_locant WHERE withheld
        UNION SELECT equation_id,ec FROM alternative_review WHERE NOT ready"""):
        blocks[rid, ec].add("counterevidence")
    for p, c in db.execute("SELECT parent,child FROM replay_active_instance"):
        parents[c].add(p)
    return labels, eligible, parents, blocks


def register(root, db):
    data = family.review(root, db)
    names = member.apply(root, data["instances"])
    sources = scope.assess(root, db, data)
    for sql in _SCHEMA:
        db.execute(sql)
    db.executemany("INSERT INTO series_slot VALUES(?,?)",
                   ((m, dump(v)) for m, v in sorted(data["slots"].items())))
    db.executemany("INSERT INTO series_source VALUES(?,?)",
                   ((v["accession"], v["reason"]) for v in data["excluded"]))
    for code, row in sorted(sources.items()):
        db.execute("INSERT INTO series_source VALUES(?,?)", (code, row["status"]))
        db.execute("INSERT INTO paired_source VALUES(?,?,?)", (code, row["status"], dump(row)))
    known = {k: rid for rid, k in db.execute("SELECT id,chemical_key FROM replay_equation WHERE strict_structure")}
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    available, currency = defaultdict(set), _currency(db)
    prior = _existing(db)
    counts = Counter()
    with rdBase.BlockLogs():
        for item in sorted(data["instances"], key=lambda r: (r["accession"], r["n"], r["chemical_key"])):
            code, key = item["accession"], item["chemical_key"]
            polymers = [t for t in item["terms"] if t["parent_mid"].startswith("POLYMER:")]
            if (len(polymers) != 2 or sum(Fraction(t["q"]) for t in polymers)
                    or not all(t["evidence"]["n"] == item["n"] and t["evidence"]["authority"]
                               and t["evidence"]["name_audit"] for t in polymers)):
                raise ValueError("Missing independent repeat proof: " + code)
            if key in known:
                rid = known[key]
                if item["represented_by"] != [rid]:
                    raise ValueError("Ambiguous existing chemical column: " + code)
                state = "reused"
            else:
                if item["represented_by"]:
                    raise ValueError("Missing prior structure: " + code)
                rid, _ = _write_equation(db, item, specs, available, currency, "P27")
                known[key] = rid
                state = "new_closed"
            verdicts = _grant(db, rid, item, sources[code], *prior)
            item.update(labels=verdicts, scope_decision="source_review" if verdicts else "no_source_ec")
            db.execute("INSERT INTO paired_trial VALUES(?,?,?,?,?,?)",
                       (code, item["n"], key, rid, state, dump(item)))
            counts[state] += 1
            counts.update(verdicts.values())
            if not verdicts:
                counts[state + "_no_source_ec"] += 1
    counts["new_compounds"] = sum(map(len, available.values()))
    counts["confirmed_names"] = len(names)
    return data["stats"], dict(counts)

def project(db):
    db.execute("""CREATE TABLE series_prior_outcome AS SELECT * FROM acid_outcome
                  WHERE id IN (SELECT equation_id FROM series_label)""")
    for view in ("annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Changed projection: " + view)
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW series_prior_" + view + " AS", 1))
    db.execute("""CREATE VIEW replay_equation AS
        SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,
          max(e.ez_ready,coalesce(l.ready,0)) AS ez_ready,e.flux_id,e.chemical_key
        FROM series_prior_replay_equation e LEFT JOIN (
          SELECT equation_id,max(ready) ready FROM series_label GROUP BY equation_id) l ON l.equation_id=e.id""")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM series_prior_annotation_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
            e.terms,'r27_'||json_extract(l.detail,'$.basis'),1,0,0
        FROM series_label l JOIN replay_equation e ON e.id=l.equation_id""")
    ready = defaultdict(list)
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup WHERE ez_ready
            AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        ready[rid].append(ec)
    origins = {rid: (code, n) for rid, code, n in db.execute("""SELECT equation_id,accession,n
              FROM paired_trial JOIN series_source USING(accession) WHERE reason='verified_structure'""")}
    for rid, name, labels, valid, active in db.execute("""SELECT id,name,lookup_ec,verified_scope_ec,eligible
        FROM annotation_inventory WHERE id IN (
          SELECT equation_id FROM series_label UNION SELECT equation_id FROM paired_trial
          JOIN series_source USING(accession) WHERE reason='verified_structure' AND decision='new_closed')
        ORDER BY id"""):
        code, n = origins[rid]
        old = db.execute("SELECT detail FROM series_prior_outcome WHERE id=?", (rid,)).fetchone()
        detail = json.loads(old[0]) if old else {}
        reason = "represented_ionic_form" if valid else "no_source_ec"
        detail.update(series_source=code, n=n, source_synonym=False, specific_activity_inferred=False,
                      lookup_ec=labels, handoff_ec=ready[rid],
                      handoff_reason="ready_for_preparation" if active else reason)
        decision = "current_in_scope" if valid else reason
        if old:
            db.execute("UPDATE acid_outcome SET ec=?,ec_decision=?,handoff=?,detail=? WHERE id=?",
                       (valid, decision, active, dump(detail), rid))
        else:
            db.execute("INSERT INTO acid_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                       (rid, name, "derived", "metabolic", "strict_paired_instance", 1,
                        valid, decision, active, 0, dump(detail)))
