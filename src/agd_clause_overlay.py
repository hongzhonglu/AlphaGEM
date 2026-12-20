"""Attach reviewed EC labels to existing ions only. Preserve prior dispositions."""
from collections import defaultdict
import json

from .agd_annotation_union import _table
from .agd_clause_scope import review
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE clause_kegg(parent TEXT REFERENCES acid_original,accession TEXT,ec TEXT,
        equation_id TEXT REFERENCES acid_equation,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,accession,ec)) WITHOUT ROWID""",
    """CREATE TABLE clause_trial(equation_id TEXT REFERENCES acid_equation,ec TEXT,accession TEXT,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,ec,accession)) WITHOUT ROWID""",
    """CREATE TABLE clause_grant(equation_id TEXT,ec TEXT,accession TEXT,source TEXT NOT NULL,
        basis TEXT NOT NULL,ready INTEGER NOT NULL CHECK(ready IN (0,1)),
        PRIMARY KEY(equation_id,ec),FOREIGN KEY(equation_id,ec,accession) REFERENCES clause_trial,
        FOREIGN KEY(equation_id,ec,accession) REFERENCES acid_scope) WITHOUT ROWID""",
)


def _update(db, grants):
    db.execute("""CREATE TABLE clause_prior_gap AS SELECT * FROM acid_gap
                  WHERE equation_id IN (SELECT equation_id FROM clause_grant)""")
    db.execute("""CREATE TABLE clause_prior_outcome AS SELECT * FROM acid_outcome
                  WHERE id IN (SELECT equation_id FROM clause_grant)""")
    for rid, raw in db.execute("SELECT equation_id,detail FROM clause_prior_gap"):
        previous = json.loads(raw)
        if previous["labels"] or previous["handoff_ec"]:
            raise ValueError("A previously labelled equation cannot enter the missing-EC audit")
        labels = grants[rid]
        previous.update(labels=sorted(labels), handoff_ec=sorted(e for e, v in labels.items() if v),
                        unsupported_parent_labels=sorted(set(previous["unsupported_parent_labels"]) - labels.keys()),
                        clause_review=dict(db.execute("""SELECT decision,count(*) FROM clause_trial
                            WHERE equation_id=? GROUP BY decision""", (rid,))))
        db.execute("UPDATE acid_gap SET decision='registered',detail=? WHERE equation_id=?", (dump(previous), rid))
    # Retain every earlier evidence identifier verbatim, and tag new labels as R24.
    db.execute("DROP VIEW annotation_lookup")
    db.execute("""CREATE VIEW annotation_lookup AS SELECT * FROM acid_prior_annotation_lookup
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
            e.terms,CASE WHEN g.basis IS NOT NULL THEN 'r24_'||g.basis
                         WHEN json_extract(l.evidence,'$.direct') THEN 'r22_main_clause'
                         ELSE 'r22_verified_member' END,NOT json_extract(l.evidence,'$.direct'),0,0
        FROM acid_label l JOIN acid_equation e ON e.id=l.equation_id LEFT JOIN clause_grant g
          ON g.equation_id=l.equation_id AND g.ec=l.ec""")


def audit(root, db):
    decisions, candidates, summary = review(root, db)
    for sql in _SCHEMA:
        db.execute(sql)
    db.executemany("INSERT INTO clause_kegg VALUES(?,?,?,?,?,?)",
                   ((*key, rid, state, dump(detail)) for key, (rid, state, detail) in sorted(decisions.items())))
    grants = defaultdict(dict)
    for (rid, ec, code), (state, info) in sorted(candidates.items()):
        record = rid, ec, code, state, dump(info)
        db.execute("INSERT INTO clause_trial VALUES(?,?,?,?,?)", record)
        if state != "registered":
            continue
        if (info["accession"] != code or info["parent_ec_transfer"] or info["flux_transfer"]
                or info["assay_direction"] is not None or not info["proof"]
                or info["ready"] and info["represented_by"]):
            raise ValueError("Not a confirmed EC scope: " + rid)
        db.execute("INSERT INTO acid_scope VALUES(?,?,?,?,?)", record)
        db.execute("INSERT INTO clause_grant VALUES(?,?,?,?,?,?)",
                   (rid, ec, code, info["source"], info["basis"], int(info["ready"])))
        grants[rid][ec] = info["ready"]
    _update(db, grants)
    return dict(summary, equations=len(grants), pairs=sum(map(len, grants.values())),
                handoffs=sum(sum(items.values()) for items in grants.values()))


def validate_export(db, stage):
    for table, key in (("acid_gap", "equation_id"), ("acid_outcome", "id")):
        archive = "clause_prior_" + table[5:]
        old = f"SELECT * FROM previous.{table} WHERE {key} IN (SELECT equation_id FROM clause_grant)"
        saved = f"SELECT * FROM main.{archive}"
        unchanged = f"SELECT * FROM previous.{table} WHERE {key} NOT IN (SELECT equation_id FROM clause_grant)"
        for left, right in ((old, saved), (saved, old), (unchanged, f"SELECT * FROM main.{table}")):
            if db.execute(f"{left} EXCEPT {right} LIMIT 1").fetchone():
                raise ValueError("R23 dispositions changed: " + table)
    for sql in (
        """SELECT equation_id,ec,ready FROM main.acid_label EXCEPT SELECT equation_id,ec,ready FROM previous.acid_label
           EXCEPT SELECT equation_id,ec,ready FROM clause_grant""",
        """SELECT equation_id,ec,ready FROM clause_grant INTERSECT SELECT equation_id,ec,ready FROM previous.acid_label""",
        """SELECT equation_id,ec,ready FROM clause_grant EXCEPT SELECT equation_id,ec,ready FROM main.acid_label""",
        """SELECT equation_id,ec,accession FROM main.acid_scope
           EXCEPT SELECT equation_id,ec,accession FROM previous.acid_scope
           EXCEPT SELECT equation_id,ec,accession FROM clause_grant""",
        """SELECT equation_id,ec,accession FROM clause_trial WHERE decision='registered'
           EXCEPT SELECT equation_id,ec,accession FROM clause_grant""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT id FROM previous.replay_equation""",
        """SELECT id,name,terms,kind,strict_structure,partition,flux_id,chemical_key FROM previous.replay_equation
           EXCEPT SELECT id,name,terms,kind,strict_structure,partition,flux_id,chemical_key FROM main.replay_equation""",
        """SELECT id FROM previous.replay_equation WHERE ez_ready
           EXCEPT SELECT id FROM main.replay_equation WHERE ez_ready""",
        """SELECT id FROM main.replay_equation WHERE ez_ready
           EXCEPT SELECT id FROM previous.replay_equation WHERE ez_ready
           EXCEPT SELECT equation_id FROM clause_grant WHERE ready""",
        """SELECT a.parent FROM main.acid_original a WHERE json_extract(a.detail,'$.ledger.preferred')
           LIKE 'keggR:%' EXCEPT SELECT parent FROM clause_kegg""",
        """SELECT g.equation_id FROM clause_grant g JOIN clause_trial t USING(equation_id,ec,accession)
           WHERE g.ready AND json_array_length(t.detail,'$.represented_by')>0
           OR json_extract(t.detail,'$.parent_ec_transfer') OR json_extract(t.detail,'$.flux_transfer')""",
    ):
        if db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("R24 consistency error: " + sql)
    for table in ("prior_gap", "prior_outcome", "grant", "trial", "kegg"):
        _table(db, stage / ("clause_" + table + ".csv"), f"SELECT * FROM clause_{table} ORDER BY 1,2,3")
    _table(db, stage / "ionic_scope.csv", """
        SELECT a.parent,a.child,p.ec AS parent_ec,b.ec AS child_ec,b.handoff,b.ec_decision,
               g.decision AS previous_decision,coalesce(t.counts,0) AS compared
        FROM acid_added a JOIN acid_outcome p ON p.id=a.parent JOIN acid_outcome b ON b.id=a.child
        JOIN previous.acid_gap g ON a.child=g.equation_id
        LEFT JOIN (SELECT equation_id,count(*) counts FROM clause_trial GROUP BY equation_id) t
          ON a.child=t.equation_id ORDER BY a.parent""")
    n, ready = db.execute("SELECT count(*),coalesce(sum(ready),0) FROM clause_grant").fetchone()
    return dict(grants=n, handoffs=ready, bases=dict(db.execute("SELECT basis,count(*) FROM clause_grant GROUP BY 1")))
