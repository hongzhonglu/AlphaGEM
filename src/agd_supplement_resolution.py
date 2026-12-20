"""Append auditable class-only evidence without replacing earlier conflicts."""
from collections import Counter

from .agd_annotation_union import _table
from .agd_class_resolution import _artifacts, _refresh
from .agd_series_register import _materials
from .agd_union_prepare import dump
from .agd_variant_resolution import check_previous_tables


def _install(db):
    db.execute("""CREATE TABLE supplement_review(
        equation_id TEXT,accession TEXT,parent TEXT,ec TEXT,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),release TEXT NOT NULL,
        PRIMARY KEY(release,equation_id,accession,parent,ec)) WITHOUT ROWID""")
    db.execute("""CREATE TABLE supplement_label(
        equation_id TEXT,ec TEXT,accession TEXT,parent TEXT,release TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec),
        FOREIGN KEY(release,equation_id,accession,parent,ec)
        REFERENCES supplement_review(release,equation_id,accession,parent,ec)) WITHOUT ROWID""")
    db.execute("""CREATE VIEW all_class_reviews AS SELECT * FROM class_review UNION ALL
        SELECT equation_id,accession,parent,ec,decision,detail FROM supplement_review""")
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_lookup'").fetchone()
    if not sql.startswith("CREATE VIEW annotation_lookup AS"):
        raise ValueError("Unexpected base class projection")
    db.execute("DROP VIEW annotation_lookup")
    db.execute(sql + """
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,1,e.flux_id,
            e.terms,l.release||'_supplement_class',1,0,0
        FROM supplement_label l JOIN class_equation e ON e.id=l.equation_id""")


def register(db, report, version, decisions, stats):
    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='supplement_review'").fetchone():
        _install(db)
    members, counts = set(), Counter()
    for key, (state, info) in sorted(decisions.items()):
        rid, code, parent, ec = key
        info = dict(info, release=version)
        db.execute("INSERT INTO supplement_review VALUES(?,?,?,?,?,?,?)", (*key, state, dump(info), version))
        if state != "verified":
            continue
        if (info["adverse"] or info["represented_by"] or info["source_ec"] or not info["proof"]
                or info["scope"] != "chemical_class_only" or info["note_review"] is None
                or info["specific_activity_inferred"] or info["target_protein_assigned"] or info["flux_transfer"]
                or info["assay_direction"] is not None or info["direct_child_ec"] or not _materials(db, rid)
                or ec not in info["current_clauses"]):
            raise ValueError("Insufficient support: " + rid)
        if rid not in members:
            db.execute("INSERT INTO class_prior_outcome SELECT * FROM acid_outcome WHERE id=? AND ec=''", (rid,))
            if db.execute("SELECT changes()").fetchone()[0] != 1:
                raise ValueError("Expected a previously unlabelled equation: " + rid)
            db.execute("""INSERT INTO class_equation SELECT * FROM replay_equation WHERE id=?
                        AND partition='metabolic' AND strict_structure AND ez_ready AND chemical_key=?""",
                       (rid, info["chemical_key"]))
            if db.execute("SELECT changes()").fetchone()[0] != 1:
                raise ValueError("Unverified strict equation: " + rid)
            members.add(rid)
        method = info["proof"]["method"]
        summary = {k: info[k] for k in ("scope", "release", "chemical_key", "target_protein_assigned",
                   "specific_activity_inferred", "flux_transfer", "assay_direction", "direct_child_ec")}
        db.execute("INSERT INTO supplement_label VALUES(?,?,?,?,?,?)",
                   (rid, ec, code, parent, version, dump(dict(summary, method=method))))
        counts[method] += 1
    _refresh(db, supplemental=True)
    report.update(supplement=stats, delta=dict(newly_labelled=len(members), pairs=sum(counts.values()),
                                               methods=dict(counts)))


def validate(db, base):
    n = check_previous_tables(db, base, append=("supplement_review", "supplement_label",
                              "class_prior_outcome", "class_equation"), archives={"acid_outcome": "class_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM main.annotation_lookup EXCEPT SELECT * FROM previous.annotation_lookup
           EXCEPT SELECT * FROM main.annotation_lookup WHERE evidence GLOB 'r[0-9]*_supplement_class'""",
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT * FROM main.replay_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT * FROM main.class_equation EXCEPT SELECT * FROM previous.replay_equation""",
        """SELECT * FROM main.class_prior_outcome EXCEPT SELECT * FROM previous.class_prior_outcome
           EXCEPT SELECT * FROM previous.acid_outcome WHERE ec=''""",
        """SELECT * FROM previous.acid_outcome WHERE id IN (SELECT id FROM previous.class_prior_outcome)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM main.supplement_label)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id FROM main.class_equation GROUP BY id HAVING count(*)!=1""",
        """SELECT id FROM main.class_prior_outcome GROUP BY id HAVING count(*)!=1""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("Supplement projection mismatch: " + sql + str(row))
    return n


def artifacts(db, stage, base, hashes):
    for name in ("supplement_review", "supplement_label"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM {name} ORDER BY 1,2,3,4,5")
    return _artifacts(db, stage, base, hashes)
