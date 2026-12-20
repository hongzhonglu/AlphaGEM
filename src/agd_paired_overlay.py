"""Preserve previous EC evidence and overlay only individually justified decisions."""
import json

from .agd_union_prepare import dump


def _preserve(db, view):
    sql, = db.execute("SELECT sql FROM sqlite_master WHERE name=? AND type='view'", (view,)).fetchone()
    prefix = "CREATE VIEW " + view + " AS"
    if not sql.startswith(prefix):
        raise ValueError("Unexpected prior projection: " + view)
    db.execute("DROP VIEW " + view)
    db.execute(sql.replace(prefix, "CREATE VIEW paired_prior_" + view + " AS", 1))


def _views(db):
    for name in ("compound", "term", "side"):
        view = "acid_active_" + name
        _preserve(db, view)
        prior = ("SELECT c.id,coalesce(d.name,c.name) AS name,c.formula,c.charge,c.smiles "
                 "FROM paired_prior_acid_active_compound c LEFT JOIN paired_display d ON c.id=d.mid"
                 if name == "compound" else f"SELECT * FROM paired_prior_{view}")
        db.execute(f"CREATE VIEW {view} AS {prior} UNION ALL SELECT * FROM paired_{name}")
    # Prior lookup views join replay_equation. Snapshot the affected flags
    # before replacing either view, so the projections do not form a cycle.
    db.execute("""CREATE TABLE paired_flags AS SELECT a.equation_id,
        max(a.ez_ready AND NOT a.scope_conflict AND NOT a.unverified_only AND w.ec IS NULL) AS ready
        FROM annotation_lookup a LEFT JOIN paired_withheld w USING(equation_id,ec)
        WHERE a.equation_id IN (SELECT equation_id FROM paired_withheld)
        GROUP BY a.equation_id""")
    db.execute("CREATE TABLE paired_prior_annotation_lookup AS SELECT * FROM annotation_lookup")
    db.execute("DROP VIEW annotation_lookup")
    db.execute("CREATE UNIQUE INDEX paired_prior_lookup ON paired_prior_annotation_lookup(equation_id,ec)")
    db.execute("""CREATE VIEW annotation_lookup AS
        SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,a.strict_structure,
               CASE WHEN w.ec IS NOT NULL THEN 0 ELSE a.ez_ready END AS ez_ready,
               a.flux_id,a.terms,a.evidence||CASE WHEN w.ec IS NOT NULL THEN ',r25_linkage_conflict'
               ELSE '' END AS evidence,a.inherited_only,a.unverified_only,
               max(a.scope_conflict,w.ec IS NOT NULL) AS scope_conflict
        FROM paired_prior_annotation_lookup a LEFT JOIN paired_withheld w USING(equation_id,ec)
        UNION ALL SELECT l.ec,e.id,e.name,e.partition,e.kind,e.strict_structure,l.ready,e.flux_id,
               e.terms,'r25_paired_'||json_extract(l.detail,'$.basis'),1,0,0
        FROM paired_label l JOIN paired_equation e ON e.id=l.equation_id""")
    _preserve(db, "replay_equation")
    # R24 ez_ready on an unlabelled row may describe material availability, not retrieval.
    # Preserve it outside the edited cohort. Conflicts are specific to one EC, not the column.
    db.execute("""CREATE VIEW replay_equation AS
        SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,coalesce(l.ready,e.ez_ready)
               AS ez_ready,e.flux_id,e.chemical_key
        FROM paired_prior_replay_equation e LEFT JOIN paired_flags l ON l.equation_id=e.id
        UNION ALL SELECT e.id,e.name,e.partition,e.kind,e.terms,e.strict_structure,
               coalesce(l.ready,0),e.flux_id,e.chemical_key FROM paired_equation e LEFT JOIN (
            SELECT equation_id,max(ready) ready FROM paired_label GROUP BY equation_id) l ON l.equation_id=e.id""")


def overlay(db):
    db.execute("""CREATE TABLE paired_prior_outcome AS SELECT * FROM acid_outcome
                  WHERE id IN (SELECT equation_id FROM paired_withheld)""")
    _views(db)
    records = {}
    for rid, ec in db.execute("""SELECT equation_id,ec FROM annotation_lookup
            WHERE ez_ready AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
        records.setdefault(rid, []).append(ec)
    sources = {rid: (a, n) for rid, a, n in db.execute("SELECT equation_id,accession,n FROM paired_trial")}
    for rid, name, labels, valid, eligible in db.execute("""
        SELECT id,name,lookup_ec,verified_scope_ec,eligible FROM annotation_inventory
        WHERE id IN (SELECT equation_id FROM paired_withheld UNION SELECT id FROM paired_equation)
        ORDER BY id"""):
        old = db.execute("SELECT detail FROM paired_prior_outcome WHERE id=?", (rid,)).fetchone()
        if old:
            detail = json.loads(old[0])
            for key in ("acid_scope", "acid_labels", "acid_review"):
                if key in detail:
                    detail["prior_r24_" + key] = detail.pop(key)
            detail["withheld_ec"] = {ec: json.loads(raw) for ec, raw in db.execute(
                "SELECT ec,detail FROM paired_withheld WHERE equation_id=?", (rid,))}
            reason = "terminal_bond_conflict"
        else:
            source, n = sources[rid]
            detail = dict(source="Rhea", accession=source, n=n, source_synonym=False,
                          specific_activity_inferred=False)
            reason = "represented_ionic_form" if valid else "no_source_ec"
        detail.update(lookup_ec=labels, handoff_ec=records.get(rid, []),
                      handoff_reason="ready_for_preparation" if eligible else reason)
        decision = "current_in_scope" if valid else reason
        if old:
            db.execute("UPDATE acid_outcome SET ec=?,ec_decision=?,handoff=?,detail=? WHERE id=?",
                       (valid, decision, eligible, dump(detail), rid))
        else:
            db.execute("INSERT INTO acid_outcome VALUES(?,?,?,?,?,?,?,?,?,?,?)",
                       (rid, name, "derived", "metabolic", "strict_paired_instance", 1,
                        valid, decision, eligible, 0, dump(detail)))
