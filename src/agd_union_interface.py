"""Read R6 annotation equations and project only strictly eligible pairs to EZ."""

from contextlib import closing, contextmanager
from fractions import Fraction
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import rdBase

from .agd_ec_coverage import _COVERAGE_RELEASE, open_coverage
from .agd_ez_index import _check_destination
from .ec_specificity import content_digest, file_digest


_APP_ID = 0x41474436  # AGD6
_RELEASE = "AGD v2.7-R6"
_EXPANDED = "AGD v2.7-R7"
_VARIANTS = "AGD v2.7-R8"
_RECONCILED = "AGD v2.7-R9"
_IONIC = "AGD v2.7-R10"
_REPLAYED = "AGD v2.7-R11"
_POSITION = "AGD v2.7-R12"
_RECOVERED = "AGD v2.7-R13"
_BOUNDARY = "AGD v2.7-R14"
_WITNESS = "AGD v2.7-R15"
_DOMAIN = "AGD v2.7-R16"
_ORIGINAL = "AGD v2.7-R17"
_FINITE = "AGD v2.7-R18"
_CROSS = "AGD v2.7-R19"
_DIRECT = "AGD v2.7-R20"
_BROAD = "AGD v2.7-R21"
_ACID = "AGD v2.7-R22"
_PRIMARY = "AGD v2.7-R23"
_CLAUSES = "AGD v2.7-R24"
_PAIRED = "AGD v2.7-R25"
_ALTERNATIVE = "AGD v2.7-R26"
_SERIES = "AGD v2.7-R27"
_RELATIVE = "AGD v2.7-R28"
_PARENT = "AGD v2.7-R29"
_DISCREPANCY = "AGD v2.7-R30"
_CLASS_EDGES = "AGD v2.7-R31"
_PRIMARY_CLASSES = "AGD v2.7-R32"
_NEUTRAL_CLASSES = "AGD v2.7-R33"
_CLASS_PATHS = "AGD v2.7-R34"
_ONTOLOGY_MEMBERS = "AGD v2.7-R35"
_UNLABELLED = "AGD v2.7-R36"
_RELEASES = (_RELEASE, _EXPANDED, _VARIANTS, _RECONCILED, _IONIC, _REPLAYED, _POSITION, _RECOVERED,
             _BOUNDARY, _WITNESS, _DOMAIN, _ORIGINAL, _FINITE, _CROSS, _DIRECT, _BROAD, _ACID, _PRIMARY,
             _CLAUSES, _PAIRED, _ALTERNATIVE, _SERIES, _RELATIVE, _PARENT, _DISCREPANCY, _CLASS_EDGES,
             _PRIMARY_CLASSES, _NEUTRAL_CLASSES, _CLASS_PATHS, _ONTOLOGY_MEMBERS, _UNLABELLED)
_MASTER = "alphagem_master.sqlite"
_INDEX = "ec.sqlite"
# Verified ec_alias rows in the frozen AGD v2.7 coverage index.
_ALIAS_DIGEST = "313921a92999ee25ff1f118a677fae8098e1ea7af49ab3846e2b3ebf0de1c4e8"
_ALIASES = "SELECT ec,canonical_ec,reason,definition FROM ec_alias ORDER BY ec"

# A single equation can have several ECs with different scopes. Do not
# promote a conflicting link simply because another EC is eligible.
_PAIR = """
    SELECT ec, equation_id, evidence, inherited_only, unverified_only, scope_conflict, partition, kind,
           strict_structure, ez_ready,
           CASE WHEN instr(evidence,',r9_contradicted')>0 THEN 'catalytic_scope_conflict'
                WHEN scope_conflict=1 OR (ec LIKE '7.%' AND partition='metabolic') THEN 'scope_conflict'
                WHEN unverified_only=1 THEN 'unverified_ec'
                WHEN partition='transport' THEN 'transport'
                WHEN strict_structure=0 THEN 'non_strict_structure'
                WHEN ez_ready=0 THEN 'not_ez_ready'
                ELSE 'retrieved' END AS result
    FROM {prefix}annotation_lookup
"""
_SCHEMA = f"""
PRAGMA application_id={_APP_ID};
CREATE TABLE meta(key TEXT PRIMARY KEY,value TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE ec_alias(ec TEXT PRIMARY KEY,canonical_ec TEXT,reason TEXT NOT NULL,
                      definition TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE annotation_pair(
    ec TEXT NOT NULL,reaction_id TEXT NOT NULL,basis TEXT NOT NULL,
    inherited_only INTEGER NOT NULL CHECK(inherited_only IN (0,1)),
    unverified_only INTEGER NOT NULL CHECK(unverified_only IN (0,1)),
    scope_conflict INTEGER NOT NULL CHECK(scope_conflict IN (0,1)),
    partition TEXT NOT NULL CHECK(partition IN ('metabolic','transport')),
    kind TEXT NOT NULL,strict_structure INTEGER NOT NULL CHECK(strict_structure IN (0,1)),
    ez_ready INTEGER NOT NULL CHECK(ez_ready IN (0,1)),result TEXT NOT NULL,
    PRIMARY KEY(ec,reaction_id)
) WITHOUT ROWID;
CREATE INDEX by_target ON annotation_pair(reaction_id,result);
CREATE VIEW ec_specific AS SELECT ec,reaction_id,basis,inherited_only FROM annotation_pair
    WHERE result='retrieved';
CREATE VIEW ec_gap AS SELECT ec,CASE WHEN count(DISTINCT result)=1 THEN min(result)
    ELSE 'no_eligible_equation' END AS reason FROM annotation_pair GROUP BY ec
    HAVING sum(result='retrieved')=0;
CREATE TABLE compound(metabolite_id TEXT PRIMARY KEY,smiles TEXT NOT NULL CHECK(smiles!='')) WITHOUT ROWID;
CREATE TABLE term(reaction_id TEXT NOT NULL,slot INTEGER NOT NULL,metabolite_id TEXT REFERENCES compound,
    role INTEGER NOT NULL CHECK(role=0),coefficient TEXT NOT NULL,PRIMARY KEY(reaction_id,slot)) WITHOUT ROWID;
"""
_TERMS = """
    SELECT t.equation_id,t.slot,t.mid,t.role,t.q
    FROM agd.annotation_term t
    WHERE t.equation_id IN (SELECT reaction_id FROM ec_specific)
"""
_COMPOUNDS = """
    SELECT id,smiles FROM agd.annotation_compound WHERE id IN (SELECT metabolite_id FROM term)
"""


_SUPPLEMENT = """SELECT DISTINCT ec,ec,'current',definition FROM agd.domain_supplement
    WHERE decision='current_class_member' ORDER BY ec"""


def _lookup(db, clause, values):
    query = _PAIR.format(prefix="") + " WHERE " + clause + " ORDER BY ec,equation_id"
    for row in db.execute(query, values):
        ec, rid, evidence, inherited, unverified, conflict, part, kind, strict, ready, result = row
        yield dict(ec=ec, equation_id=rid, evidence=evidence, inherited_only=bool(inherited),
                   unverified_only=bool(unverified),
                   scope_conflict=bool(conflict), partition=part, kind=kind, strict_structure=bool(strict),
                   ez_ready=bool(ready), eligible=result == "retrieved", result=result)


def _display_table(db):
    return "replay_equation" if db.execute(
        "SELECT 1 FROM sqlite_master WHERE type='view' AND name='replay_equation'").fetchone() else "annotation_equation"


def _compound_table(db):
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='acid_active_compound'").fetchone():
        return "acid_active_compound"
    if db.execute("SELECT 1 FROM sqlite_master WHERE type='view' AND name='finite_compound'").fetchone():
        return "finite_compound"
    return "witness_compound" if db.execute(
        "SELECT 1 FROM sqlite_master WHERE type='view' AND name='witness_compound'").fetchone() else "annotation_compound"


def _equation(db, rid):
    row = db.execute(f"""
        SELECT id,name,partition,kind,strict_structure,ez_ready,flux_id
        FROM {_display_table(db)} WHERE id=?
    """, (rid,)).fetchone()
    if row is None:
        raise KeyError(rid)
    _, name, part, kind, strict, ready, flux = row
    compounds = _compound_table(db)
    slots = "acid_active_term" if compounds == "acid_active_compound" else "annotation_term"
    terms = [
        dict(slot=slot, metabolite_id=mid, role=role, coefficient=Fraction(q), name=label,
             formula=formula, charge=charge, smiles=graph)
        for slot, mid, role, q, label, formula, charge, graph in db.execute(f"""
            SELECT t.slot,t.mid,t.role,t.q,c.name,c.formula,c.charge,c.smiles
            FROM {slots} t JOIN {compounds} c ON c.id=t.mid
            WHERE t.equation_id=? ORDER BY t.slot
        """, (rid,))
    ]
    if not terms:
        raise ValueError(f"Missing equation terms: {rid}")
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='direct_repair'").fetchone():
        repairs = ("broad_active_repair" if db.execute(
            "SELECT 1 FROM sqlite_master WHERE name='broad_active_repair'").fetchone() else "direct_repair")
        changes = dict(db.execute(f"SELECT mid,graph FROM {repairs} WHERE equation_id=?", (rid,)))
        for term in terms:
            if term["metabolite_id"] in changes:
                term["smiles"] = changes[term["metabolite_id"]]
    result = dict(id=rid, equation_id=rid, name=name, partition=part, kind=kind, terms=terms,
                  strict_structure=bool(strict), ez_ready=bool(ready), flux_id=flux)
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='relative_observation'").fetchone():
        observations = {ec: json.loads(raw) for ec, raw in db.execute(
            "SELECT ec,detail FROM relative_observation WHERE equation_id=? ORDER BY ec", (rid,))}
        if observations:
            result["conditional_observations"] = observations
    return result


def find_annotation_equations(db, ec, *, partition=None, ez_only=False):
    """Return all annotated equations for an exact canonical EC, including non-flux evidence."""
    if not re.fullmatch(r"[1-7](?:\.[1-9][0-9]*){3}", ec):
        raise ValueError("Expected a complete EC number")
    if partition not in (None, "metabolic", "transport"):
        raise ValueError("Expected metabolic or transport")
    return [dict(_equation(db, row["equation_id"]), **row)
            for row in _lookup(db, "ec=?", (ec,))
            if (partition is None or row["partition"] == partition) and (not ez_only or row["eligible"])]


def get_annotation_equation(db, identifier):
    """Resolve retained aliases and expose each link's own scope and inheritance status."""
    alias = db.execute("SELECT equation_id FROM annotation_alias WHERE old_id=?", (identifier,)).fetchone()
    rid = alias[0] if alias else identifier
    result = _equation(db, rid)
    result["links"] = list(_lookup(db, "equation_id=?", (rid,)))
    result["ecs"] = [r["ec"] for r in result["links"]]
    return result


def _immutable(path):
    if any(os.path.lexists(str(path) + suffix) for suffix in ("-wal", "-journal")):
        raise ValueError(f"Uncommitted SQLite changes: {path.name}")
    return path.as_uri() + "?mode=ro&immutable=1"


def _metadata(digest, release=_RELEASE):
    if release not in _RELEASES:
        raise ValueError("Unknown AGD annotation release")
    normalization = _COVERAGE_RELEASE + (" + IUBMB R16 supplement" if release in _RELEASES[10:] else "")
    return dict(schema="agd-ec-r6-v1", release=release, agd_sha256=digest,
                ec_normalization=normalization, rdkit_version=rdBase.rdkitVersion)


def _compare(db, name, expected):
    """Compare every ordered value, including coefficient strings, across both databases."""
    from itertools import zip_longest

    left = db.execute(f"SELECT * FROM {name} ORDER BY 1,2")
    right = db.execute(expected + " ORDER BY 1,2")
    for a, b in zip_longest(left, right):
        if a != b:
            raise ValueError(f"R6 index differs from master: {name}")


def _projection(release):
    if release in _RELEASES[16:]:
        return (_TERMS.replace("agd.annotation_term", "agd.acid_active_term"),
                _COMPOUNDS.replace("agd.annotation_compound", "agd.acid_active_compound"))
    return _TERMS, _COMPOUNDS


def _verify_paired(db, later_withdrawals=""):
    for query in (
        """SELECT w.equation_id FROM agd.paired_withheld w
           LEFT JOIN agd.paired_linkage l USING(mid)
           LEFT JOIN agd.paired_prior_annotation_lookup a USING(equation_id,ec)
           WHERE l.decision IS NOT 'terminal_bond_conflict' OR w.was_ready IS NOT a.ez_ready
           OR a.unverified_only OR a.scope_conflict
           OR json_extract(w.detail,'$.observed') IS NOT json_extract(l.detail,'$.chain')
           OR NOT EXISTS (SELECT 1 FROM agd.acid_active_term t WHERE t.mid=w.mid AND t.equation_id=w.equation_id)""",
        """SELECT equation_id,ec FROM agd.paired_withheld
           EXCEPT SELECT reaction_id,ec FROM annotation_pair WHERE scope_conflict AND NOT ez_ready""",
        """SELECT equation_id,ec FROM agd.paired_prior_annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready
           EXCEPT SELECT equation_id,ec FROM agd.paired_withheld WHERE was_ready""" + later_withdrawals,
        """SELECT equation_id,ec,ready FROM agd.paired_label EXCEPT SELECT reaction_id,ec,ez_ready
           FROM annotation_pair WHERE strict_structure AND inherited_only AND NOT scope_conflict""",
        """SELECT id,chemical_key FROM agd.paired_equation EXCEPT SELECT equation_id,chemical_key
           FROM agd.paired_trial WHERE decision='new_closed'""",
        """SELECT id FROM agd.paired_hypothesis INTERSECT SELECT id FROM agd.replay_equation""",
        """SELECT p.equation_id FROM agd.paired_label p JOIN agd.paired_source s USING(accession)
           WHERE NOT EXISTS (SELECT 1 FROM json_each(s.detail,'$.source_ec') e WHERE e.value=p.ec)
              OR json_extract(p.detail,'$.scope.decision') NOT IN ('main_clause','reviewed_clause')
              OR (p.ready AND json_array_length(p.detail,'$.represented_by')!=0)""",
    ):
        if db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("Inconsistent R25 review: " + query)


def _verify(db, digest, release=_RELEASE):
    if dict(db.execute("SELECT key,value FROM meta")) != _metadata(digest, release):
        raise ValueError("AGD EC index metadata mismatch")
    withdrawals = ""
    domain_eligible = "agd.domain_eligible"
    newer = ""
    if release in _RELEASES[24:]:
        withdrawals = " EXCEPT SELECT equation_id,ec FROM agd.discrepancy_withheld WHERE was_ready"
        for query in (
            """SELECT equation_id,ec FROM agd.annotation_ec WHERE normalization='transferred'
               EXCEPT SELECT equation_id,ec FROM agd.discrepancy_review""",
            """SELECT equation_id,ec,action,decision FROM agd.discrepancy_review
               WHERE action IN ('conflict','unverified')
               EXCEPT SELECT equation_id,ec,action,decision FROM agd.discrepancy_withheld""",
            """SELECT w.equation_id FROM agd.discrepancy_withheld w
               LEFT JOIN agd.discrepancy_review r USING(equation_id,ec)
               LEFT JOIN agd.discrepancy_prior_lookup p USING(equation_id,ec)
               LEFT JOIN annotation_pair a ON a.reaction_id=w.equation_id AND a.ec=w.ec
               WHERE w.action IS NOT r.action OR w.decision IS NOT r.decision OR w.was_ready IS NOT p.ez_ready
                  OR a.ez_ready IS NOT 0 OR a.scope_conflict IS NOT (w.action='conflict')
                  OR a.unverified_only IS NOT (w.action='unverified') OR p.scope_conflict OR p.unverified_only""",
            """SELECT * FROM agd.discrepancy_prior_lookup WHERE (equation_id,ec) NOT IN
               (SELECT equation_id,ec FROM agd.discrepancy_withheld) EXCEPT SELECT * FROM agd.annotation_lookup""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R30 clause evidence: " + query)
    if release in _RELEASES[22:]:
        for query in (
            """SELECT id,chemical_key FROM agd.relative_equation EXCEPT SELECT id,chemical_key
               FROM agd.replay_equation WHERE strict_structure AND NOT ez_ready AND flux_id IS NULL
               AND partition='transport'""",
            """SELECT id FROM agd.relative_equation INTERSECT SELECT reaction_id FROM annotation_pair""",
            """SELECT id FROM agd.relative_equation EXCEPT SELECT equation_id FROM agd.relative_term
               GROUP BY equation_id HAVING count(DISTINCT role)=2""",
            """SELECT id,chemical_key FROM agd.relative_equation EXCEPT SELECT equation_id,chemical_key
               FROM agd.relative_trial WHERE decision='new_closed'""",
            """SELECT equation_id,chemical_key FROM agd.relative_trial EXCEPT SELECT id,chemical_key
               FROM agd.replay_equation WHERE strict_structure""",
            """SELECT equation_id FROM agd.relative_observation WHERE
               json_extract(detail,'$.policy.assay_level_only') IS NOT 1 OR
               json_extract(detail,'$.policy.propagate_to_ec') IS NOT 0 OR
               json_extract(detail,'$.policy.change_historical_label') IS NOT 0""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R28 relative evidence: " + query)
    if release in _RELEASES[21:]:
        newer = " EXCEPT SELECT equation_id,ec FROM agd.series_label WHERE ready"
        for query in (
            """SELECT equation_id,ec,ready FROM agd.series_label EXCEPT SELECT reaction_id,ec,ez_ready
               FROM annotation_pair WHERE strict_structure AND inherited_only AND NOT scope_conflict""",
            """SELECT equation_id,ec FROM agd.series_label INTERSECT SELECT equation_id,ec
               FROM agd.series_prior_annotation_lookup""",
            """SELECT l.equation_id FROM agd.series_label l JOIN agd.paired_source s USING(accession)
               LEFT JOIN agd.paired_trial t USING(accession,equation_id)
               WHERE t.chemical_key IS NOT json_extract(l.detail,'$.chemical_key')
                  OR NOT EXISTS (SELECT 1 FROM json_each(s.detail,'$.source_ec') j WHERE j.value=l.ec)
                  OR coalesce(json_extract(l.detail,'$.scope.decision'),'') NOT IN
                     ('main_clause','reviewed_clause','verified_pair')
                  OR (l.ready AND json_array_length(l.detail,'$.represented_by')!=0)""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R27 evidence: " + query)
    if release in _RELEASES[23:]:
        newer += " EXCEPT SELECT equation_id,ec FROM agd.parent_label WHERE ready"
        for query in (
            """SELECT equation_id,ec,ready FROM agd.parent_label EXCEPT SELECT reaction_id,ec,ez_ready
               FROM annotation_pair WHERE strict_structure AND inherited_only AND NOT scope_conflict
               AND NOT unverified_only AND basis='r29_verified_subclass'""",
            """SELECT reaction_id,ec FROM annotation_pair WHERE basis='r29_verified_subclass'
               EXCEPT SELECT equation_id,ec FROM agd.parent_label""",
            """SELECT equation_id,ec FROM agd.parent_label INTERSECT SELECT equation_id,ec
               FROM agd.parent_prior_annotation_lookup""",
            """SELECT l.equation_id FROM agd.parent_label l
               LEFT JOIN agd.parent_review r USING(equation_id,accession,parent)
               LEFT JOIN agd.paired_trial t USING(equation_id,accession)
               WHERE coalesce(r.decision,'') NOT IN ('verified_single','verified_multiple')
                  OR t.chemical_key IS NOT json_extract(l.detail,'$.chemical_key')
                  OR t.chemical_key IS NOT json_extract(r.detail,'$.chemical_key')
                  OR json_extract(r.detail,'$.chemical_check') IS NOT 'verified'
                  OR json_array_length(r.detail,'$.direction_links') IS NOT 4
                  OR json_array_length(r.detail,'$.source_ec') IS NOT 0
                  OR NOT EXISTS (SELECT 1 FROM json_each(r.detail,'$.current_ec') j WHERE j.value=l.ec)
                  OR json_extract(l.detail,'$.scope') IS NOT 'chemical_class_only'
                  OR json_extract(l.detail,'$.specific_activity_inferred') IS NOT 0
                  OR json_extract(l.detail,'$.target_protein_assigned') IS NOT 0
                  OR json_extract(l.detail,'$.flux_transfer') IS NOT 0
                  OR (l.ready AND json_array_length(l.detail,'$.represented_by')!=0)""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R29 class evidence: " + query)
    if release in _RELEASES[25:]:
        newer += " EXCEPT SELECT equation_id,ec FROM agd.class_label WHERE ready"
        for query in (
            """SELECT equation_id,ec,ready FROM agd.class_label EXCEPT SELECT reaction_id,ec,ez_ready
               FROM annotation_pair WHERE strict_structure AND inherited_only AND NOT scope_conflict
               AND NOT unverified_only AND basis IN ('r31_verified_subclass','r32_verified_subclass')""",
            """SELECT reaction_id,ec FROM annotation_pair WHERE basis IN ('r31_verified_subclass','r32_verified_subclass')
               EXCEPT SELECT equation_id,ec FROM agd.class_label""",
            """SELECT equation_id,ec FROM agd.class_label INTERSECT SELECT equation_id,ec
               FROM agd.class_prior_lookup""",
            """SELECT l.equation_id FROM agd.class_label l
               LEFT JOIN agd.class_review r USING(equation_id,accession,parent,ec)
               LEFT JOIN agd.replay_equation e ON e.id=l.equation_id
               WHERE r.decision IS NOT 'verified' OR e.partition IS NOT 'metabolic'
                  OR e.chemical_key IS NOT json_extract(l.detail,'$.chemical_key')
                  OR e.chemical_key IS NOT json_extract(r.detail,'$.chemical_key')
                  OR json_array_length(r.detail,'$.direction_links') IS NOT 4
                  OR json_array_length(r.detail,'$.source_ec') IS NOT 0
                  OR json_extract(l.detail,'$.scope') IS NOT 'chemical_class_only'
                  OR json_extract(l.detail,'$.specific_activity_inferred') IS NOT 0
                  OR json_extract(l.detail,'$.target_protein_assigned') IS NOT 0
                  OR json_extract(l.detail,'$.flux_transfer') IS NOT 0
                  OR (l.ready AND json_array_length(l.detail,'$.represented_by')!=0)""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R31 class registration: " + query)
    if release in _RELEASES[26:]:
        for query in (
            """SELECT reaction_id,ec FROM annotation_pair WHERE basis='r32_verified_subclass'
               EXCEPT SELECT equation_id,ec FROM agd.class_review WHERE decision='verified'
                 AND json_extract(detail,'$.release')='r32'""",
            """SELECT equation_id,ec FROM agd.class_review WHERE decision='verified'
                 AND json_extract(detail,'$.release')='r32'
               EXCEPT SELECT reaction_id,ec FROM annotation_pair WHERE basis='r32_verified_subclass'""",
            """SELECT equation_id FROM agd.class_review WHERE decision='verified'
                 AND json_extract(detail,'$.release')='r32' AND (
                   json_extract(detail,'$.proof.method') IS NULL
                   OR json_extract(detail,'$.adverse') IS NOT '{}'
                   OR json_extract(detail,'$.chemical_check') IS NOT 'verified'
                   OR json_type(detail,'$.note_review') IS NOT 'array')""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Invalid R32 evidence: " + query)
    if release in _RELEASES[27:]:
        newer += " EXCEPT SELECT equation_id,ec FROM agd.supplement_label"
        for query in (
            """SELECT equation_id,ec,release||'_supplement_class' FROM agd.supplement_label
               EXCEPT SELECT reaction_id,ec,basis FROM annotation_pair WHERE strict_structure
               AND inherited_only AND ez_ready AND NOT scope_conflict AND NOT unverified_only""",
            """SELECT reaction_id,ec,basis FROM annotation_pair WHERE basis GLOB '*_supplement_class'
               EXCEPT SELECT equation_id,ec,release||'_supplement_class' FROM agd.supplement_label""",
            """SELECT equation_id,ec,release FROM agd.supplement_review WHERE decision='verified'
               EXCEPT SELECT equation_id,ec,release FROM agd.supplement_label""",
            """SELECT l.equation_id FROM agd.supplement_label l
               LEFT JOIN agd.supplement_review r USING(release,equation_id,accession,parent,ec)
               LEFT JOIN agd.replay_equation e ON e.id=l.equation_id
               WHERE r.decision IS NOT 'verified' OR e.partition IS NOT 'metabolic'
                  OR e.chemical_key IS NOT json_extract(r.detail,'$.chemical_key')
                  OR e.chemical_key IS NOT json_extract(l.detail,'$.chemical_key')
                  OR json_extract(r.detail,'$.proof.method') IS NULL
                  OR json_extract(r.detail,'$.adverse') IS NOT '{}'
                  OR json_array_length(r.detail,'$.represented_by') IS NOT 0
                  OR json_array_length(r.detail,'$.source_ec') IS NOT 0
                  OR json_type(r.detail,'$.note_review') IS NOT 'array'
                  OR json_extract(r.detail,'$.scope') IS NOT 'chemical_class_only'
                  OR json_extract(r.detail,'$.specific_activity_inferred') IS NOT 0
                  OR json_extract(r.detail,'$.target_protein_assigned') IS NOT 0
                  OR json_extract(r.detail,'$.flux_transfer') IS NOT 0
                  OR (l.release='r33' AND (json_extract(r.detail,'$.proof.direction_authorized') IS NOT 0
                       OR json_extract(r.detail,'$.proof.direction_conflict') IS NOT 1
                       OR json_type(r.detail,'$.independent.iubmb') IS NOT 'object'
                       OR NOT EXISTS (SELECT 1 FROM agd.class_review c WHERE c.equation_id=l.equation_id
                         AND c.accession=l.accession AND c.parent=l.parent AND c.ec=l.ec
                         AND c.decision='direction_conflict')))""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Invalid supplementary class: " + query)
    if release in _RELEASES[28:]:
        if db.execute("""SELECT 1 FROM agd.supplement_review r WHERE release='r34' AND decision='verified'
             AND (json_extract(detail,'$.chemical_check') IS NOT 'verified'
                 OR json_type(detail,'$.paths') IS NOT 'array' OR json_array_length(detail,'$.paths')=0
                 OR json_extract(detail,'$.intermediate_conflicts') IS NOT '{}'
                 OR json_extract(detail,'$.nearer_conflicts') IS NOT '{}'
                 OR json_type(detail,'$.scope_evidence') IS NOT 'object'
                 OR EXISTS (SELECT 1 FROM json_each(r.detail,'$.paths') p
                            WHERE json_extract(p.value,'$.state') IS NOT 'verified'
                            OR json_extract(p.value,'$.sign') IS NOT json_extract(r.detail,'$.sign')
                            OR json_array_length(p.value,'$.links') < 2
                            OR json_array_length(p.value,'$.links') IS NOT json_array_length(p.value,'$.checks')))
             LIMIT 1""").fetchone():
            raise ValueError("Incomplete R34 path evidence")
    if release in _RELEASES[29:]:
        if db.execute("""SELECT 1 FROM agd.supplement_review r WHERE release='r35' AND decision='verified'
            AND (json_extract(detail,'$.chemical_check') IS NOT 'verified'
              OR CASE json_extract(detail,'$.relation')
                WHEN 'shared_master_go_annotation' THEN
                  json_extract(detail,'$.go_authorizes_ec') IS NOT 0
                  OR json_extract(detail,'$.directional_claim') IS NOT 0
                  OR json_array_length(detail,'$.prior_vetoes') IS NOT 0
                  OR COALESCE(json_array_length(detail,'$.go_terms'),0)<1
                  OR json_array_length(detail,'$.go_terms') IS NOT json_array_length(detail,'$.go_evidence')
                  OR abs(coalesce(json_extract(detail,'$.sign'),0))<>1
                  OR json_extract(detail,'$.sign') IS NOT json_extract(detail,'$.proof.direction_sign')
                  OR (json_extract(detail,'$.proof.family')='amide'
                      AND json_extract(detail,'$.proof.subtype_aligned') IS NOT 1)
                WHEN 'rdfs:subClassOf' THEN
                  json_extract(detail,'$.proof.method') IS NOT 'explicit_flavin_intermediate'
                  OR json_extract(detail,'$.proof.excluded') IS NOT 0
                  OR NOT EXISTS (SELECT 1 FROM agd.supplement_review old WHERE old.release='r34'
                     AND old.decision='carrier_class_unverified' AND old.equation_id=r.equation_id
                     AND old.accession=r.accession AND old.parent=r.parent AND old.ec=r.ec)
                ELSE 1 END) LIMIT 1""").fetchone():
            raise ValueError("Inconsistent R35 chemical evidence")
    if release in _RELEASES[30:]:
        for query in (
            """SELECT id FROM agd.acid_outcome WHERE ec=''
               EXCEPT SELECT origin FROM agd.unlabelled_route""",
            """SELECT origin FROM agd.unlabelled_route
               EXCEPT SELECT id FROM agd.acid_outcome WHERE ec=''""",
            """SELECT origin FROM agd.unlabelled_route u LEFT JOIN agd.acid_outcome o ON o.id=u.member
               WHERE u.member!='' AND (o.strict_structure IS NOT 1 OR o.partition IS NOT u.partition)""",
            """SELECT member FROM agd.unlabelled_route WHERE member!=''
               EXCEPT SELECT member FROM agd.unlabelled_term""",
            """SELECT member FROM agd.unlabelled_family f LEFT JOIN agd.acid_outcome o ON f.member=o.id
               WHERE o.ec IS NOT '' OR o.strict_structure IS NOT 1 OR o.partition IS NOT 'metabolic'
                  OR json_type(f.detail,'$.ec') IS NOT 'null'
                  OR json_extract(f.detail,'$.protein_inferred') IS NOT 0
                  OR json_extract(f.detail,'$.flux_transfer') IS NOT 0""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Invalid EC-free structural routing: " + query)
    if release in _RELEASES[20:]:
        domain_eligible = "(SELECT equation_id,ec FROM agd.domain_eligible UNION SELECT * FROM agd.alternative_ready)"
        for query in (
            """SELECT equation_id,ec FROM agd.alternative_ready EXCEPT SELECT equation_id,ec
               FROM agd.domain_pair WHERE NOT ready""",
            """SELECT equation_id,ec FROM agd.alternative_ready EXCEPT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.alternative_review WHERE ready
               AND (json_extract(detail,'$.literature.matched') IS NOT 1 OR
               json_extract(detail,'$.literature_decision') IS NOT 'matched' OR
               json_extract(detail,'$.literature.flux_transfer') IS NOT 0 OR
               json_extract(detail,'$.literature.target_protein_assigned') IS NOT 0 OR
               json_extract(detail,'$.column.test.residual') IS NOT '{}')""",
            """SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.alternative_prior_annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.alternative_ready""" + newer,
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R26 evidence: " + query)
    if release in _RELEASES[19:]:
        _verify_paired(db, withdrawals)
        withdrawals += " EXCEPT SELECT equation_id,ec FROM agd.paired_withheld WHERE was_ready"
    if release in _RELEASES[1:] and db.execute(
            "SELECT count(*) FROM agd.expansion_decision").fetchone()[0] != 67184:
        raise ValueError("Missing R7 reaction ledger")
    if release in _RELEASES[2:] and (db.execute(
            "SELECT count(*) FROM agd.variant_decision").fetchone()[0] != 69085
            or db.execute("""SELECT count(*) FROM agd.r8_ec_decision
                WHERE equation_id NOT GLOB 'V8r_*'""").fetchone()[0] != 38396
            or db.execute("""SELECT id FROM agd.annotation_equation WHERE id GLOB 'V8r_*'
                EXCEPT SELECT equation_id FROM agd.r8_ec_decision LIMIT 1""").fetchone()):
        raise ValueError("Incomplete R8 reaction or EC audit")
    if release in _RELEASES[2:]:
        for table, expected in (("variant_fragment_molecule", 404), ("variant_space", 16762),
                                ("variant_wildcard", 440), ("variant_wildcard_equation", 332)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != expected:
                raise ValueError("Incomplete R8 structure audit: " + table)
        if db.execute("""SELECT mid FROM agd.variant_axis WHERE mode='missing_smiles'
                EXCEPT SELECT mid FROM agd.variant_gap LIMIT 1""").fetchone():
            raise ValueError("Missing R8 gap dispositions")
    if release in _RELEASES[3:]:
        for table, expected in (("reconcile_decision", 70050), ("reconcile_alias", 948),
                                ("reconcile_ec", 40474), ("reconcile_stereo", 6214),
                                ("reconcile_inorganic", 179), ("reconcile_inorganic_equation", 447),
                                ("reconcile_registry", 6157), ("reconcile_split", 3383)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != expected:
                raise ValueError("Incomplete R9 audit: " + table)
        added = (""" EXCEPT SELECT equation_id,ec FROM agd.replay_ec
                    WHERE decision IN ('r11_current','r11_member')""" if release in _RELEASES[5:] else "")
        if release in _RELEASES[6:]:
            added += """ EXCEPT SELECT equation_id,ec FROM agd.position_transport_trial
                          WHERE decision IN ('r12_transport','r12_transport_member')"""
        if release in _RELEASES[7:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.recovery_ec WHERE decision='r13_current'"
        if release in _RELEASES[9:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.witness_ec WHERE decision='r15_member'"
        if release in _RELEASES[10:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.domain_supplement WHERE decision='current_class_member'"
        if release in _RELEASES[13:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.cross_label"
        if release in _RELEASES[14:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.direct_label"
        if release in _RELEASES[15:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.broad_label"
        if release in _RELEASES[16:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.acid_label"
        if release in _RELEASES[19:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.paired_label"
        if release in _RELEASES[21:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.series_label"
        if release in _RELEASES[23:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.parent_label"
        if release in _RELEASES[25:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.class_label"
        if release in _RELEASES[27:]:
            added += " EXCEPT SELECT equation_id,ec FROM agd.supplement_label"
        if db.execute("""SELECT equation_id,ec FROM agd.annotation_lookup
                EXCEPT SELECT equation_id,ec FROM agd.reconcile_ec
                EXCEPT SELECT equation_id,ec FROM agd.reconcile_activity""" + added + " LIMIT 1").fetchone():
            raise ValueError("Missing R9 EC decision")
    if release in _RELEASES[4:]:
        if db.execute("SELECT count(*) FROM agd.ionic_decision").fetchone()[0] != 11218:
            raise ValueError("Incomplete R10 structural audit")
        if db.execute("""SELECT parent,target FROM agd.ionic_trial WHERE decision='verified_column'
            EXCEPT SELECT parent,child FROM agd.expansion_instance
            WHERE relation='r10_registered_ionic' LIMIT 1""").fetchone():
            raise ValueError("Missing R10 registration")
    if release in _RELEASES[5:]:
        for table, n in (("replay_space", 11218), ("replay_origin_audit", 59249),
                         ("replay_link_audit", 331), ("replay_ec_gap", 39524), ("replay_ccd", 6665)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R11 audit: " + table)
        if db.execute("""SELECT equation_id,ec FROM agd.replay_ec WHERE decision='r11_member'
                EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE inherited_only LIMIT 1""").fetchone():
            raise ValueError("R11 membership misclassified")
    if release in _RELEASES[6:]:
        for table, n in (("position_origin", 176492), ("position_match", 150),
                         ("position_transport_gap", 19311), ("position_transport_source", 88)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R12 audit: " + table)
        if db.execute("""SELECT equation_id,ec FROM agd.position_scope WHERE withheld
                EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE scope_conflict LIMIT 1""").fetchone():
            raise ValueError("R12 contradicted cargo misclassified")
    if release in _RELEASES[7:]:
        for table, n in (("recovery_label", 35), ("recovery_centre", 645),
                         ("recovery_missing_parent", 1173), ("recovery_missing", 903)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R13 source audit: " + table)
        if db.execute("""SELECT child FROM agd.recovery_registration WHERE decision='new_instance'
                EXCEPT SELECT id FROM agd.annotation_equation WHERE strict_structure=1 AND flux_id IS NULL
                AND kind='derived' LIMIT 1""").fetchone():
            raise ValueError("Incorrect R13 catalogue status")
    if release in _RELEASES[8:]:
        for table, n in (("boundary_identity", 505), ("boundary_coordination", 435),
                         ("boundary_pmf", 613), ("boundary_outcome", 70329),
                         ("boundary_pair", 16), ("boundary_original", 9)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R14 audit: " + table)
        expected = """SELECT e.equation_id,e.ec FROM agd.annotation_lookup e JOIN agd.boundary_coordination c
            ON e.equation_id=c.parent WHERE c.decision='symmetric' AND NOT e.scope_conflict AND NOT e.unverified_only"""
        actual = "SELECT equation_id,ec FROM agd.boundary_pair"
        if any(db.execute(q + " LIMIT 1").fetchone() for q in
               (expected + " EXCEPT " + actual, actual + " EXCEPT " + expected)):
            raise ValueError("Missing or extraneous R14 label decision")
        if db.execute("""SELECT e.equation_id FROM agd.annotation_lookup e
                JOIN agd.boundary_pair p USING(equation_id,ec)
                WHERE p.ready!=e.ez_ready OR NOT e.strict_structure LIMIT 1""").fetchone():
            raise ValueError("Changed R14 source scope")
    if release in _RELEASES[9:]:
        for table, n in (("witness_match", 24), ("witness_molecule_trial", 397),
                         ("witness_origin", 208326), ("witness_label", 107), ("witness_variant", 172723)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R15 evidence: " + table)
        if db.execute("""SELECT id FROM agd.annotation_equation
            EXCEPT SELECT id FROM agd.witness_outcome LIMIT 1""").fetchone():
            raise ValueError("Missing R15 outcome")
        if db.execute("""SELECT equation_id,ec FROM agd.witness_ec WHERE decision='r15_member'
                EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE inherited_only AND ez_ready
                AND NOT scope_conflict AND NOT unverified_only LIMIT 1""").fetchone():
            raise ValueError("Incorrect R15 membership")
    aliases = list(db.execute(_ALIASES))
    if release in _RELEASES[10:]:
        for table, n in (("domain_outcome", 70333), ("domain_terminal", 1132), ("domain_reference", 3525),
                         ("domain_position", 137), ("domain_fragment", 314), ("domain_space", 498),
                         ("domain_factor", 498), ("domain_pair", 12), ("domain_side", 66)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R16 evidence: " + table)
        expected = """SELECT e.equation_id,e.ec FROM agd.annotation_lookup e JOIN agd.domain_terminal t
            ON e.equation_id=t.parent WHERE t.decision='verified' AND NOT e.scope_conflict
            AND NOT e.unverified_only AND NOT e.inherited_only"""
        actual = "SELECT equation_id,ec FROM agd.domain_pair"
        for q in (expected + " EXCEPT " + actual, actual + " EXCEPT " + expected,
                  """SELECT id FROM agd.annotation_equation EXCEPT SELECT id FROM agd.domain_outcome""",
                  f"""SELECT e.equation_id FROM agd.annotation_lookup e JOIN agd.domain_pair p USING(equation_id,ec)
                     LEFT JOIN {domain_eligible} a USING(equation_id,ec)
                     WHERE e.ez_ready!=(a.ec IS NOT NULL) OR NOT e.strict_structure""",
                  """SELECT equation_id,ec FROM agd.domain_supplement WHERE decision='current_class_member'
                     EXCEPT SELECT reaction_id,ec FROM ec_specific"""):
            if db.execute(q + " LIMIT 1").fetchone():
                raise ValueError("Incorrect R16 coverage: " + q)
        updated = set(db.execute(_SUPPLEMENT))
        if not updated or not updated.issubset(aliases):
            raise ValueError("Missing current IUBMB label")
        aliases = [row for row in aliases if row not in updated]
    if release in _RELEASES[11:]:
        for query in (
            """SELECT parent,child FROM agd.original_form WHERE decision='registered'
               EXCEPT SELECT parent,child FROM agd.replay_active_instance WHERE relation='r17_source_form'""",
            """SELECT id,ec,strict_structure FROM agd.domain_outcome
               EXCEPT SELECT id,ec,strict_structure FROM agd.original_outcome""",
            """SELECT equation_id,ec FROM agd.original_locant WHERE withheld
               INTERSECT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.original_prior_annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.original_locant WHERE withheld""" + withdrawals,
            """SELECT p.parent FROM agd.original_form p JOIN agd.original_outcome a ON a.id=p.parent
               JOIN agd.original_outcome b ON b.id=p.child WHERE p.decision='registered'
               AND (a.strict_structure OR NOT b.strict_structure OR a.partition!=b.partition OR NOT a.children)"""
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Invalid R17 source form")
    if release in _RELEASES[12:]:
        for table, n in (("finite_outcome", 70333), ("finite_domain", 498), ("finite_inverse", 498),
                         ("finite_missing", 610), ("finite_wildcard", 309), ("finite_legacy", 3292)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R18 evidence: " + table)
        for query in (
            """SELECT id,ec,handoff,(strict_structure OR parent IS NOT NULL) FROM agd.original_outcome
               LEFT JOIN agd.finite_original ON id=parent
               EXCEPT SELECT id,ec,handoff,strict_structure FROM agd.finite_outcome""",
            """SELECT parent,chemical_key FROM agd.finite_original
               EXCEPT SELECT id,chemical_key FROM agd.replay_equation WHERE strict_structure AND NOT ez_ready""",
            """SELECT equation_id,ec FROM agd.finite_prior_annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready""" + withdrawals,
            """SELECT parent FROM agd.finite_original INTERSECT SELECT reaction_id FROM ec_specific""",
            """SELECT parent FROM agd.domain_factor EXCEPT SELECT parent FROM agd.finite_domain""",
            """SELECT parent FROM agd.finite_domain EXCEPT SELECT parent FROM agd.finite_inverse""",
            """SELECT a.parent FROM agd.finite_added a JOIN agd.finite_outcome p ON p.id=a.parent
               JOIN agd.finite_outcome c ON c.id=a.child
               WHERE p.partition!=c.partition OR p.strict_structure OR NOT c.strict_structure OR NOT p.children""",
            """SELECT parent,child FROM agd.finite_added
               EXCEPT SELECT parent,child FROM agd.replay_active_instance"""
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R18 ledger: " + query)
    if release in _RELEASES[13:]:
        extra = (" EXCEPT SELECT equation_id,ec FROM agd.direct_label WHERE ready"
                 if release in _RELEASES[14:] else "")
        if release in _RELEASES[15:]:
            extra += " EXCEPT SELECT equation_id,ec FROM agd.broad_label WHERE ready"
        if release in _RELEASES[16:]:
            extra += " EXCEPT SELECT equation_id,ec FROM agd.acid_label WHERE ready"
        if release in _RELEASES[19:]:
            extra += " EXCEPT SELECT equation_id,ec FROM agd.paired_label WHERE ready"
        if release in _RELEASES[20:]:
            extra += " EXCEPT SELECT equation_id,ec FROM agd.alternative_ready"
        extra += newer
        for table, n in (("cross_outcome", 70333), ("cross_bigg_source", 28301), ("cross_drawing", 22),
                         ("cross_unassigned", 162), ("cross_transport", 49), ("cross_parent", 217)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R19 evidence: " + table)
        for query in (
            """SELECT id,handoff,strict_structure FROM agd.finite_outcome
               EXCEPT SELECT id,handoff,strict_structure FROM agd.cross_outcome""",
            """SELECT equation_id,ec FROM agd.cross_transport WHERE decision='registered'
               EXCEPT SELECT equation_id,ec FROM agd.cross_label""",
            """SELECT equation_id,ec FROM agd.cross_label
               EXCEPT SELECT equation_id,ec FROM agd.cross_transport WHERE decision='registered'""",
            """SELECT equation_id,ec FROM agd.cross_label EXCEPT SELECT reaction_id,ec
               FROM annotation_pair WHERE result='transport' AND NOT ez_ready AND strict_structure""",
            """SELECT equation_id,ec FROM agd.cross_prior_annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready""" + withdrawals,
            """SELECT equation_id,ec FROM agd.annotation_lookup WHERE ez_ready
               EXCEPT SELECT equation_id,ec FROM agd.cross_prior_annotation_lookup WHERE ez_ready""" + extra,
            """SELECT a.parent FROM agd.cross_added a JOIN agd.cross_outcome p ON p.id=a.parent
               JOIN agd.cross_outcome c ON c.id=a.child
               WHERE p.partition!=c.partition OR p.strict_structure OR NOT c.strict_structure OR NOT p.children""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R19 ledger: " + query)
    if release in _RELEASES[14:]:
        for table, n in (("direct_outcome", 70333), ("direct_xml", 18497), ("direct_xml_member", 11617)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R20 evidence: " + table)
        for query in (
            """SELECT parent,chemical_key FROM agd.direct_receipt
               EXCEPT SELECT id,chemical_key FROM agd.replay_equation WHERE strict_structure AND NOT ez_ready""",
            """SELECT equation_id,ec FROM agd.direct_label WHERE ready
               EXCEPT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.direct_label WHERE NOT ready
               INTERSECT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id FROM agd.direct_repair INTERSECT SELECT reaction_id FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.direct_label EXCEPT SELECT equation_id,ec
               FROM agd.direct_scope WHERE decision='registered'""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R20 ledger: " + query)
        table = "broad_outcome" if release in _RELEASES[15:] else "direct_outcome"
        if release in _RELEASES[16:]:
            table = "acid_outcome"
        if db.execute(f"""SELECT id,ec,strict_structure,handoff FROM agd.{table}
                EXCEPT SELECT id,verified_scope_ec,strict_structure,eligible
                FROM agd.annotation_inventory LIMIT 1""").fetchone():
            raise ValueError("Changed inventory: " + table)
    if release in _RELEASES[15:]:
        for table, n in (("broad_outcome", 70333), ("broad_gap", 28607), ("broad_inverse", 449)):
            if db.execute(f"SELECT count(*) FROM agd.{table}").fetchone()[0] != n:
                raise ValueError("Incomplete R21 evidence: " + table)
        for query in (
            """SELECT parent,chemical_key FROM agd.broad_receipt
               EXCEPT SELECT id,chemical_key FROM agd.replay_equation WHERE strict_structure AND NOT ez_ready""",
            """SELECT equation_id,ec FROM agd.broad_label WHERE ready
               EXCEPT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.broad_label WHERE NOT ready
               INTERSECT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id FROM agd.broad_repair INTERSECT SELECT reaction_id FROM ec_specific""",
            """SELECT equation_id,ec,ready FROM agd.broad_label EXCEPT SELECT equation_id,ec,
               json_extract(detail,'$.ready') FROM agd.broad_scope WHERE decision='registered'""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R21 ledger: " + query)
    if release in _RELEASES[16:]:
        for query in (
            """SELECT equation_id,ec,ready FROM agd.acid_label
               EXCEPT SELECT equation_id,ec,json_extract(detail,'$.ready') FROM agd.acid_scope
               WHERE decision='registered'""",
            """SELECT equation_id,ec FROM agd.acid_label WHERE ready
               EXCEPT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.acid_label WHERE NOT ready
               INTERSECT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT id FROM agd.acid_equation WHERE flux_id IS NOT NULL OR kind!='derived'
               OR NOT strict_structure OR partition!='metabolic'""",
            """SELECT id FROM agd.acid_equation EXCEPT SELECT child FROM agd.acid_added""",
            """SELECT id FROM agd.annotation_inventory EXCEPT SELECT id FROM agd.acid_outcome""",
            """SELECT mid FROM agd.acid_term EXCEPT SELECT id FROM agd.acid_active_compound""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R22 ledger: " + query)
    if release in _RELEASES[17:]:
        for query in (
            """SELECT parent FROM agd.primary_prior_original EXCEPT SELECT parent FROM agd.primary_review""",
            """SELECT parent FROM agd.primary_review EXCEPT SELECT parent FROM agd.primary_prior_original""",
            """SELECT p.parent,j.key FROM agd.primary_prior_original p,json_each(p.detail,'$.missing') j
               EXCEPT SELECT parent,mid FROM agd.primary_slot""",
            """SELECT parent,mid FROM agd.primary_slot EXCEPT
               SELECT p.parent,j.key FROM agd.primary_prior_original p,json_each(p.detail,'$.missing') j""",
            """SELECT parent FROM agd.primary_review r WHERE (r.decision='complete') !=
               (NOT EXISTS (SELECT 1 FROM agd.primary_slot s WHERE s.parent=r.parent AND s.decision!='verified'))
               OR (r.decision='complete') != (EXISTS (SELECT 1 FROM agd.acid_added a WHERE a.parent=r.parent))""",
            """SELECT parent FROM agd.primary_slot WHERE decision='verified'
               AND (coalesce(json_array_length(detail,'$.evidence'),0)=0 OR EXISTS (
               SELECT 1 FROM json_each(detail,'$.failures') j WHERE json_extract(j.value,'$.audit')='KEGG'
               AND json_extract(j.value,'$.reason') IN ('variable_or_missing_formula','unsupported_repeat')))""",
            """SELECT a.child FROM agd.primary_review r JOIN agd.acid_added a USING(parent)
               WHERE r.decision='complete' EXCEPT SELECT id FROM agd.acid_equation""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R23 review: " + query)
    if release in _RELEASES[18:]:
        for query in (
            """SELECT equation_id,ec,ready FROM agd.clause_grant
               EXCEPT SELECT equation_id,ec,ready FROM agd.acid_label""",
            """SELECT equation_id,ec,accession FROM agd.clause_grant EXCEPT
               SELECT equation_id,ec,accession FROM agd.clause_trial WHERE decision='registered'""",
            """SELECT equation_id,ec FROM agd.clause_grant WHERE ready
               EXCEPT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.clause_grant WHERE NOT ready
               INTERSECT SELECT reaction_id,ec FROM ec_specific""",
            """SELECT equation_id,ec FROM agd.clause_grant WHERE source='KEGG'
               EXCEPT SELECT equation_id,ec FROM agd.clause_kegg WHERE decision='confirmed_hierarchy_member'""",
        ):
            if db.execute(query + " LIMIT 1").fetchone():
                raise ValueError("Inconsistent R24 review: " + query)
    if content_digest(aliases) != _ALIAS_DIGEST:
        raise ValueError("Different R6 EC normalization")
    _compare(db, "annotation_pair", _PAIR.format(prefix="agd."))
    terms, compounds = _projection(release)
    _compare(db, "term", terms)
    _compare(db, "compound", compounds)
    if db.execute("PRAGMA main.foreign_key_check").fetchone() or db.execute("""
        SELECT reaction_id FROM ec_specific EXCEPT SELECT reaction_id FROM term
    """).fetchone():
        raise ValueError("Incomplete R6 EC index")
    return dict(db.execute("SELECT result,count(*) FROM annotation_pair GROUP BY result"))


def build_index(master: Path, frozen: Path, target: Path, *, release=_RELEASE) -> dict:
    """Derive a standalone EC index while retaining the already verified normalizer."""
    master, frozen = (Path(p).resolve(strict=True) for p in (master, frozen))
    target = Path(target).absolute()
    _check_destination(target)
    target.parent.mkdir(exist_ok=True, parents=True)
    digest = file_digest(master)
    with open_coverage(frozen) as baseline:
        aliases = list(baseline.execute(_ALIASES))
    with TemporaryDirectory(dir=target.parent) as tmp:
        staging = Path(tmp) / _INDEX
        with closing(sqlite3.connect(staging, uri=True)) as db:
            db.execute("ATTACH DATABASE ? AS agd", (_immutable(master),))
            db.executescript(_SCHEMA)
            with db:
                db.executemany("INSERT INTO meta VALUES (?,?)", _metadata(digest, release).items())
                db.executemany("INSERT INTO ec_alias VALUES (?,?,?,?)", aliases)
                if release in _RELEASES[10:]:
                    db.execute("INSERT INTO ec_alias " + _SUPPLEMENT)
                db.execute("INSERT INTO annotation_pair " + _PAIR.format(prefix="agd."))
                terms, compounds = _projection(release)
                db.execute("INSERT INTO term " + terms)
                db.execute("INSERT INTO compound " + compounds)
            counts = _verify(db, digest, release)
            ec, n, targets = db.execute("""
                SELECT count(DISTINCT ec),count(*),count(DISTINCT reaction_id) FROM ec_specific
            """).fetchone()
        if file_digest(master) != digest:
            raise ValueError("Master changed during R6 projection")
        _check_destination(target)
        staging.rename(target)
    return dict(agd_sha256=digest, index_sha256=file_digest(target), rows_by_status=counts,
                eligible_ec=ec, eligible_pairs=n, eligible_equations=targets)


@contextmanager
def open_handoff_index(path):
    """Validate a paired annotation release or dispatch to the original v2.7 validator."""
    path = Path(path).resolve(strict=True)
    uri = _immutable(path)
    with closing(sqlite3.connect(uri, uri=True)) as db:
        if db.execute("PRAGMA application_id").fetchone()[0] == _APP_ID:
            master = path.with_name(_MASTER)
            summary = json.loads(path.with_name("summary.json").read_bytes())
            if (path.name != _INDEX or summary.get("release") not in _RELEASES or
                    any(summary["output_sha256"].get(p.name) != file_digest(p) for p in (path, master))):
                raise ValueError("R6 EC index or master disagrees with published release")
            db.execute("ATTACH DATABASE ? AS agd", (_immutable(master),))
            r36 = summary["release"] == _UNLABELLED
            if r36 or db.execute("SELECT 1 FROM agd.sqlite_master WHERE name='unlabelled_route'").fetchone():
                from .agd_references import _R36, check_r36_companions, _check_flux_projection

                if not r36 or summary["output_sha256"][_MASTER] != _R36["master"]:
                    raise ValueError("Unregistered R36 master or release")
                check_r36_companions(master)
                _check_flux_projection(db)
            _verify(db, summary["output_sha256"][_MASTER], summary["release"])
            db.execute("PRAGMA query_only=ON")
            yield db
            return
    with open_coverage(path) as db:
        yield db
