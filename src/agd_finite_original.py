"""Display verified original graphs at their published charge without duplicating ion-form handoffs."""
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_expand_sides import _check, _classify, _currency
from .agd_expand_witness import _strict
from .agd_formula_join import balance
from .agd_ionic_assignments import _signature
from .agd_union_prepare import dump


def _project(db):
    for view in ("annotation_lookup", "replay_equation"):
        sql, = db.execute("SELECT sql FROM sqlite_master WHERE type='view' AND name=?", (view,)).fetchone()
        prefix = "CREATE VIEW " + view + " AS"
        if not sql.startswith(prefix):
            raise ValueError("Unrecognized source projection")
        db.execute("DROP VIEW " + view)
        db.execute(sql.replace(prefix, "CREATE VIEW finite_prior_" + view + " AS", 1))
    db.execute("""CREATE VIEW replay_equation AS
        SELECT e.id,e.name,e.partition,e.kind,e.terms,
          (o.parent IS NOT NULL OR e.strict_structure) AS strict_structure,e.ez_ready,e.flux_id,
          coalesce(o.chemical_key,e.chemical_key) AS chemical_key
        FROM finite_prior_replay_equation e LEFT JOIN finite_original o ON e.id=o.parent""")
    db.execute("""CREATE VIEW annotation_lookup AS
        SELECT a.ec,a.equation_id,a.name,a.partition,a.kind,
          (o.parent IS NOT NULL OR a.strict_structure) AS strict_structure,a.ez_ready,a.flux_id,a.terms,
          a.evidence,a.inherited_only,a.unverified_only,a.scope_conflict
        FROM finite_prior_annotation_lookup a LEFT JOIN finite_original o ON a.equation_id=o.parent""")
    db.execute("""CREATE VIEW finite_compound AS
        SELECT c.id,c.name,c.formula,c.charge,coalesce(m.graph,c.smiles) AS smiles
        FROM witness_compound c LEFT JOIN finite_repair m ON c.id=m.mid""")
    db.execute("""CREATE VIEW finite_active_side AS SELECT s.* FROM domain_active_side s
        WHERE NOT EXISTS(SELECT 1 FROM finite_original o WHERE o.parent=s.equation_id)
        UNION ALL SELECT * FROM finite_side""")


def _proof(db, rid, proof, edits, currency):
    terms = []
    sides, checks = {"negative": [], "positive": []}, {}
    ledger = []
    used = set()
    for m, site, q, formula, z, original in db.execute("""
            SELECT t.mid,t.role,t.q,c.formula,c.charge,c.smiles FROM annotation_term t
            JOIN witness_compound c ON t.mid=c.id WHERE t.equation_id=? ORDER BY t.slot""", (rid,)):
        graph = edits.get(m, original)
        if m in edits:
            if original or db.execute("SELECT 1 FROM annotation_term WHERE mid=? AND equation_id!=?",
                                      (m, rid)).fetchone():
                raise ValueError("Would change another original molecule: " + m)
            used.add(m)
        if _strict(graph, formula, z) != graph or not graph:
            raise ValueError("Non-strict molecular repair: " + m)
        checks[m] = _check(graph, formula, z, currency)
        sides["negative" if Fraction(q) < 0 else "positive"].append([m, site, q])
        ledger.append((formula, z, Fraction(q)))
        terms.append([m, site, q, graph])
    key = proof["chemical_key"]
    if (not edits or used != edits.keys() or terms != proof["terms"] or balance(ledger)
            or not _signature(terms) or _signature(terms)[1] != key or proof["partition"] != "metabolic"
            or db.execute("SELECT 1 FROM replay_equation WHERE strict_structure AND chemical_key=?",
                          (key,)).fetchone()):
        raise ValueError("Inconsistent or repeated original column: " + rid)
    source, = proof["originals"]
    equivalents = {}
    for item in source["ionic_forms"]:
        if not item["originals"]:
            continue  # Historical mapping only; no independent original for this form.
        target = item["target"]
        row = db.execute("""SELECT chemical_key,detail FROM replay_equation e JOIN original_outcome u
            ON e.id=u.id WHERE e.id=? AND e.strict_structure AND e.partition='metabolic'""", (target,)).fetchone()
        if not row or row[0] != item["chemical_key"] or not item["ledger"]["slots"]:
            raise ValueError("Unverified ion-form evidence: " + target)
        equivalents[target] = json.loads(row[1])["handoff_ec"]
    if not equivalents:
        raise ValueError("Missing ionic comparisons: " + rid)
    labels = {ec for ec, in db.execute("""SELECT ec FROM annotation_lookup WHERE equation_id=?
              AND NOT scope_conflict AND NOT unverified_only""", (rid,))}
    represented = {ec: sorted(t for t, pairs in equivalents.items() if ec in pairs) for ec in sorted(labels)}
    info = dict(verified_source=[source["source"], source["accession"]], equivalents=equivalents,
                represented=represented, changed=sorted(used))
    db.execute("INSERT INTO finite_original VALUES(?,?,?)", (rid, key, dump(info)))
    db.executemany("INSERT INTO finite_repair VALUES(?,?,?)", ((m, rid, g) for m, g in edits.items()))
    for side, rows in sides.items():
        status, detail = _classify(rows, checks, "metabolic")
        if not detail["strict_structure"]:
            raise ValueError("Incomplete side: " + rid)
        db.execute("INSERT INTO finite_side VALUES(?,?,?,?)", (rid, side, status, dump(detail)))

def audit(db):
    db.execute("""CREATE TABLE finite_original(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
        chemical_key TEXT NOT NULL UNIQUE,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.execute("""CREATE TABLE finite_repair(mid TEXT PRIMARY KEY REFERENCES annotation_compound,
        parent TEXT NOT NULL REFERENCES finite_original,graph TEXT NOT NULL CHECK(graph!='')) WITHOUT ROWID""")
    db.execute("""CREATE TABLE finite_side(equation_id TEXT REFERENCES finite_original,side TEXT,
        status TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,side)) WITHOUT ROWID""")
    with rdBase.BlockLogs():
        currency = _currency(db)
        for p, subs, raw in db.execute("""SELECT parent,substitutions,detail FROM finite_missing_trial
                WHERE decision='verified_original' ORDER BY parent"""):
            _proof(db, p, json.loads(raw), json.loads(subs), currency)
    _project(db)
    return {p: json.loads(raw) for p, raw in db.execute("SELECT parent,detail FROM finite_original")}


def source_recovery(db, source, accession):
    """A verified original maps to its parent; never attribute all child ECs to the accession."""
    cross = db.execute("SELECT 1 FROM sqlite_master WHERE name='cross_recovery' AND type='view'").fetchone()
    trials = "cross_recovery" if cross else "finite_missing_trial"
    links = "replay_active_instance" if cross else "finite_added"
    rows = list(db.execute(f"""SELECT t.parent,t.child,t.decision,t.substitutions,t.detail
        FROM annotation_origin a JOIN {trials} t ON a.prior_id=t.parent
        JOIN json_each(t.detail,'$.parent_originals') j
        WHERE a.source=? AND a.accession=? AND t.decision IN ('registered','verified_original')
        AND json_extract(j.value,'$.decision')='verified_column'
        AND json_extract(j.value,'$.packet.source')=a.source
        AND json_extract(j.value,'$.accession')=a.accession
        AND json_extract(j.value,'$.packet.id')=a.accession""", (source, accession)))
    if not rows:
        return None
    if len(rows) != 1:
        raise ValueError("Ambiguous original accession: " + accession)
    p, child, state, subs, raw = rows[0]
    proof = json.loads(raw)
    key = db.execute("""SELECT chemical_key FROM replay_equation WHERE id=? AND strict_structure""",
                     (child or p,)).fetchone()
    if not key or key[0] != proof["chemical_key"]:
        raise ValueError("Original signature changed: " + p)
    if child and not db.execute(f"""SELECT 1 FROM {links} WHERE parent=? AND child=?
                AND relation IN ('r18_missing_form','r19_bigg')""", (p, child)).fetchone():
        raise ValueError("Missing registration for original: " + p)
    return dict(parent=p, child=child, decision=state, substitutions=json.loads(subs),
                chemical_key=key[0], terms=proof["terms"])
