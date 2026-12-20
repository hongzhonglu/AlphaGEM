"""Reconcile primary compound drawings by original equation and original slot."""
from collections import Counter, defaultdict
import json
import re

from rdkit import rdBase

from . import agd_primary_chebi, agd_primary_kegg, agd_primary_other, agd_primary_sabio, agd_primary_vmh
from .agd_acid_register import _ion
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE primary_prior_original AS SELECT * FROM acid_original
       WHERE decision='missing_primary_graph'""",
    """CREATE TABLE primary_prior_outcome AS SELECT * FROM acid_outcome
       WHERE id IN (SELECT parent FROM primary_prior_original)""",
    """CREATE TABLE primary_slot(parent TEXT REFERENCES acid_original,mid TEXT NOT NULL,
       decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(parent,mid)) WITHOUT ROWID""",
    """CREATE TABLE primary_review(parent TEXT PRIMARY KEY REFERENCES acid_original,
       decision TEXT NOT NULL CHECK(decision IN ('complete','incomplete')),
       detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
)


def _blocker(failures):
    """A publisher's own polymer or contradiction outranks a cross-reference."""
    for f in failures:
        if f["audit"] == "KEGG" and f["reason"] in {"variable_or_missing_formula", "unsupported_repeat"}:
            return "variable_structure"
        if f["audit"] == "ChEBI" and f["preferred"].startswith("chebi:"):
            data = f["chebi"].get(f["preferred"].upper(), {})
            if re.search(r"\)[nm]", data.get("generalized_empirical_formula") or ""):
                return "variable_structure"
        if f["audit"] == "VMH" and f["reason"] in {
                "unexplained_alkene_geometry", "name_structure_conflict", "inconsistent_inchi_and_model_form"}:
            return f["reason"]


def _merge(needed, receipts):
    """No evidence transfer by common graph, alias, normalized id or full key."""
    positive = defaultdict(dict)
    negative = defaultdict(list)
    sources = {}
    for name, (hits, stats) in receipts.items():
        failures = {}
        for issue in stats["failures"]:
            address = issue["parent"], issue["mid"]
            if address in failures or address in hits or not issue.get("reason"):
                raise ValueError("Conflicting decisions from " + name)
            failures[address] = issue
            negative[address].append(dict(issue, audit=name))
        reviewed = hits.keys() | failures.keys()
        if (len(reviewed) != stats["reviewed"] or len(hits) != stats["confirmed_slots"]
                or reviewed - needed or name == "ChEBI" and reviewed != needed):
            raise ValueError("Incomplete or foreign slots from " + name)
        sources[name] = {k: v for k, v in stats.items() if k not in ("failures", "inputs")}
        for address, entries in hits.items():
            if not entries:
                raise ValueError("Empty evidence")
            for e in entries:
                key = e["source"], e["accession"], e["form"]
                if positive[address].setdefault(key, e) != e:
                    raise ValueError("Conflicting issuer evidence")
    if positive.keys() | negative.keys() != needed:
        raise ValueError("Missing slot decision")
    result = {}
    for key in sorted(needed):
        failures = negative[key]
        evidence = [e for _, e in sorted(positive[key].items())]
        # A polymer illustration can be identical to a fixed molecule elsewhere.
        state = _blocker(failures) or ("verified" if evidence else "missing_primary_graph")
        result[key] = state, dict(evidence=evidence, failures=failures)
    return result, sources


def _apply(db, rows, decisions):
    counts, authority, mids, recovered = Counter(), Counter(), set(), set()
    for parent, info in rows.items():
        missing = info["missing"]
        if not missing or not info["proofs"] or not info["chemical_key"] or not info["source_chemical_key"]:
            raise ValueError("Missing original equation: " + parent)
        slots = {t["mid"]: t for t in info["ledger"]["slots"]}
        remaining, found = {}, {}
        for mid in sorted(missing):
            state, decision = decisions[parent, mid]
            proof = info["proofs"][mid]
            row = slots[mid]
            if proof["source_id"] != row["source_id"] or proof["evidence"]:
                raise ValueError("Changed or occupied slot: " + parent)
            detail = dict(decision, preferred=row["preferred"], source_id=row["source_id"],
                          original=proof["original"], prior=missing[mid])
            if state == "verified":
                proof["evidence"] = decision["evidence"]
                spec = db.execute("SELECT name,formula,charge,smiles FROM finite_compound WHERE id=?",
                                  (mid,)).fetchone()
                _ion(spec, proof)
                recovered.add(mid)
                found[mid] = sorted({e["source"] for e in proof["evidence"]})
                authority["+".join(found[mid])] += 1
            else:
                remaining[mid] = state
            mids.add(mid)
            counts[state] += 1
            db.execute("INSERT INTO primary_slot VALUES(?,?,?,?)", (parent, mid, state, dump(detail)))
        complete = not remaining
        db.execute("INSERT INTO primary_review VALUES(?,?,?)", (
            parent, "complete" if complete else "incomplete",
            dump(dict(confirmed=found, remaining=remaining, source=info["source"], accession=info["accession"]))))
        if complete:
            receipts = [item["evidence"] for item in info["proofs"].values()]
            if not all(receipts):
                raise ValueError("Uncovered original slot")
            observed = [any(e["form"] == "ion" for e in entries) for entries in receipts]
            info.update(missing={}, ionic_graphs_published=all(observed),
                        evidence_basis="published_ion" if all(observed) else
                        "mixed_acid_and_ion" if any(observed) else "published_acid_reversible_projection")
            db.execute("""UPDATE acid_original SET detail=?,decision='verified_normalization'
                        WHERE parent=? AND decision='missing_primary_graph'""", (dump(info), parent))
    return dict(parents=len(rows), slots=sum(counts.values()), decisions=dict(counts),
                compounds=len(mids), confirmed_compounds=len(recovered), issuers=dict(authority),
                reviews=dict(db.execute("SELECT decision,count(*) FROM primary_review GROUP BY 1")))


def audit(root, db):
    rows = {p: json.loads(raw) for p, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent""")}
    needed = {(p, m) for p, info in rows.items() for m in info["missing"]}
    receipts = {name: module.collect(root, db) for name, module in (
        ("ChEBI", agd_primary_chebi), ("KEGG", agd_primary_kegg), ("archive", agd_primary_other),
        ("SABIO-RK", agd_primary_sabio), ("VMH", agd_primary_vmh))}
    decisions, sources = _merge(needed, receipts)
    db.execute("SAVEPOINT primary_drawings")
    try:
        for sql in _SCHEMA:
            db.execute(sql)
        with rdBase.BlockLogs():
            return dict(_apply(db, rows, decisions), sources=sources)
    except BaseException:
        db.execute("ROLLBACK TO primary_drawings")
        raise
    finally:
        db.execute("RELEASE primary_drawings")


def validate_export(db, stage):
    """Diff against frozen R22; only fully supported parents may change."""
    from .agd_annotation_union import _table

    approved = "SELECT parent FROM primary_review WHERE decision='complete'"
    for name, key in (("original", "parent"), ("outcome", "id")):
        previous = f"previous.acid_{name}"
        archive = f"primary_prior_{name}"
        saved = f"SELECT * FROM {archive}"
        old = (f"SELECT * FROM {previous} WHERE {key} IN (SELECT parent FROM previous.acid_original "
               "WHERE decision='missing_primary_graph')")
        unchanged = f"SELECT * FROM {previous} WHERE {key} NOT IN ({approved})"
        for left, right in ((saved, old), (old, saved), (unchanged, f"SELECT * FROM main.acid_{name}")):
            if db.execute(f"{left} EXCEPT {right} LIMIT 1").fetchone():
                raise ValueError("Altered parent evidence: " + name)
    for query in (
        """SELECT parent,ordinal,source,accession,source_chemical_key,chemical_key,child
           FROM primary_prior_original EXCEPT SELECT parent,ordinal,source,accession,source_chemical_key,
           chemical_key,child FROM main.acid_original""",
        """SELECT parent FROM primary_review WHERE decision='complete'
           EXCEPT SELECT parent FROM main.acid_added WHERE relation='r23_ionic_normalization'""",
        """SELECT parent FROM main.acid_added EXCEPT SELECT parent FROM previous.acid_added
           EXCEPT SELECT parent FROM primary_review WHERE decision='complete'""",
        """SELECT id FROM main.acid_equation EXCEPT SELECT id FROM previous.acid_equation
           EXCEPT SELECT a.child FROM main.acid_added a JOIN primary_review USING(parent)
           WHERE decision='complete'""",
        """SELECT id,name,kind,partition,strict_structure,ec,handoff FROM previous.acid_outcome
           EXCEPT SELECT id,name,kind,partition,strict_structure,ec,handoff FROM main.acid_outcome""",
        """SELECT id FROM main.acid_compound EXCEPT SELECT mid FROM main.acid_term""",
        """SELECT equation_id,ec FROM main.acid_scope WHERE decision='registered'
           EXCEPT SELECT equation_id,ec FROM main.acid_label""",
        """SELECT s.parent FROM primary_slot s JOIN main.acid_original a USING(parent)
           WHERE a.decision='verified_normalization' AND (s.decision!='verified'
           OR json_extract(a.detail,'$.proofs.'||s.mid||'.evidence') IS NOT json_extract(s.detail,'$.evidence'))""",
    ):
        if db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R23 evidence mismatch: " + query)
    for table in ("prior_original", "prior_outcome", "slot", "review"):
        _table(db, stage / ("primary_" + table + ".csv"), f"SELECT * FROM primary_{table} ORDER BY 1,2")
    _table(db, stage / "primary_recovered.csv", """
        SELECT a.parent,p.name,p.ec AS parent_ec,a.child,c.ec AS child_ec,c.handoff,
               r.detail AS sources,g.decision AS ec_decision,g.detail AS scope
        FROM primary_review r JOIN acid_added a USING(parent) JOIN acid_outcome p ON p.id=a.parent
        JOIN acid_outcome c ON c.id=a.child JOIN acid_gap g ON g.equation_id=a.child
        WHERE r.decision='complete' ORDER BY a.parent""")
    return {name: db.execute(f"SELECT (SELECT count(*) FROM main.acid_{name})-"
                             f"(SELECT count(*) FROM previous.acid_{name})").fetchone()[0]
            for name in ("added", "equation", "compound", "scope", "label", "term", "gap")}
