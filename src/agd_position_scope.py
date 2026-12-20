"""Detect cargo conflicts with a single explicit sugar transport clause."""
from collections import Counter, defaultdict
import json
import re

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read
from .agd_position_transport import _legacy_decision
from .agd_ionic_sites import _validated
from .agd_reconcile_ec import _notes
from .agd_union_prepare import dump
from .agd_variant_cofactors import _clauses


_CLAUSE = re.compile(r"([DL]-[a-z]+ose)\(out\) \+ ATP \+ H2O = \1\(in\) \+ ADP \+ phosphate \+ H\(\+\)")


def _references(root, db):
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    clauses = _clauses(text)
    notes = dict(_notes(text))
    records = defaultdict(list)
    for accession, packet in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND json_extract(packet,'$.status')='Approved' ORDER BY 1"""):
        row = json.loads(packet)
        if not _CLAUSE.fullmatch(row["equation"]):
            continue
        moved = [(m, k, q) for m, k, q in row["terms"] if k != "unassigned"]
        if len(moved) != 2:
            continue
        cid = moved[0][0]
        if sorted(moved) != [(cid, "In", "1"), (cid, "Out", "-1")]:
            continue
        other = db.execute("SELECT packet FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                           (cid,)).fetchone()
        if not other:
            continue
        data = json.loads(other[0])
        mol = _validated((data.get("smiles"), data.get("formula"), data.get("charge")), False)
        if not mol or not data.get("inchikey") or Chem.MolToInchiKey(mol) != data["inchikey"]:
            continue
        for ec in row.get("classification", ()):
            if (ec in row["ec"] and clauses.get(ec) == {row["equation"]}
                    and not row.get("projection") and not row.get("replacements")):
                records[ec].append(dict(rhea=accession, chebi=cid, clause=row["equation"],
                                        comments=notes.get(ec, ""),
                                        formula=data["formula"], graph=data["smiles"], charge=int(data["charge"]), key=data["inchikey"]))
    return {ec: rows for ec, rows in records.items() if len({v["formula"] for v in rows}) == 1}


def _single_scope(reference):
    cargo = _CLAUSE.fullmatch(reference["clause"])[1]
    notes = reference["comments"]
    return bool(re.search(r"\b(?:uptake|import) of " + re.escape(cargo) + r"\b", notes, re.I)
                and not re.search(r"oligosaccharide|also |other | and [DL]-|several |various ", notes, re.I))


def audit(root, db):
    with rdBase.BlockLogs():
        refs = _references(root, db)
    graphs = {m: (g, f, z) for m, f, z, g in db.execute("SELECT id,formula,charge,smiles FROM annotation_compound")}
    for records in refs.values():
        for ref in records:
            graphs[ref["chebi"]] = ref["graph"], ref["formula"], ref["charge"]
    db.execute("""CREATE TABLE position_scope(equation_id TEXT REFERENCES annotation_equation,ec TEXT,
        decision TEXT NOT NULL,withheld INTEGER NOT NULL CHECK(withheld IN (0,1)),detail TEXT NOT NULL,
        PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""")
    counts, removed = Counter(), Counter()
    evidence = defaultdict(list)
    for rid, ec, tag, source in db.execute("""SELECT equation_id,ec,normalization,source_id
            FROM annotation_ec WHERE ec LIKE '7.%' ORDER BY 1,2,3,4"""):
        evidence[rid, ec].append((tag, source))

    def only_transfer(rid, ec, path=()):
        links = evidence.get((rid, ec))
        return bool(links and rid not in path and all(tag == "transferred" or
                    (tag == "inherited" and only_transfer(parent, ec, path + (rid,))) for tag, parent in links))

    with rdBase.BlockLogs():
        for rid, ec, strict, raw in db.execute("""SELECT equation_id,ec,strict_structure,terms FROM annotation_lookup
                WHERE partition='transport' AND NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
            if ec not in refs:
                continue
            detail = {}
            decision = _legacy_decision(strict, json.loads(raw), {v["chebi"] for v in refs[ec]}, graphs, detail)
            relevant = all(_single_scope(v) for v in refs[ec])
            detail["only_transfer"] = only_transfer(rid, ec)
            withheld = relevant and detail["only_transfer"] and decision in {
                "concrete_element_conflict", "concrete_sugar_conflict", "missing_nonproton_side"}
            db.execute("INSERT INTO position_scope VALUES(?,?,?,?,?)",
                       (rid, ec, decision, int(withheld), dump(dict(proof=detail, sources=refs[ec],
                                                                   explicit_scope=relevant))))
            counts[decision] += 1
            if withheld:
                removed[ec] += 1
    return dict(references=refs, decisions=dict(counts), withheld=dict(removed))
