"""Audit both signed sides without assigning substrates, enzyme activity or flux."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import groupby, zip_longest
import json
import sqlite3

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_catalogue import _CURRENCY, _ligand_issue
from .agd_ez_index import _composition, _molecule
from .agd_formula_graph import unresolved_stereo


_SIDES = ("negative", "positive")
_SCHEMA = """
CREATE TABLE expansion_side(
    equation_id TEXT NOT NULL REFERENCES annotation_equation(id),
    side TEXT NOT NULL CHECK(side IN ('negative','positive')),
    status TEXT NOT NULL CHECK(status IN ('materials_ready','missing_structure',
        'unsupported_ligand','no_non_currency','transport')),
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,side)
) WITHOUT ROWID
"""


def _currency(db):
    """An approved ChEBI identifier must have its own validated Rhea graph."""
    refs = defaultdict(set)
    for code in sorted(_CURRENCY):
        accession = "CHEBI:" + code
        row = db.execute("""
            SELECT graph,issue,packet FROM annotation_molecule
            WHERE source='Rhea' AND accession=?
        """, (accession,)).fetchone()
        if not row or not row[0] or row[1]:
            continue
        graph, _, raw = row
        packet = json.loads(raw)
        if packet["id"] != accession or packet["source"] != "Rhea":
            raise ValueError("Inconsistent Rhea currency record: " + accession)
        if packet.get("formula") and packet.get("charge") is not None:
            key = (graph, tuple(sorted(_composition(packet["formula"]).items())), packet["charge"])
            refs[key].add(accession)
    return {key: next(iter(ids)) for key, ids in refs.items() if len(ids) == 1}


def _check(smiles, formula, charge, currency):
    mol, issue = _molecule(smiles)
    if mol is None:
        return issue, None
    if any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return "isotope_map_or_radical", None
    if charge is None or Chem.GetFormalCharge(mol) != charge:
        return "charge_mismatch", None
    # Compare elemental counts separately from the formal charge suffix.
    actual = CalcMolFormula(mol).split("+")[0].split("-")[0]
    elements = _composition(formula)
    if not elements or _composition(actual) != elements:
        return "formula_mismatch", None
    if unresolved_stereo(mol):
        return "unspecified_stereo", None
    key = (Chem.MolToSmiles(mol, isomericSmiles=True), tuple(sorted(elements.items())), charge)
    if key in currency:
        return "", currency[key]
    return _ligand_issue(smiles) or "", None


def _classify(terms, checks, partition):
    """A ready side is conditional on independent direction and target evidence."""
    excluded, ligands, missing = {}, [], {}
    for mid, _, _ in terms:
        reason, currency = checks[mid]
        if reason:
            missing[mid] = reason
        elif currency:
            excluded[mid] = currency
        else:
            ligands.append(mid)
    strict = not any(not s.startswith("unsupported_substrate_") for s in missing.values())
    if partition == "transport":
        status = "transport"
    elif not strict:
        status = "missing_structure"
    elif missing:
        status = "unsupported_ligand"
    elif not ligands:
        status = "no_non_currency"
    else:
        status = "materials_ready"
    return status, dict(terms=terms, strict_structure=strict, ligands=ligands,
                        excluded=excluded, missing=missing, assay_direction=None)


def _entries(db, checks, cohorts, statuses, problems):
    equations = db.execute("""
        SELECT id,partition,terms,strict_structure,ez_ready FROM annotation_equation ORDER BY id
    """)
    rows = db.execute("SELECT equation_id,mid,role,q FROM annotation_term ORDER BY equation_id,slot")
    scoped = {rid for rid, in db.execute("""
        SELECT DISTINCT equation_id FROM annotation_lookup
        WHERE partition='metabolic' AND NOT scope_conflict AND NOT unverified_only
    """)}
    for item, group in zip_longest(equations, groupby(rows, lambda r: r[0])):
        if not item or not group or item[0] != group[0]:
            raise ValueError("Incomplete equation coverage in signed-side audit")
        rid, partition, raw, strict, ready = item
        column = [[m, k, str(q)] for _, m, k, q in group[1]]
        if column != json.loads(raw) or len({(m, k) for m, k, q in column}) != len(column):
            raise ValueError("Changed or repeated signed slots: " + rid)
        sites = {k for m, k, q in column}
        if partition != ("metabolic" if len(sites) == 1 else "transport"):
            raise ValueError("Inconsistent equation partition: " + rid)
        sides = {s: [] for s in _SIDES}
        for mid, role, q in column:
            value = Fraction(q)
            if not value or mid not in checks:
                raise ValueError("Missing metabolite or zero coefficient: " + rid)
            sides["negative" if value < 0 else "positive"].append([mid, role, q])
        if not all(sides.values()):
            raise ValueError("One-sided annotation equation: " + rid)
        complete, prepared = 0, 0
        for side, terms in sides.items():
            status, data = _classify(terms, checks, partition)
            statuses[status] += 1
            problems.update(data["missing"].values())
            complete += data["strict_structure"]
            prepared += status == "materials_ready"
            yield rid, side, status, json.dumps(data, sort_keys=True, separators=(",", ":"))
        for label in [partition] + (["verified_scope"] if rid in scoped else []):
            cohorts[label].update(equations=1, fully_strict=bool(strict), both_materials=prepared == 2,
                                  only_one_materials=prepared == 1, neither_materials=prepared == 0,
                                  one_side_strict=complete == 1, full_not_ready=not ready,
                                  full_not_ready_one_side_materials=not ready and prepared == 1,
                                  full_not_ready_any_side_materials=not ready and prepared > 0)


def build_sides(db: sqlite3.Connection) -> dict:
    """Add a read-only evidence layer to the caller's staged database transaction."""
    currency = _currency(db)
    # The proton-motive-force placeholder can be drawn as H+; never exclude it as H+.
    special = {mid for mid, in db.execute("""
        SELECT DISTINCT m.id FROM metabolite m,
        json_each(m.annotations,'$.cross_references."metanetx.chemical"') x WHERE x.value='MNXM01'
    """)}
    checks = {}
    with rdBase.BlockLogs():
        for mid, graph, f, z in db.execute("SELECT id,smiles,formula,charge FROM annotation_compound"):
            checks[mid] = ("proton_motive_force", None) if mid in special else _check(graph, f, z, currency)
    cohorts, statuses, problems = defaultdict(Counter), Counter(), Counter()
    db.execute("SAVEPOINT side_audit")
    try:
        db.execute(_SCHEMA)
        db.executemany("INSERT INTO expansion_side VALUES(?,?,?,?)",
                       _entries(db, checks, cohorts, statuses, problems))
        rows, n = db.execute("SELECT count(*),count(DISTINCT equation_id) FROM expansion_side").fetchone()
        if rows != 2 * n or n != db.execute("SELECT count(*) FROM annotation_equation").fetchone()[0]:
            raise ValueError("Incomplete signed-side ledger")
    except BaseException:
        db.execute("ROLLBACK TO side_audit")
        raise
    finally:
        db.execute("RELEASE side_audit")
    return dict(equations=n, rows=rows, status=dict(statuses), unresolved_slots=dict(problems),
                currency_graphs=len(currency), **{s: dict(v) for s, v in cohorts.items()})


def get_sides(db: sqlite3.Connection, equation_id: str) -> list[dict]:
    """Return the original negative and positive columns, not a direction decision."""
    result = []
    tables = ("broad_active_side", "direct_active_side", "finite_active_side",
              "domain_active_side", "boundary_active_side")
    table = next((t for t in tables if db.execute(
        "SELECT 1 FROM sqlite_master WHERE name=?", (t,)).fetchone()), "expansion_side")
    compounds = "finite_compound" if table in tables[:3] else "annotation_compound"
    repairs = "broad_active_repair" if table == "broad_active_side" else "direct_repair"
    changes = dict(db.execute(f"SELECT mid,graph FROM {repairs} WHERE equation_id=?", (equation_id,))
                   ) if table in tables[:2] else {}
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='acid_active_side'").fetchone():
        table, compounds = "acid_active_side", "acid_active_compound"
    for side, status, raw in db.execute(f"""
        SELECT side,status,detail FROM {table} WHERE equation_id=? ORDER BY side
    """, (equation_id,)):
        detail = json.loads(raw)
        detail["graphs"] = {mid: changes.get(mid) or db.execute(f"SELECT smiles FROM {compounds} WHERE id=?",
                                            (mid,)).fetchone()[0] for mid in detail["ligands"]}
        result.append(dict(equation_id=equation_id, side=side, status=status, detail=detail))
    if not result:
        raise KeyError(equation_id)
    if len(result) != 2:
        raise ValueError("Incomplete signed-side ledger: " + equation_id)
    return result
