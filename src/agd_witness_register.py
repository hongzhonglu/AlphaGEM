"""Resolve publisher-supported full columns and current EC class membership."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from .agd_expand_sides import _check, _classify, _currency
from .agd_expand_stereo import refines
from .agd_expand_witness import _strict
from .agd_ionic_assignments import _signature
from .agd_ionic_sites import _validated
from .agd_reconcile_columns import SourceColumns
from .agd_replay_ec import _ENZYME, _PINS, _clauses, _definitions, _eligibility, _notes, _read, _scope_check
from .agd_union_prepare import dump
from .agd_variant_space import assign, sites


class WitnessCatalogue(SourceColumns):
    prefix = "V15"


_SCHEMA = """
CREATE TABLE witness_registration(parent TEXT,ordinal INTEGER,child TEXT REFERENCES annotation_equation,
    decision TEXT NOT NULL,source TEXT,accession TEXT,substitutions TEXT NOT NULL,detail TEXT NOT NULL,
    PRIMARY KEY(parent,ordinal), UNIQUE(source,accession),
    FOREIGN KEY(parent,ordinal) REFERENCES replay_trial,
    FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID;
CREATE TABLE witness_ec(equation_id TEXT REFERENCES annotation_equation,ec TEXT,decision TEXT NOT NULL,
    detail TEXT NOT NULL,PRIMARY KEY(equation_id,ec)) WITHOUT ROWID;
"""


def _member(db, terms, specs, column, changes):
    """Exactly one open centre on the reference; no changes to fixed molecules or stoichiometry."""
    if len(changes) != 1:
        return None
    m, = changes
    _, f, z, old = specs[m]
    if not refines(old, changes[m]) or old == changes[m]:
        return None
    before, after, varied = [], [], []
    for cid, k, q in terms:
        if int(k):
            return None
        row = db.execute("""SELECT graph,issue,packet FROM annotation_molecule
            WHERE source='Rhea' AND accession=?""", (cid,)).fetchone()
        if not row:
            return None
        graph, issue, raw = row
        item = json.loads(raw)
        if item["source"] != "Rhea" or item["id"] != cid:
            return None
        if issue:
            if (issue != "graph_formula_charge_or_stereo" or
                    (item["formula"], int(item["charge"])) != (f, z)):
                return None
            mol = _validated((item["smiles"], f, z), False)
            if not mol or Chem.MolToInchiKey(mol) != item.get("inchikey") or Chem.MolToSmiles(mol) != old:
                return None
            # Non-bridging phosphate O-/=O resonance is not an additional chiral centre.
            axes, issues = sites(old)
            if (issues or len(axes) != 1 or axes[0][0] != "atom"
                    or Chem.MolFromSmiles(old).GetAtomWithIdx(axes[0][1]).GetAtomicNum() != 6
                    or changes[m] not in {assign(specs[m], axes, i)[0] for i in (0, 1)}):
                return None
            graph = old
            varied.append(cid)
        elif (not item.get("inchikey") or
              _strict(item["smiles"], item["formula"], item["charge"], item["inchikey"]) != graph):
            return None
        if not graph:
            return None
        before.append([cid, int(k), q, graph])
        after.append([cid, int(k), q, changes[m] if issue else graph])
    parent = [[mid, k, q, specs[mid][-1]] for mid, k, q, g in column]
    if (len(varied) != 1 or not _signature(before) or _signature(before) != _signature(parent)
            or not _signature(after) or _signature(after) != _signature(column)):
        return None
    return dict(reference=varied[0], mid=m, original=old, member=changes[m])


def _sides(db, rid, resolved, catalogue, currency):
    sides = {"positive": [], "negative": []}
    checks = {}
    for m, k, q in resolved:
        _, formula, z, graph = catalogue.compounds[m]
        checks[m] = _check(graph, formula, z, currency)
        sides["positive" if q > 0 else "negative"].append([m, k, str(q)])
    for sign, terms in sides.items():
        status, data = _classify(terms, checks, "metabolic")
        if not data["strict_structure"] or status != "materials_ready":
            raise ValueError("Incomplete new signed side: " + rid)
        db.execute("INSERT INTO expansion_side VALUES(?,?,?,?)", (rid, sign, status, dump(data)))

def register(root, db):
    db.executescript(_SCHEMA)
    history, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_history'").fetchone()
    if history.count("'r12_transport_member'") != 1:
        raise ValueError("Unexpected history view")
    db.execute("DROP VIEW annotation_history")
    db.execute(history.replace("'r12_transport_member'", "'r12_transport_member','r15_member'"))
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    sources = defaultdict(list)
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source WHERE source='Rhea'
            AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        data = json.loads(raw)
        for ec in data["ec"]:
            sources[ec].append((code, data))
    counts, labels = Counter(), Counter()
    with rdBase.BlockLogs():
        currency = _currency(db)
        catalogue = WitnessCatalogue(db, dict(db.execute("SELECT mid,mode FROM variant_axis")))
        for p, i, changes, raw in db.execute("""SELECT parent,ordinal,substitutions,detail
                FROM witness_molecule_trial WHERE decision='verified' ORDER BY parent,ordinal"""):
            detail = json.loads(raw)
            column, substitutions = detail["terms"], json.loads(changes)
            source, code = detail["source"], detail["accession"]
            original, = db.execute("""SELECT packet FROM annotation_source WHERE source=? AND accession=?""",
                                   (source, code)).fetchone()
            packet = json.loads(original)
            if (source != "MetaCyc" or packet.get("selected") != "history" or packet["id"] != code
                    or _signature(column)[1] != detail["chemical_key"] or any(k for m, k, q, g in column)):
                raise ValueError("Different primary equation: " + p)
            resolved = [(catalogue._member(m, g) if m in substitutions else m, k, Fraction(q))
                        for m, k, q, g in column]
            reason, rid, equivalence = catalogue._resolve(resolved, False, source + ":" + code)
            counts[reason] += 1
            proof = dict(original=detail, equivalence=equivalence)
            db.execute("INSERT INTO witness_registration VALUES(?,?,?,?,?,?,?,?)",
                       (p, i, rid, reason, source, code, changes, dump(proof)))
            if reason != "new_instance":
                continue
            _sides(db, rid, resolved, catalogue, currency)
            prior = set(db.execute("SELECT ec FROM annotation_lookup WHERE equation_id=? AND NOT scope_conflict "
                                   "AND NOT unverified_only", (p,)))
            for ec in sorted(set(packet["ec"])):
                support = []
                if (ec,) in prior and ec in packet.get("ec_evidence", {}).get("history", ()):
                    for rhea, reference in sources[ec]:
                        if (_eligibility("Rhea", rhea, reference, ec, definitions, {}, {})
                                or _scope_check("Rhea", reference, ec, clauses, notes, {})):
                            continue
                        match = _member(db, reference["terms"], catalogue.compounds, column, substitutions)
                        if match:
                            support.append(dict(rhea=rhea, clause=reference["equation"], **match))
                status = "r15_member" if len(support) == 1 else "no_unique_current_class"
                labels[status] += 1
                db.execute("INSERT INTO witness_ec VALUES(?,?,?,?)",
                           (rid, ec, status, dump(dict(parent=p, accession=code, support=support))))
                if status == "r15_member":
                    db.execute("INSERT INTO annotation_ec VALUES(?,?,?,?,?,?)",
                               (rid, ec, status, source + ":" + code, ec, "current"))
    return dict(registration=dict(counts), ec=dict(labels), enzyme_sha256=_PINS["enzyme.dat"])
