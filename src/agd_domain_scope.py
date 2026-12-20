"""R16: audit only pre-existing EC labels on verified terminal drawings.

The chemical exception never licenses alternate substrates.  Every accepted
pair needs a full, independently classified Rhea column and a checked current
ENZYME clause or a verbatim alternative in its own comment.  This audit does
not propagate ECs, authorize a flux or assign a gene.
"""

from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from .agd_domain_terminals import _classify
from .agd_expand_stereo import checked
from .agd_formula_join import signature
from .agd_ionic_sites import _validated
from .agd_reconcile_inorganic import _original
from .agd_replay_ec import (
    _ENZYME, _PINS, _clauses, _definitions, _eligibility, _notes, _read, _scope_check,
)
from .agd_union_catalogue import _encode_key
from .agd_union_mnx import (
    _AUDIT_FILE, _AUDIT_SHA, _CHEBI, _CHEBI_SHA, _check, _chebi, _rhea_compound, _rhea_record,
)
from .agd_union_prepare import dump


_SCHEMA = """CREATE TABLE domain_pair(
    equation_id TEXT REFERENCES annotation_equation, ec TEXT,
    decision TEXT NOT NULL, ready INTEGER NOT NULL CHECK(ready IN (0,1)),
    detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(equation_id,ec),
    CHECK(ready=(decision IN ('main_clause','alternate_explicit')))) WITHOUT ROWID"""
_PASSED = {"main_clause", "alternate_explicit"}
_INPUTS = {_ENZYME: _PINS["enzyme.dat"], _AUDIT_FILE: _AUDIT_SHA, _CHEBI: _CHEBI_SHA}


def _identity(record, old_graph, issue, verified):
    """Revalidate every original ChEBI drawing, including its full key."""
    f, z = record["formula"], record["charge"]
    if issue not in ("", "graph_formula_charge_or_stereo"):
        return issue, None
    mol = _validated((record["smiles"], f, z), False)
    if (not mol or not record["inchikey"] or Chem.MolToInchiKey(mol) != record["inchikey"]):
        return "invalid_publisher_identity", None
    graph = Chem.MolToSmiles(mol)
    if issue:
        if graph not in verified or _classify(graph, f, z)[0] != "verified":
            return "unconfirmed_exception", None
    elif graph != old_graph or checked(graph, f, z) != graph:
        return "changed_publisher_graph", None
    return "terminal" if issue else "strict", (graph, f, z)


def _sources(root, db, labels):
    """Read the pinned master ledger and OWL; ignore database links as evidence."""
    rows, participants = {}, {}
    with _check(root / _AUDIT_FILE, _AUDIT_SHA).open() as stream:
        for line in stream:
            row = json.loads(line)
            if not labels.intersection(row["ec"]):
                continue
            code = row["master_id"]
            stored, = db.execute("""SELECT packet FROM annotation_source
                WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
            record = json.loads(stored)
            if code in rows or _rhea_record(row, record["raw_refs"]) != record:
                raise ValueError("Changed Rhea primary: " + code)
            rows[code] = record
            for p in row["participants"]:
                participants.setdefault(p["accession"], p)
    registry = {r[1]: r for r in _chebi(_check(root / _CHEBI, _CHEBI_SHA))
                if r[1] in participants}
    verified = {g for g, in db.execute("""
        SELECT graph FROM domain_terminal_molecule WHERE decision='verified'""")}
    molecules, graphs = {}, {}
    for cid, p in participants.items():
        stored, graph, issue = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
            WHERE source='Rhea' AND accession=?""", (cid,)).fetchone()
        packet = _rhea_compound(p, registry)
        if packet != json.loads(stored):
            raise ValueError("Changed Rhea participant: " + cid)
        status, identity = _identity(packet, graph, issue, verified)
        molecules[cid] = dict(packet=packet, decision=status, original_issue=issue,
                              graph=identity[0] if identity else None)
        if identity:
            graphs[cid] = identity
    authorities = defaultdict(list)
    for code, item in sorted(rows.items()):
        for ec in sorted(labels.intersection(item["ec"])):
            authorities[ec].append(item)
    return authorities, molecules, graphs


def _alternate(record, comments, molecules):
    """Only an exact positive sentence naming the unique unit reactant."""
    left = [(cid, Fraction(q)) for cid, k, q in record["terms"] if Fraction(q) < 0]
    if len(left) != 1 or left[0][1] != -1 or record["equation"].count(" = ") != 1:
        return None
    cid = left[0][0]
    name = molecules[cid]["packet"]["name"]
    if not name or record["equation"].split(" = ")[0] != name:
        return None
    sentence = "The enzyme is also active with " + name + "."
    if sum(block.strip() == sentence for block in comments.split("-!- ")) == 1:
        return dict(comment=sentence, reactant=cid, name=name)
    return None


def _review(record, ec, column, definitions, clauses, notes, molecules, graphs):
    nodes = {cid: molecules[cid] for cid, k, q in record["terms"]}
    detail = dict(packet=record, molecules=nodes)
    issue = _eligibility("Rhea", record["id"], record, ec, definitions, {}, {})
    if issue:
        return issue, detail
    exact = _original(record, column, lambda src, code: graphs.get(code) if src == "Rhea" else None)
    detail["column"] = exact
    if exact != "exact_column":
        return exact, detail
    scope = _scope_check("Rhea", record, ec, clauses, notes, {})
    if not scope:
        return "main_clause", detail
    if scope == "not_current_main_clause" and clauses.get(ec):
        alternate = _alternate(record, notes.get(ec, ""), nodes)
        if alternate:
            detail["alternate"] = alternate
            return "alternate_explicit", detail
    return scope, detail


def _decision(trials, part, counterevidence):
    if counterevidence:
        return "prior_counterevidence"
    if part != "metabolic":
        return "requires_topology_review"
    if not trials:
        return "no_classified_reference"
    reasons = {r["decision"] for r in trials}
    for reason in ("main_clause", "alternate_explicit", "negative_publisher_note",
                   "not_current_main_clause", "different_column", "unverified_source_participant"):
        if reason in reasons:
            return reason
    return next(iter(reasons)) if len(reasons) == 1 else "no_complete_reference"


def _pair(db, parent, ec, evidence, part, terminal, primaries, definitions, clauses, notes):
    authorities, molecules, graphs = primaries
    column = signature([(g, k, Fraction(q)) for m, k, q, g in terminal["terms"]])
    if not column or _encode_key(column) != terminal["chemical_key"]:
        raise ValueError("Changed signed column: " + parent)
    labels = [dict(basis=b, source_id=s, raw_ec=e, normalization=n)
              for b, s, e, n in db.execute("""SELECT basis,source_id,raw_ec,normalization
                  FROM annotation_ec WHERE equation_id=? AND ec=? ORDER BY basis,source_id,raw_ec""",
                                          (parent, ec))]
    opposed = list(db.execute("""SELECT decision FROM reconcile_ec WHERE equation_id=? AND ec=?
        AND decision IN ('contradicted','disputed_primary','different_principal_equation')
        UNION SELECT reason FROM r7_ec_exception WHERE equation_id=? AND ec=?""",
                               (parent, ec, parent, ec)))
    origins = [json.loads(raw) for raw, in db.execute("""SELECT packet FROM annotation_origin
        JOIN annotation_source USING(source,accession)
        WHERE prior_id=? ORDER BY source,accession""", (parent,))]
    detail = dict(evidence=evidence, labels=labels, origins=origins, counterevidence=opposed,
                  chemical_key=terminal["chemical_key"], terms=terminal["terms"], partition=part,
                  clauses=sorted(clauses.get(ec, ())), comments=notes.get(ec, ""),
                  enzyme_definition=definitions.get(ec), inputs=_INPUTS, trials=[])
    for record in authorities.get(ec, ()):
        status, proof = _review(record, ec, column, definitions, clauses, notes, molecules, graphs)
        detail["trials"].append(dict(decision=status, accession=record["id"], **proof))
    decision = _decision(detail["trials"], part, opposed)
    if decision in _PASSED:
        selected = [r["accession"] for r in detail["trials"] if r["decision"] == decision]
        detail.update(source="Rhea", accession=selected[0] if len(selected) == 1 else None,
                      accessions=selected)
    return decision, detail


def audit(root, db):
    """Write verdicts only for existing labels, never to the annotation catalogue."""
    terms = {parent: json.loads(raw) for parent, raw in db.execute("""
        SELECT parent,detail FROM domain_terminal WHERE decision='verified'""")}
    pairs = list(db.execute("""
        SELECT a.equation_id,a.ec,a.evidence,a.partition FROM annotation_lookup a
        JOIN domain_terminal t ON a.equation_id=t.parent
        WHERE t.decision='verified' AND NOT a.scope_conflict
          AND NOT a.unverified_only AND NOT a.inherited_only
        ORDER BY a.equation_id,a.ec"""))
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    labels = {ec for p, ec, evidence, part in pairs}
    decisions = Counter()
    db.execute(_SCHEMA)
    with rdBase.BlockLogs():
        primaries = _sources(root, db, labels)
        for parent, ec, evidence, part in pairs:
            decision, detail = _pair(db, parent, ec, evidence, part, terms[parent],
                                     primaries, definitions, clauses, notes)
            decisions[decision] += 1
            db.execute("INSERT INTO domain_pair VALUES(?,?,?,?,?)",
                       (parent, ec, decision, int(decision in _PASSED), dump(detail)))
    return dict(verified=len(terms), pairs=len(pairs), labels=len(labels),
                without_pair=len(terms.keys() - {p for p, *_ in pairs}),
                ready=sum(decisions[d] for d in _PASSED), decisions=dict(decisions), inputs=_INPUTS)
