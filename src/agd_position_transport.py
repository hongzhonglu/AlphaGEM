"""R12: compare complete, signed transport records; never change model constraints."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS, _definitions, _resolve
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read
from .agd_ez_index import _composition
from .agd_formula_join import balance
from .agd_formula_trace import _check
from .agd_ionic_columns import coarse, match
from .agd_ionic_sites import _validated, prove
from .agd_reconcile_ec import _notes
from .agd_replay_ec import _check_slots, _key, _membership, _register, _scope_check
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_variant_cofactors import _clauses
from .agd_variant_sources import _ontology


_SCHEMA = """
CREATE TABLE position_transport_gap(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE position_transport_source(source_id TEXT PRIMARY KEY,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE position_transport_trial(equation_id TEXT REFERENCES annotation_equation,ec TEXT,
    source_id TEXT REFERENCES position_transport_source,side INTEGER,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,ec,source_id,side)) WITHOUT ROWID;
CREATE TABLE position_transport_legacy(equation_id TEXT REFERENCES annotation_equation,raw_ec TEXT,ec TEXT,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,raw_ec,ec)) WITHOUT ROWID;
"""
# A chemical cofactor pattern, not a list of reaction, cargo or EC IDs.
_ATP = "CHEBI:30616"
_HYDROLYSIS = {_ATP: -1, "CHEBI:15377": -1, "CHEBI:456216": 1, "CHEBI:15378": 1, "CHEBI:43474": 1}
_ACCEPT = ("r12_transport", "r12_transport_member")


def _cargo(terms):
    fixed = sorted((m, Fraction(q)) for m, role, q in terms if role == "unassigned")
    moved = sorted((m, role, Fraction(q)) for m, role, q in terms if role in {"In", "Out"})
    if len(terms) != 7 or len(moved) != 2 or fixed != sorted(_HYDROLYSIS.items()):
        return None
    mid = moved[0][0]
    if mid not in _HYDROLYSIS and moved == [(mid, "In", 1), (mid, "Out", -1)]:
        return mid


def _source_check(row, accession, ec, definitions, clauses, notes):
    if (row["id"] != accession or row["source"] != "Rhea" or row.get("projection")
            or row.get("replacements") or row.get("status") != "Approved" or not row.get("transport")
            or ec not in row["ec"] or ec not in row.get("classification", ())):
        return "not_primary"
    if _resolve(definitions, ec) != (ec, "current"):
        return "not_current"
    return _scope_check("Rhea", row, ec, clauses, notes, {})


@lru_cache(maxsize=16384)
def _signature(graph, formula, charge):
    mol = _validated((graph, formula, charge), False)
    if not mol:
        return None
    return Chem.MolToSmiles(mol), tuple(sorted(_composition(formula).items())), int(charge)


def _codes(db, source, mid, identities):
    """Map a publisher molecule to a Rhea slot, including absolute stereo."""
    result = db.execute("SELECT packet,issue FROM annotation_molecule WHERE source=? AND accession=?",
                        (source, mid)).fetchone()
    if not result:
        return None
    raw, issue = result
    item = json.loads(raw)
    if (item.get("source") != source or item.get("id") != mid or item.get("obsolete")
            or issue not in {"", "graph_formula_charge_or_stereo"}):
        return None
    key = _signature(item.get("smiles"), item.get("formula"), item.get("charge"))
    mapped = identities.get(key)
    if not mapped:
        return None
    actual = _key(item["smiles"])
    if source == "BiGG":
        if (item.get("graph_inchikey") != actual or item.get("inchikey") != [actual]
                or item.get("xml_charge") != item["charge"] or item.get("xml_formula") != item["formula"]):
            return None
    if source == "MNX" and item.get("inchikey") != actual:
        return None
    if source == "MetaCyc" and mapped not in _HYDROLYSIS and item.get("historical_inchikey") != actual:
        return None
    return mapped


def _topology(row, terms, cargo, ec, code, target, status, proof):
    """Project the original cofactor and cargo sides together, never swap just one pair."""
    source = row["source"]
    if row["issue"] or len(terms) != 7:
        return False
    if source == "BiGG":
        if not row.get("xml_confirmed") or code not in {r.split("#")[0] for r in row["refs"].get("Rhea", ())}:
            return False
        sides = {"c": 0, "p": 1, "e": 1}
        sign = 1
    elif source == "MetaCyc":
        if ec not in row["ec"] or target not in {rid for rid, _ in proof.get("matches", [])}:
            return False
        xref, error = _parse(row.get("source_equations", {}).get("xref", ""), "xref")
        roles = {"cco:CCO-IN": "0", "cco:CCO-OUT": "1"}
        if error or sorted([[m, roles.get(k, ""), q] for m, k, q in xref]) != sorted(row["terms"]):
            return False
        sides, sign = {"0": 0, "1": 1}, 1
    elif source == "MNX":
        # MNXD1/2 have no universal polarity. Require an exact registered
        # equation, and measure the signed cargo movement *relative to ATP*.
        roles = {k for _, k, _ in terms}
        atp = [(k, q) for m, k, q in terms if m == _ATP]
        if status != "exact" or len(roles) != 2 or len(atp) != 1 or abs(atp[0][1]) != 1:
            return False
        sides = {k: int(k != atp[0][0]) for k in roles}
        sign = -atp[0][1]
    else:
        return False
    expected = [(m, 0, q) for m, q in _HYDROLYSIS.items()] + [(cargo, 1, -1), (cargo, 0, 1)]
    return sorted((m, sides.get(k, -1), sign * q) for m, k, q in terms) == sorted(expected)


def _independent(db, rid, row, cargo, ec, graphs):
    ids = [cargo, *_HYDROLYSIS]
    identities = {_signature(*graphs[m]): m for m in ids}
    if len(identities) != len(ids) or None in identities:
        return []
    refs = {("MetaCyc", code) for code in row["refs"].get("MetaCyc", ())}
    refs.update(db.execute("""SELECT source,accession FROM annotation_source WHERE equation_id=?
        UNION SELECT source,accession FROM annotation_origin WHERE prior_id=? OR prior_id IN
        (SELECT parent FROM expansion_instance WHERE child=?)""", (rid, rid, rid)))
    contacts = []
    for source, code in sorted(refs):
        if source not in {"BiGG", "MNX", "MetaCyc"}:
            continue
        raw, decision, ref, detail = db.execute("""SELECT packet,decision,equation_id,detail
            FROM annotation_source WHERE source=? AND accession=?""", (source, code)).fetchone() or (None,) * 4
        if not raw or source == "MNX" and ref != rid:
            continue
        item = json.loads(raw)
        if item["source"] != source or item["id"] != code or item["issue"] or item.get("projection"):
            continue
        mapping = {m: _codes(db, source, m, identities) for m, _, _ in item["terms"]}
        if not all(mapping.values()):
            continue
        terms = [(mapping[m], k, Fraction(q)) for m, k, q in item["terms"]]
        if _topology(item, terms, cargo, ec, row["id"], rid, decision, json.loads(detail)):
            contacts.append(dict(source=source + ":" + code, mapping=mapping, terms=item["terms"], status=decision))
    return contacts


def _member(slots, cargo, nodes, entries, children):
    """One identical molecule entering and leaving is one, not two, membership facts."""
    mobile = [s for s in slots if s["mid"] == cargo]
    if (len(mobile) != 2 or len({s["target"] for s in mobile}) != 1
            or {(s["role"], s["coefficient"]) for s in mobile} != {(0, "1"), (1, "-1")}
            or mobile[0]["evidence"] != mobile[1]["evidence"]
            or any(s["evidence"]["stereo"] for s in slots if s["mid"] != cargo)):
        return "inconsistent_cargo_or_cofactor", {}
    status, proof = _membership("Rhea", mobile[:1], nodes, entries, children)
    return {"r11_current": _ACCEPT[0], "r11_member": _ACCEPT[1]}.get(status, status), proof


@lru_cache(None)
def _chain(graph):
    """Compare free reducing sugars at their carbonyl, without replacing either stored structure."""
    mol = Chem.MolFromSmiles(graph)
    if not mol or any(a.GetAtomicNum() not in {6, 8} or a.GetFormalCharge() for a in mol.GetAtoms()):
        return None
    if mol.GetRingInfo().NumRings():
        sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[O;R;D2]-[C;R;X4]-[OH;D1]"))
        if mol.GetRingInfo().NumRings() != 1 or len(sites) != 1:
            return None
        ring, idx, hydroxyl = sites[0]
        atom = mol.GetAtomWithIdx(idx)
        if not (atom.IsInRingSize(5) or atom.IsInRingSize(6)):
            return None
        mol = Chem.RWMol(mol)
        mol.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        mol.RemoveBond(idx, ring)
        mol.GetBondBetweenAtoms(idx, hydroxyl).SetBondType(Chem.BondType.DOUBLE)
        if Chem.SanitizeMol(mol, catchErrors=True):
            return None
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if (any(s.specified != Chem.StereoSpecified.Specified for s in Chem.FindPotentialStereo(mol))
            or len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=O"))) != 1):
        return None
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 6 and sum(n.GetAtomicNum() == 8 for n in a.GetNeighbors()) != 1:
            return None
        if a.GetAtomicNum() == 8 and a.GetDegree() != 1:
            return None
    return Chem.MolToSmiles(mol)


def _heavy(formula):
    return {a: n for a, n in _composition(formula).items() if a != "H"}


def _legacy_decision(strict, terms, refs, graphs, notes):
    """A mismatch is to a particular CA clause, not a claim of biological inactivity."""
    notes.update(reference=sorted(refs), strict=strict)
    if len(refs) != 1:
        return "no_unique_concrete_cargo"
    # Names and IDs can vary between compartments. Cross-check each graph
    # against its own formula and charge before finding a transported pair.
    groups = defaultdict(list)
    for m, k, q in terms:
        signature = _signature(*graphs[m])
        if not signature:
            return "unverified_participant"
        if signature[0] != "[H+]":
            groups[signature].append((m, k, Fraction(q)))
    moved = [items for items in groups.values() if len({k for _, k, _ in items}) > 1]
    notes["moved"] = [[m for m, _, _ in items] for items in moved]
    if len({k for items in groups.values() for m, k, q in items}) < 2:
        return "missing_nonproton_side"
    if (len({k for _, k, _ in terms}) != 2 or len(moved) != 1 or len(moved[0]) != 2
            or sum(q for m, k, q in moved[0])):
        return "not_one_moved_species"
    ref = next(iter(refs))
    mid = moved[0][0][0]
    x, f, z = graphs[mid]
    y, g, v = graphs[ref]
    notes.update(formula=f, reference_formula=g, key=_key(x) if x else "", reference_key=_key(y))
    if x == y and f == g and z == v:
        return "same_cargo"
    if _heavy(f) != _heavy(g):
        return "concrete_element_conflict"
    if f == g and z == v and _chain(x) and _chain(y):
        notes.update(open_chain=_chain(x), reference_chain=_chain(y))
        return "same_carbonyl_form" if _chain(x) == _chain(y) else "concrete_sugar_conflict"
    return "not_proven_same"


def _legacy(db, authority, graphs, definitions):
    legacy = defaultdict(list)
    for rid, raw, ec, basis, sid in db.execute("""SELECT e.equation_id,e.raw_ec,e.ec,e.basis,e.source_id
            FROM annotation_ec e JOIN annotation_equation a ON e.equation_id=a.id
            WHERE a.partition='transport' AND e.normalization='transferred' AND e.ec LIKE '7.%'
            ORDER BY 1,2,3,4,5"""):
        legacy[rid, raw, ec].append((basis, sid))
    for (rid, raw, ec), links in legacy.items():
        strict, terms = db.execute("SELECT strict_structure,terms FROM annotation_equation WHERE id=?", (rid,)).fetchone()
        refs = authority.get(ec, {}) if _resolve(definitions, raw) == (ec, "transferred") else {}
        current = list(db.execute("""SELECT basis,source_id FROM annotation_ec WHERE equation_id=?
            AND ec=? AND normalization='current' ORDER BY 1,2""", (rid, ec)))
        packet = dict(transfers=links, authorities={m: sorted(v) for m, v in refs.items()},
                      independent_current=current, definition=definitions.get(ec))
        decision = _legacy_decision(strict, json.loads(terms), refs, graphs, packet)
        db.execute("INSERT INTO position_transport_legacy VALUES(?,?,?,?,?)",
                   (rid, raw, ec, decision, dump(packet)))


def _locate(row, nodes, graphs):
    issue = row["issue"]
    if issue and issue != "unresolved_transport_roles":
        return issue, {}
    roles = {k for _, k, _ in row["terms"]}
    if not {"In", "Out"} <= roles <= {"In", "Out", "unassigned"}:
        return "incomplete_compartments", {}
    missing = sorted({m for m, _, _ in row["terms"] if m not in nodes})
    if missing:
        return "missing_molecule", dict(missing=missing)
    if balance([(*graphs[m][1:], Fraction(q)) for m, _, q in row["terms"]]):
        return "unbalanced_source", {}
    return "", {}


def _cargo_graph(cargo, nodes, graphs):
    if not cargo:
        return False
    graph = graphs[cargo][0]
    return (bool(_signature(*graphs[cargo]))
            and _key(graph) == nodes[cargo].get("inchikey") == _key(nodes[cargo]["smiles"])
            and not any(s.specified != Chem.StereoSpecified.Specified
                        for s in Chem.FindPotentialStereo(Chem.MolFromSmiles(graph))))


def _review(db, targets, gaps, graphs, names, text, root):
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    authority = defaultdict(lambda: defaultdict(set))
    nodes = _register(db, "Rhea", graphs, names)
    entries, children = _ontology(_check(root / _CHEBI, _CHEBI_SHA), nodes.keys())
    opposed = set(db.execute("""WITH adverse AS (
        SELECT equation_id,ec FROM reconcile_ec
        WHERE decision IN ('contradicted','disputed_primary','different_principal_equation')
        UNION SELECT equation_id,ec FROM r7_ec_exception)
        SELECT * FROM adverse UNION SELECT x.child,a.ec FROM expansion_instance x
        JOIN adverse a ON a.equation_id=x.parent"""))

    @lru_cache(None)
    def witness(m, t):
        return prove(names[m], graphs[m], graphs[t])

    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source WHERE source='Rhea'
            AND EXISTS(SELECT 1 FROM json_each(packet,'$.ec') t WHERE t.value LIKE '7.%')
            ORDER BY accession"""):
        sid, row = "Rhea:" + code, json.loads(raw)
        labels = {ec: _source_check(row, code, ec, definitions, clauses, notes)
                  for ec in sorted(set(row["ec"])) if ec.startswith("7.")}
        result, packet = _locate(row, nodes, graphs)
        trials = []
        packet.update(labels=labels, equation=row["equation"], original_issue=row["issue"])
        if not result:
            cargo = _cargo(row["terms"])
            if _cargo_graph(cargo, nodes, graphs):
                for ec, issue in labels.items():
                    if not issue and len(clauses[ec]) == 1:
                        authority[ec][cargo].add(sid)
            compared, existing, hits = 0, [], []
            sides = [0, 1] if any(k == "unassigned" for m, k, q in row["terms"]) else [-1]
            for side in sides:
                roles = {"In": 0, "Out": 1, "unassigned": side}
                source = [(m, roles[k], Fraction(q)) for m, k, q in row["terms"]]
                for rid, target in targets.get(coarse(source, graphs), ()):
                    status, proof = match(source, target, graphs, witness)
                    compared += 1
                    if rid not in gaps:
                        if status == "verified_column":
                            existing.append([rid, side])
                        continue
                    if status == "verified_column":
                        hits.append([rid, side])
                        status = _check_slots("Rhea", proof["slots"], nodes, graphs, names)
                        if not status and side != 0:
                            status = "no_evidence_for_external_cofactors"
                        if not status and not cargo:
                            status = "unsupported_coupling"
                        if not status:
                            status, proof["member"] = _member(proof["slots"], cargo, nodes, entries, children)
                    for ec, label_issue in labels.items():
                        trial = status
                        extra = dict(proof=proof, equation=row["equation"], scope=label_issue)
                        if trial in _ACCEPT:
                            if label_issue:
                                trial = label_issue
                            elif (rid, ec) in opposed or gaps[rid]["labels"]:
                                trial = "prior_counterevidence"
                            else:
                                extra["support"] = _independent(db, rid, row, cargo, ec, graphs)
                                if not extra["support"]:
                                    trial = "no_independent_whole_topology"
                        trials.append((rid, ec, sid, side, trial, dump(extra)))
                        gaps[rid]["trials"][trial] += 1
            packet.update(comparisons=compared, existing=existing, hits=hits)
            result = ("gap_column_reviewed" if hits else "only_existing_columns" if existing else
                      "comparisons_rejected" if compared else "no_registered_column")
        db.execute("INSERT INTO position_transport_source VALUES(?,?,?)", (sid, result, dump(packet)))
        db.executemany("INSERT INTO position_transport_trial VALUES(?,?,?,?,?,?)", trials)
    _legacy(db, authority, graphs, definitions)


def audit(root, db):
    """Audit every gap and legacy transport transfer on an R11 copy, adding supported labels only."""
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    for statement in _SCHEMA.split(";"):
        if statement.strip():
            db.execute(statement)
    graphs, names, targets, gaps = {}, {}, defaultdict(list), {}
    for mid, name, f, z, g in db.execute("SELECT * FROM annotation_compound"):
        graphs[mid], names[mid] = (g, f, z), name
    with rdBase.BlockLogs():
        for rid, kind, strict, labels, ec, raw in db.execute("""SELECT id,kind,strict_structure,lookup_ec,
                verified_scope_ec,terms FROM annotation_inventory WHERE partition='transport' ORDER BY id"""):
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            if strict:
                if balance([(*graphs[m][1:], q) for m, k, q in terms]):
                    raise ValueError("Unbalanced registered transport: " + rid)
                if key := coarse(terms, graphs):
                    targets[key].append((rid, terms))
            if not ec:
                net = Counter()
                for m, k, q in terms:
                    net[m] += q
                gaps[rid] = dict(kind=kind, strict=strict, labels=labels, pure_transfer=not any(net.values()),
                                 trials=Counter())
        _review(db, targets, gaps, graphs, names, text, root)
    for rid, gap in gaps.items():
        trials = gap["trials"]
        decision = next((v for v in _ACCEPT if trials[v]), None)
        decision = decision or ("incomplete_structure" if not gap["strict"] else
                                "comparisons_rejected" if trials else "no_matching_primary_column")
        db.execute("INSERT INTO position_transport_gap VALUES(?,?,?)", (rid, decision, dump(gap)))
    db.execute("""INSERT INTO annotation_ec
        SELECT equation_id,ec,decision,source_id,ec,'current' FROM position_transport_trial
        WHERE decision IN (?,?)""", _ACCEPT)

    def counts(table):
        return dict(db.execute("SELECT decision,count(*) FROM position_transport_" + table + " GROUP BY 1"))

    return dict(reviewed=len(gaps), decisions=counts("gap"), sources=counts("source"),
                trials=counts("trial"), legacy=counts("legacy"),
                legacy_equations=db.execute("SELECT count(DISTINCT equation_id) FROM position_transport_legacy")
                .fetchone()[0],
                pairs=db.execute("""SELECT count(*) FROM (SELECT DISTINCT equation_id,ec
                    FROM position_transport_trial WHERE decision IN (?,?))""", _ACCEPT).fetchone()[0],
                enzyme_sha256=_PINS["enzyme.dat"], chebi_sha256=_CHEBI_SHA)
