"""R22. Audit new ionic columns against independent current catalytic clauses.

The acid's labels are audit leads only. A free anomer may be a member of
a published class; this does not imply anomer preference or flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from . import agd_broad_scope as broad, agd_direct_scope as direct
from .agd_expand_sides import _check, _classify, _currency
from .agd_formula_join import balance
from .agd_reconcile_stereo import _PATH, _REL, _original, _relations
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE acid_gap(equation_id TEXT PRIMARY KEY REFERENCES acid_equation,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE acid_scope(equation_id TEXT REFERENCES acid_gap,ec TEXT,accession TEXT,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,ec,accession)) WITHOUT ROWID""",
)


def _one_anomer(parent, child):
    """Deleting just the free carbon's descriptor must recover the exact original."""
    a, b = Chem.MolFromSmiles(parent), Chem.MolFromSmiles(child)
    if not a or not b or a.GetNumAtoms() != b.GetNumAtoms() or a.GetNumBonds() != b.GetNumBonds():
        return
    # R10 has already proved each P–OH edit; the ion must have been independently
    # screened for true P chirality. Clearing C alone must preserve both P graphs.
    pending = [s for s in Chem.FindPotentialStereo(a) if s.specified != Chem.StereoSpecified.Specified
               and not (s.type == Chem.StereoType.Atom_Tetrahedral
                        and a.GetAtomWithIdx(s.centeredOn).GetAtomicNum() == 15)]
    if len(pending) != 1 or pending[0].type != Chem.StereoType.Atom_Tetrahedral:
        return
    i = pending[0].centeredOn
    if not direct._free_center(parent, [dict(source=[i])]):
        return
    matches = b.GetSubstructMatches(a, useChirality=True, uniquify=False, maxMatches=0)
    sites = {m[i] for m in matches}
    if len(sites) != 1:
        return
    atom, = sites
    if b.GetAtomWithIdx(atom).GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
        return
    b.GetAtomWithIdx(atom).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    if Chem.MolToSmiles(b) == Chem.MolToSmiles(a):
        return [i, atom]


def _terminal_edits(a, b):
    """A bridge may change phosphate terminal oxygens only, not the sugar."""
    proof = direct._protons(a, b)
    if not proof:
        return
    for graph, edits, step in ((a, proof["forward"], -1), (b, proof["reverse"], 1)):
        mol = Chem.MolFromSmiles(graph)
        for i, _, symbol, delta in edits:
            atom = mol.GetAtomWithIdx(i)
            if (symbol != "O" or delta != step or atom.GetDegree() != 1
                    or atom.GetNeighbors()[0].GetAtomicNum() != 15):
                return
    return proof


def _anomer(a, b, acids, relations):
    """Verify the conjugate of a documented subclass, never infer a new class edge."""
    entry = acids.get(b["graph"])
    if (not entry or direct._strict(b["graph"], b["formula"], b["charge"]) != b["graph"]
            or a["charge"] != b["charge"]
            or direct._composition(a["formula"]) != direct._composition(b["formula"])):
        return
    atoms = _one_anomer(a["graph"], b["graph"])
    if not atoms:
        return
    owl, children, conjugates = relations
    codes, confirmed, acid, f, z = entry
    found = []
    for family in sorted(codes.intersection(conjugates.get(a["mid"], ()))):
        graph = _original(owl.get(family, {}))
        if (not graph or not direct._same_owl(owl[family], graph, f, z, direct._key(graph))
                or not (other := _one_anomer(graph, acid))):
            continue
        for child in sorted(confirmed.intersection(codes, children.get(family, ()))):
            if not direct._same_owl(owl.get(child, {}), acid, f, z, direct._key(acid)):
                continue
            first = _terminal_edits(graph, a["graph"])
            second = _terminal_edits(acid, b["graph"])
            if first and second and len(first["forward"]) == len(second["forward"]):
                found.append(dict(mode="anomer", parent=a["mid"], family=family, child=child,
                                  ion_sites=atoms, acid_sites=other, class_edit=first, member_edit=second))
    return found[0] if len(found) == 1 else None


def _bridge(source, target, acids, relations):
    """Only a single free anomer; no other stereo, carrier or stoichiometry changes."""
    if any(t.get("repeat") for t in source):
        return
    proof = direct._unique_pairs(direct._nonproton(source), direct._nonproton(target),
                                 lambda a, b: direct._ion(a["graph"], b["graph"])
                                 or _anomer(a, b, acids, relations))
    if not proof or sum(p["evidence"]["mode"] == "anomer" for p in proof["slots"]) != 1:
        return
    if any(p["evidence"].get("terminal_n") for p in proof["slots"]):
        return
    src, dst = ({v["mid"]: v for v in rows} for rows in (source, target))
    delta = sum(Fraction(src[p["source"]]["q"]) * (src[p["source"]]["charge"] - dst[p["target"]]["charge"])
                for p in proof["slots"])
    before, after = (sum(Fraction(t["q"]) for t in rows if t["graph"] == "[H+]")
                     for rows in (source, target))
    if ((before + delta) * proof["scale"] != after or any(balance([
            (r["formula"], r["charge"], Fraction(r["q"])) for r in rows]) for rows in (source, target))):
        return
    return dict(proof, protons=dict(before=str(before), change=str(delta), after=str(after)))


def _inventory(db):
    nodes = {m: (g, f, z, n) for m, n, f, z, g in db.execute("SELECT * FROM finite_compound")}
    for m, n, f, z, g in db.execute("SELECT id,name,formula,charge,smiles FROM acid_compound"):
        if m in nodes:
            raise ValueError("Acid compound shadows a prior ID: " + m)
        nodes[m] = g, f, z, n
    parents, acids, wanted = defaultdict(dict), defaultdict(dict), set()
    for p, rid, key, prior, raw in db.execute("""
            SELECT a.parent,a.child,e.chemical_key,o.ec,i.detail
            FROM acid_added a JOIN acid_equation e ON e.id=a.child
            JOIN broad_outcome o ON a.parent=o.id JOIN acid_original i ON i.parent=a.parent
            WHERE i.decision='verified_normalization' AND NOT o.strict_structure"""):
        item = json.loads(raw)
        if item["chemical_key"] != key or item["protons"]["transport_coupling_changed"]:
            raise ValueError("Unconfirmed source/target association: " + p)
        parents[rid][p] = sorted(set(prior.split(";")) - {""})
        for m, record in item["proofs"].items():
            row = db.execute("SELECT annotations FROM metabolite WHERE id=?", (m,)).fetchone()
            old, f, z, _ = nodes[m]
            if old != record["original"]["graph"]:
                raise ValueError("Changed phosphate acid: " + m)
            if row:
                data = json.loads(row[0])
                refs = data["source_members"][data["representative_legacy_id"]]["cross_references"]
                codes = set(refs.get("chebi", ()))
                wanted.update(codes)
                confirmed = {proof["accession"] for proof in record["evidence"]
                             if proof["source"] == "ChEBI" and proof["form"] == "acid"}
                value = codes, confirmed, old, f, z
                if acids[rid].setdefault(record["graph"], value) != value:
                    raise ValueError("Competing phosphate origins: " + m)
    entries, buckets, sides = {}, defaultdict(set), defaultdict(dict)
    currency = _currency(db)
    for rid, side, status, raw in db.execute("SELECT * FROM acid_side"):
        sides[rid][side] = dict(status=status, **json.loads(raw))
    for rid, part, kind, raw, strict, ready, flux, key in db.execute("""
            SELECT id,partition,kind,terms,strict_structure,ez_ready,flux_id,chemical_key
            FROM acid_equation ORDER BY id"""):
        terms = json.loads(raw)
        if (part != "metabolic" or not strict or flux is not None or not parents.get(rid)
                or any(k for _, k, _ in terms)):
            raise ValueError("Unverified metabolic child: " + rid)
        rows = broad._scoped_slots(rid, terms, nodes, {})
        target = dict(terms=rows, chemical_key=key, partition=part, kind=kind,
                      ez_ready=bool(ready), assay_direction=None, flux_transfer=False)
        if broad._verify(target) == "source_check_not_strict":
            raise ValueError("Invalid strict ionic column: " + rid)
        checks = {m: _check(*nodes[m][:3], currency) for m, _, _ in terms}
        if set(sides[rid]) != {"negative", "positive"}:
            raise ValueError("Incomplete acid sides: " + rid)
        for side, status in sides[rid].items():
            slots = [t for t in terms if (Fraction(t[2]) < 0) == (side == "negative")]
            flag, detail = _classify(slots, checks, part)
            if not detail["strict_structure"] or status != dict(status=flag, **detail):
                raise ValueError("Inconsistent acid side: " + rid)
        if bool(ready) != any(row["status"] == "materials_ready" for row in sides[rid].values()):
            raise ValueError("Inconsistent acid eligibility: " + rid)
        entries[rid] = target
        idx = broad._index((v["graph"], v["q"]) for v in rows)
        if idx:
            buckets[idx].add(rid)
    if set(parents) != set(entries) or set(sides) != set(entries):
        raise ValueError("Acid scope inventory mismatch")
    return nodes, entries, parents, acids, wanted, buckets, sides


def _previous(db, nodes, entries, results, *, column_index=None):
    """Only prior retrievable columns can represent a new EC–equation pair."""
    labels = {ec for (_, ec, _), (decision, _) in results.items() if decision == "registered"}
    prior, changes = defaultdict(set), {(r, m): g for r, m, g in db.execute("SELECT * FROM broad_active_repair")}
    for ec in sorted(labels):
        for rid, raw in db.execute("""SELECT equation_id,terms FROM annotation_lookup
                WHERE ec=? AND partition='metabolic' AND strict_structure AND ez_ready
                  AND NOT scope_conflict AND NOT unverified_only""", (ec,)):
            if rid not in entries:
                entries[rid] = dict(terms=broad._scoped_slots(rid, json.loads(raw), nodes, changes))
            slots = entries[rid]["terms"]
            idx = column_index(slots) if column_index else broad._index((v["graph"], v["q"]) for v in slots)
            prior[ec, idx].add(rid)
    return prior


def _checks(db, hits, primary, entries, parents, acids, relations, records, notes):
    adverse = broad._adverse(db)
    for rid, ec, reason in db.execute("""SELECT equation_id,ec,decision FROM original_locant WHERE withheld
            UNION SELECT equation_id,ec,'scope_conflict' FROM annotation_lookup WHERE scope_conflict"""):
        adverse[rid, ec].add(reason)
    results = broad._review(db, hits, primary, entries, records, notes)
    for key, (decision, info) in results.items():
        rid, ec, _ = key
        info.update(parents=sorted(parents[rid]), parent_ec_transfer=False, anomer_preference_inferred=False)
        restrictions = {p: sorted(adverse[p, ec]) for p in info["parents"] if adverse.get((p, ec))}
        if restrictions:
            info.update(adverse=restrictions)
            decision = "prior_counterevidence"
        elif decision == "different_complete_column":
            proof = _bridge(info["source_terms"], entries[rid]["terms"], acids[rid], relations)
            if proof:
                info.update(proof=proof, basis="anomer_member")
                decision = "registered"
        results[key] = decision, info
    return results


def _save(db, parents, results, extend=False):
    verdicts, labels, handoffs = defaultdict(Counter), defaultdict(set), defaultdict(set)
    for (rid, ec, code), (decision, info) in results.items():
        verdicts[rid][decision] += 1
        if decision == "registered":
            labels[rid].add(ec)
            if info["ready"]:
                handoffs[rid].add(ec)
    gaps = []
    for rid, sources in sorted(parents.items()):
        status = ("registered" if labels[rid] else
                  "comparisons_rejected" if verdicts[rid] else "no_current_primary_key")
        inherited = {ec for ecs in sources.values() for ec in ecs}
        record = dict(parent_labels=sources, checks=dict(verdicts[rid]),
                      labels=sorted(labels[rid]), handoff_ec=sorted(handoffs[rid]),
                      unsupported_parent_labels=sorted(inherited - labels[rid]))
        gaps.append((rid, status, dump(record)))
    if not extend:
        for sql in _SCHEMA:
            db.execute(sql)
    db.executemany("INSERT INTO acid_gap VALUES(?,?,?)", gaps)
    db.executemany("INSERT INTO acid_scope VALUES(?,?,?,?,?)",
                   ((*k, state, dump(info)) for k, (state, info) in sorted(results.items())))
    return dict(reviewed=len(gaps), comparisons=len(results), gaps=dict(Counter(r[1] for r in gaps)),
                decisions=dict(Counter(v[0] for v in results.values())),
                registered_equations=sum(bool(v) for v in labels.values()),
                registered=sum(map(len, labels.values())), new_handoffs=sum(map(len, handoffs.values())))


def audit(root, db, *, extend=False):
    """Search all ordinary primary equations, not only the acid's original ECs."""
    root = Path(root)
    pins = {path: direct._PINS_EXTRA[path] for path in (
        direct._ENZYME, direct._CHEBI, direct._SPROT, direct._AUDIT_FILE, direct._KEGG)}
    pins[_PATH + "relation.tsv.gz"] = _REL
    text = direct._read(root, direct._ENZYME, pins[direct._ENZYME]).decode()
    definitions, clauses, notes = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    with rdBase.BlockLogs():
        nodes, entries, parents, acids, wanted, buckets, sides = _inventory(db)
        if extend:
            covered = {rid for rid, in db.execute("SELECT equation_id FROM acid_gap")}
            parents = {rid: rows for rid, rows in parents.items() if rid not in covered}
            buckets = {key: ids - covered for key, ids in buckets.items() if ids - covered}
        hits, summary = broad._candidates(db, definitions, clauses, buckets, {})
        primary, _ = direct._originals(root, db, {c for _, _, c in hits})
        wanted.update(t["accession"] for source in primary.values() for t in source["participants"])
        ontology = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), wanted)
        relations = (ontology[0], *_relations(root, ontology[1]))
        context = definitions, direct._links(root), dict(db.execute("SELECT accession,decision FROM variant_kegg"))
        results = _checks(db, hits, primary, entries, parents, acids, relations, (ontology, {}, context), notes)
        previous = _previous(db, nodes, entries, results)
        broad._resolve(results, entries, previous, sides)
        for _, info in results.values():
            for proof in info.get("equivalence_proof", {}).values():
                if proof["cohort"] == "r20":
                    proof["cohort"] = "r22" if extend else "r21"
    return dict(_save(db, parents, results, extend), sources=summary, sha256=pins)
