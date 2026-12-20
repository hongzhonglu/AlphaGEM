"""Source-backed R9 columns. Never identify an abstract PMF as a proton by formula."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json

from rdkit import rdBase

from .agd_expand_instances import _choices, _assignments
from .agd_expand_stereo import checked, refines
from .agd_reconcile_stereo import _label
from .agd_formula_join import balance, signature
from .agd_union_catalogue import _encode_key, _typed_terms, encode
from .agd_union_prepare import digest, dump
from .agd_union_route import route
from .agd_variant_instances import Variants
from .agd_variant_ec import _column, _prove


_R8 = "outputs/agd-variant-resolution-20261220/AGD-v2.7-R8"
_MANIFEST = "519d2e8d656d91c6d9a432d40734e311b5d3c53f0fe4be2cf2ffc57cfd3134f8"


def inventory(db):
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    groups = {}
    for rid, part, kind, strict, ec, raw, old in db.execute("""
            SELECT i.id,i.partition,i.kind,i.strict_structure,i.verified_scope_ec,i.terms,d.status
            FROM annotation_inventory i LEFT JOIN variant_decision d ON i.id=d.equation_id ORDER BY i.id"""):
        flags = {modes[m] for m, _, _ in json.loads(raw) if m in modes}
        if bool(flags) == bool(strict):
            raise ValueError("Unaccounted R8 structure: " + rid)
        groups[rid] = ", ".join(["R8 " + kind, part, "EC" if ec else "no EC",
                                 old or "R8 child", "+".join(sorted(flags)) or "strict"])
    if len(groups) != 70050 or len(modes) != 9245:
        raise ValueError("Expected complete R8 equations and axes")
    return modes, groups


def priorities(root, work, groups):
    return route(root, work / "qwen", dict(release=_MANIFEST, evidence=digest(groups)),
                 Counter(groups.values()))

_SCHEMA = """
CREATE TABLE reconcile_decision(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
    profile TEXT NOT NULL,priority TEXT NOT NULL,prompt_sha256 TEXT NOT NULL,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE reconcile_member(mid TEXT REFERENCES annotation_compound,graph TEXT,
    detail TEXT NOT NULL CHECK(json_valid(detail)),reuse_only INTEGER NOT NULL,
    PRIMARY KEY(mid,graph)) WITHOUT ROWID;
CREATE TABLE reconcile_trial(parent TEXT REFERENCES annotation_equation,method TEXT,
    changes TEXT,child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,method,changes)) WITHOUT ROWID;
CREATE INDEX reconcile_children ON reconcile_trial(child);
CREATE TABLE reconcile_origin(parent TEXT REFERENCES annotation_equation,source TEXT,accession TEXT,
    target TEXT NOT NULL REFERENCES annotation_equation,decision TEXT NOT NULL,proof TEXT NOT NULL,
    PRIMARY KEY(parent,source,accession), FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID;
"""


def _publisher(db, source, record, target_key, pmf):
    """Check a registered publisher's raw slots, not just the ID or the projected link."""
    if (record.get("projection") or record.get("selected") == "xref" or record.get("issue")
            or source not in {"Rhea", "ModelSEED", "BiGG", "MetaCyc", "KEGG"}
            or source == "Rhea" and record.get("status") != "Approved"
            or source == "BiGG" and not record.get("xml_confirmed")
            or source == "KEGG" and record.get("selected") != "rest"):
        return "no_independent_record", {}
    problem, terms = _typed_terms(record)
    if problem:
        return problem, {}
    source_graphs, ledger, hydrogens = [], [], []
    for code, role, q in terms:
        row = db.execute("SELECT graph,issue,packet FROM annotation_molecule WHERE source=? AND accession=?",
                         (source, code)).fetchone()
        if not row or row[1] or not row[0]:
            return "incomplete_original", {}
        g, _, raw = row
        node = json.loads(raw)
        f, z = node["formula"], int(node["charge"])
        if node.get("obsolete") or checked(node["smiles"], f, z) != g:
            return "unverified_original", {}
        if g == "[H+]":
            if pmf and not (source == "BiGG" and code.startswith("h_") or code == {
                    "Rhea": "CHEBI:15378", "ModelSEED": "cpd00067",
                    "MetaCyc": "PROTON", "KEGG": "C00080"}.get(source)):
                return "abstract_original", {}
            hydrogens.append([code, role, str(q)])
        ledger.append((f, z, q))
        source_graphs.append((g, role, q))
    if pmf and (len({k for m, k, q in hydrogens}) < 2
                or sum(Fraction(q) for m, k, q in hydrogens) or len(hydrogens) == len(terms)):
        return "not_explicit_proton_transfer", {}
    key = signature(source_graphs)
    if balance(ledger) or not key or _encode_key(key) != target_key:
        return "original_not_exact_target", {}
    return "exact_original", dict(terms=record["terms"], hydrogens=hydrogens, key=target_key)

def _match(terms, target, compounds, modes, options):
    """Keep fixed slots exact. A joint source can support an unassigned configuration."""
    roles = sorted({k for m, k, q in terms})
    other = sorted({k for m, k, q in target})
    if len(terms) != len(target) or len(roles) != len(other):
        return "different_slots", {}
    hits = {}
    for ordering in permutations(other):
        mapping = dict(zip(roles, ordering, strict=True))
        ratio, changes, graphs, slots, used = None, {}, {}, [], set()
        for mid, role, q in terms:
            name, f, z, old = compounds[mid]
            mode = modes.get(mid)
            choices = []
            for new, site, amount in target:
                if site != mapping[role] or (new, site) in used or (ratio and amount != q * ratio):
                    continue
                _, fn, zn, g = compounds[new]
                if not mode:
                    valid = old == g
                elif mode == "abstract_pmf":
                    valid = g == "[H+]" and (fn, zn) == ("H", 1)
                elif options[mid]:
                    valid = g in options[mid]
                elif mode == "stereo":
                    valid = (checked(g, f, z) == g and refines(old, g)
                             and _label(name, old, g, (), ()) == "compatible")
                else:
                    valid = False
                if valid:
                    choices.append((new, g, amount))
            if len(choices) != 1:
                break
            new, g, amount = choices[0]
            if mode:
                if changes.setdefault(mid, g) != g or old and graphs.setdefault(old, g) != g:
                    break
            used.add((new, mapping[role]))
            slots.append([mid, role, str(q), new, mapping[role], str(amount)])
            ratio = amount / q
        else:
            if len(used) == len(target) and ratio:
                hits[dump(changes)] = dict(changes=changes, slots=slots, scale=str(ratio), roles=mapping)
    if len(hits) != 1:
        return ("ambiguous_alignment" if hits else "no_exact_signed_alignment"), {}
    return "matched", next(iter(hits.values()))


def origins(db, rid, terms, compounds, modes, options):
    pmf = {m for m, k, q in terms if modes.get(m) == "abstract_pmf"}
    if pmf:
        charges = [(k, q) for m, k, q in terms if m in pmf]
        if (len({k for k, q in charges}) < 2 or sum(q for k, q in charges)
                or any(compounds[m][-1] == "[H+]" for m, k, q in terms if m not in pmf)):
            return {}
    matches = defaultdict(list)
    for source, sid, raw, target, column, key in db.execute("""
            SELECT s.source,s.accession,s.packet,r.id,r.terms,r.chemical_key FROM annotation_origin o
            JOIN annotation_source s USING(source,accession)
            JOIN annotation_equation r ON r.id=s.equation_id
            WHERE o.prior_id=? AND r.strict_structure ORDER BY s.source,s.accession""", (rid,)):
        status, detail = _publisher(db, source, json.loads(raw), key, pmf)
        if status == "exact_original":
            concrete = [(m, k, Fraction(q)) for m, k, q in json.loads(column)]
            if signature([(compounds[m][-1], k, q) for m, k, q in concrete]) is None:
                raise ValueError("Invalid R8 target: " + target)
            status, proof = _match(terms, concrete, compounds, modes, options)
            detail.update(alignment=proof)
            if status == "matched":
                matches[target, dump(proof["changes"])].append([source, sid])
        db.execute("INSERT INTO reconcile_origin VALUES(?,?,?,?,?,?)",
                   (rid, source, sid, target, status, dump(detail)))
    return matches

def _solute(db, source, code, role, node, graph, members, compounds):
    """One exact registry identity, or a reciprocal named primary accession."""
    from rdkit import Chem
    from .agd_ez_index import _composition

    f, z = node.get("formula"), node.get("charge")
    if not f or z is None or node.get("obsolete"):
        return None
    if source == "BiGG" and (node.get("xml_charge") != z or node.get("xml_formula") != f):
        return None
    if graph:
        if checked(node["smiles"], f, z) != graph:
            return None
        if graph == "[H+]" and not (source == "BiGG" and code.startswith("h_")
                or source == "ModelSEED" and code == "cpd00067"):
            return None
        return graph, {"record": code}
    if source == "BiGG" and code.endswith("_" + role):
        stem, field, owner = code[:-len(role)-1], "bigg.metabolite", "biggM:"
    elif source == "ModelSEED":
        stem, field, owner = code, "seed.compound", "seedM:"
    else:
        return None
    result = {}
    for mid in members:
        _, fn, zn, g = compounds[mid]
        if not g or z != zn or _composition(f) != _composition(fn) or checked(g, fn, zn) != g:
            continue
        record = db.execute("SELECT annotations FROM metabolite WHERE id=?", (mid,)).fetchone()
        if not record:
            continue
        refs = json.loads(record[0])["cross_references"]
        if stem not in refs.get(field, []):
            continue
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(g))
        claim = node.get("inchikey")
        keys = set(claim if isinstance(claim, list) else [claim] if claim else [])
        if not key or keys and keys != {key}:
            continue
        for mnx in refs.get("metanetx.chemical", []):
            row = db.execute("""SELECT graph,packet FROM annotation_molecule
                WHERE source='MNX' AND accession=? AND issue=''""", (mnx,)).fetchone()
            if not row or row[0] != g:
                continue
            meta = json.loads(row[1])
            if (meta.get("inchikey") != key or checked(meta["smiles"], fn, zn) != g
                    or _composition(meta["formula"]) != _composition(fn) or meta["charge"] != zn):
                continue
            if meta["preferred"] == owner + stem or keys == {key}:
                result[g] = dict(id=mid, mnx=mnx, preferred=meta["preferred"], key=key, identifier=stem)
    return next(iter(result.items())) if len(result) == 1 else None

def _pmf_projection(db, terms, modes, compounds, source, record, proton):
    if (source not in {"ModelSEED", "BiGG"} or record["issue"] or record.get("projection")
            or (source == "BiGG" and not record.get("xml_confirmed"))):
        return None
    issue, submitted = _typed_terms(record)
    if issue or len(terms) != len(submitted):
        return None
    concrete, witnesses = [], {}
    members = {m for m, k, q in terms if m not in modes}
    moved = []
    for m, k, q in terms:
        if modes.get(m) == "abstract_pmf":
            moved.append((k, q))
            concrete.append((proton, k, q))
        elif m in modes or compounds[m][-1] == "[H+]":
            return None
        else:
            concrete.append((m, k, q))
    if len({k for k, q in moved}) < 2 or sum(q for k, q in moved) or not members:
        return None
    raw = []
    for (code, role, value), (_, k, q) in zip(record["terms"], submitted, strict=True):
        row = db.execute("""SELECT graph,issue,packet FROM annotation_molecule
            WHERE source=? AND accession=?""", (source, code)).fetchone()
        if not row or row[1] not in {"", "missing_or_generic_structure"}:
            return None
        choice = _solute(db, source, code, str(role), json.loads(row[2]), row[0], members, compounds)
        if not choice:
            return None
        g, witnesses[code] = choice
        raw.append((g, k, q))
    target = signature([(compounds[m][-1], k, q) for m, k, q in concrete])
    if not target or target != signature(raw):
        return None
    return concrete, dict(original=record["terms"], witnesses=witnesses, key=_encode_key(target))

def _members(db, modes, compounds, extra):
    options = {mid: set() for mid in modes}
    reusable = set()
    for mid, graph in db.execute("""SELECT mid,smiles FROM expansion_molecule WHERE status='verified_member'
            UNION SELECT mid,smiles FROM variant_witness"""):
        options[mid].add(graph)
    for mid, items in sorted(extra.items()):
        _, f, z, old = compounds[mid]
        grouped = defaultdict(list)
        for row in items:
            graph = row["smiles"]
            if (not row["accession"] or not row["source"] or not graph or not row["proof"]
                    or checked(graph, f, z) != graph or old and not refines(old, graph)):
                raise ValueError("Invalid candidate graph for " + mid)
            grouped[graph].append(row)
        for g, evidence in sorted(grouped.items()):
            only = all(row["proof"]["member_only"] for row in evidence)
            if only:
                reusable.add((mid, g))
            db.execute("INSERT INTO reconcile_member VALUES(?,?,?,?)", (mid, g, dump(evidence), int(only)))
            options[mid].add(g)
    return options, reusable


class SourceColumns(Variants):
    prefix = "V9"

    def __init__(self, db, states):
        super().__init__(db, states)
        self.strict = defaultdict(list)
        self.materials = {m: (g, f, z) for m, (_, f, z, g) in self.compounds.items()}
        for rid, raw in db.execute("SELECT id,terms FROM annotation_equation WHERE strict_structure ORDER BY id"):
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            column = _column(terms, self.materials)
            if column:
                self.strict[column[0]].append((rid, terms, column))

    def _resolve(self, terms, multiple, name):
        # The old proton index cannot represent two different isomers with
        # the same formula in one compartment. Match *each* slot uniquely.
        for m, _, _ in terms:
            _, f, z, graph = self.compounds[m]
            self.materials[m] = graph, f, z
        left = _column(terms, self.materials)
        if (left and any(len(rows) > 1 for rows in left[2].values())
                and signature([(self.materials[m][0], k, q) for m, k, q in terms])):
            hits = {}
            for rid, _, right in self.strict.get(left[0], ()):
                proof = _prove(left, right, self.materials, self.materials, set())
                if proof and not any("tautomer" in edit for _, _, _, _, edit in proof["slots"]):
                    if not any(edit for _, _, _, _, edit in proof["slots"]):
                        return "identical", rid, proof
                    hits[rid] = proof
            if len(hits) == 1:
                rid, = hits
                return "proton_form", rid, hits[rid]
            if hits:
                return "multiple_equivalents", None, hits
        return super()._resolve(terms, multiple, name)

    def joint_stereo(self, rid, terms, modes, options, missing, originals):
        """Intersect the entire assignment space with registered strict columns.

        The inverse lookup also covers parents too large to enumerate. This
        proves a compatible structural instance, not the identity of the parent.
        """
        if not missing or any(modes[m] != "stereo" for m in missing):
            return 0
        left = _column(terms, self.materials)
        n = 0
        if left:
            for child, target, _ in self.strict.get(left[0], ()):
                status, info = _match(terms, target, self.compounds, modes, options)
                if status != "matched" or (child, dump(info["changes"])) in originals:
                    continue
                key = dict(target=child, changes=info["changes"])
                self.save(rid, "registered_stereo", key, child, "reused", info)
                n += 1
        return n

    def save(self, parent, method, choice, target, decision, proof):
        self.db.execute("INSERT INTO reconcile_trial VALUES(?,?,?,?,?,?)",
                        (parent, method, dump(choice), target, decision, dump(proof)))
        if target:
            self.db.execute("INSERT INTO expansion_instance VALUES(?,?,?,?,?)",
                            (parent, target, "r9_" + method + ":" + decision,
                             dump(dict(method=method, assignment=choice)), dump(proof)))

    def compare(self, rid, name, raw, lane, modes, options, reuse, trial):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        mids = {m for m, k, q in terms if m in modes}
        checks = {"structure": lambda: sorted(m for m in mids if not options[m]),
                  "stoichiometry": lambda: balance([(*self.compounds[m][1:3], q) for m, k, q in terms]),
                  "compartment": lambda: _choices(mids, self.compounds, options)}
        first = {"publisher": "structure", "stereo": "structure", "equivalence": "compartment"}.get(lane, lane)
        result = {key: checks[key]() for key in dict.fromkeys([first, *checks])}
        if result["stoichiometry"]:
            raise ValueError("Unbalanced R8 formula: " + rid)
        if not mids or not trial:
            return ("already_concrete" if not mids else "previous_child"), {}
        originals = origins(self.db, rid, terms, self.compounds, modes, options)
        for (target, change), evidence in originals.items():
            self.save(rid, "original", dict(target=target, changes=json.loads(change)),
                      target, "reused", dict(sources=evidence))

        joint = self.joint_stereo(rid, terms, modes, options, result["structure"], originals)
        exposures = Counter()
        if any(modes[m] == "abstract_pmf" for m in mids):
            for source, code, packet in self.db.execute("""
                    SELECT s.source,s.accession,s.packet FROM annotation_origin o
                    JOIN annotation_source s USING(source,accession) WHERE o.prior_id=?
                    AND s.decision='unresolved_compound' AND s.source IN ('BiGG','ModelSEED')
                    ORDER BY s.source,s.accession""", (rid,)):
                col = _pmf_projection(self.db, terms, modes, self.compounds, source, json.loads(packet),
                                      self.canonical["[H+]"])
                choice = dict(source=source, accession=code)
                if not col:
                    self.save(rid, "proton_source", choice, None, "no_reciprocal_column", {})
                    continue
                projected, proof = col
                reason, target, alignment = self._resolve(projected, False, name)
                proof.update(equivalence=alignment)
                self.save(rid, "proton_source", choice, target, reason, proof)
                exposures[reason] += 1
        groups, values = result["compartment"]
        if all(values):
            # A compound class may admit both anomers while the registered
            # enzyme only admits one. Keep every combination addressable;
            # require a separately observed column to promote any such choice.
            multiple = any(len(v) > 1 for v in values)
            for choice in _assignments(groups, values):
                restrict = multiple or any(pair in reuse for pair in choice.items())
                ids = {m: self._member(m, g) for m, g in choice.items()}
                projected = [(ids.get(m, m), k, q) for m, k, q in terms]
                if balance([(*self.compounds[m][1:3], q) for m, _, q in projected]):
                    raise ValueError("Unbalanced R9 projection")
                reason, target, proof = self._resolve(projected, restrict, name)
                audit = dict(assignment_id="A9_" + digest([rid, choice])[:24],
                             terms=encode([(self.compounds[m][3], k, q) for m, k, q in projected]),
                             multiple=multiple, reuse_only=restrict, equivalence=proof)
                self.save(rid, "structure", choice, target, reason, audit)
                exposures[reason] += 1
        accepted = bool(originals or joint) or any(exposures[k] for k in ("new_instance", "identical", "proton_form"))
        status = "linked" if accepted else "missing_member" if result["structure"] else "no_joint_identity"
        return status, dict(missing=result["structure"], originals=len(originals), joint=joint, checks=dict(exposures))


def build_instances(db, modes, groups, routes, extra):
    db.executescript(_SCHEMA)
    with rdBase.BlockLogs():
        children = SourceColumns(db, modes)
        options, reuse = _members(db, modes, children.compounds, extra)
        inputs = list(db.execute("""SELECT r.id,r.name,r.terms,d.status FROM annotation_equation r
            LEFT JOIN variant_decision d ON d.equation_id=r.id ORDER BY r.id"""))
        if len(inputs) != len(groups):
            raise ValueError("Incomplete R8 source catalogue")
        for rid, name, raw, old in inputs:
            profile = groups[rid]
            lane, prompt, _ = routes[profile]
            decision, proof = children.compare(rid, name, raw, lane, modes, options, reuse,
                                               old in {"missing_member", "no_joint_identity"})
            db.execute("INSERT INTO reconcile_decision VALUES(?,?,?,?,?,?)",
                       (rid, profile, lane, prompt, decision, dump(proof)))
    return dict(decisions=dict(db.execute("SELECT decision,count(*) FROM reconcile_decision GROUP BY 1")),
                trials=dict(db.execute("""SELECT method||':'||decision,count(*)
                    FROM reconcile_trial GROUP BY 1""")),
                registered=dict(db.execute("SELECT decision,count(*) FROM reconcile_origin GROUP BY 1")))
