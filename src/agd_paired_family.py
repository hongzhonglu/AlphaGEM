"""Read-only expansion of paired Rhea repeat slots against fixed, witnessed forms.

A recorded instance is a chemical column only. No transfer of catalytic
specificity, directions, bounds, or assignments from a parent is implied.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import html
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions

from . import agd_broad_scope as broad
from . import agd_clause_graph as graph
from . import agd_clause_repeat as repeat
from . import agd_clause_sources as sources
from . import agd_direct_scope as direct
from .agd_acid_scope import _one_anomer
from .agd_ez_index import _composition
from .agd_formula_join import balance, signature
from .agd_union_catalogue import _encode_key
from .agd_union_mnx import _rhea_record


def _indices(root, repeats):
    """Bind n and n+1 to their own RDF slots, never by a name prefix alone."""
    rows = {}
    with gzip.open(direct._check(root / repeat._RDF_FILE, repeat._RDF_SHA), "rt") as stream:
        for line in stream:
            match = re.search(r"<rh:accession>(POLYMER:\d+)</rh:accession>", line)
            if not match:
                continue
            lines = []
            for line in stream:
                if line.startswith("</rdf:Description>"):
                    break
                lines.append(line)
            text = "".join(lines)
            codes = re.findall(r'<rh:underlyingChebi rdf:resource="[^"]+/CHEBI_(\d+)"/>', text)
            bases = [mid for mid, r in repeats.items() if codes == [r["cid"].split(":")[1]]]
            if not bases:
                continue
            base, = bases
            indices = re.findall(r"<rh:polymerizationIndex>([^<]+)</rh:polymerizationIndex>", text)
            if indices not in (["n"], ["n+1"]):
                continue
            offset = int(indices == ["n+1"])
            mid = match[1]
            if mid in rows or (mid == base) != (offset == 0):
                raise ValueError("Conflicting Rhea repeat index: " + mid)
            fields = {}
            for key in ("name", "formula", "charge"):
                value, = re.findall(f"<rh:{key}>(.+?)</rh:{key}>", text)
                fields[key] = html.unescape(value)
            origin = repeats[base]
            if (fields["name"] != f"{origin['state']} {repeat._FAMILY}({indices[0]})"
                    or any(fields[k] != origin[k].replace(">n<", f">{indices[0]}<")
                           for k in ("formula", "charge"))):
                raise ValueError("Changed polymer specification: " + mid)
            rows[mid] = dict(base=base, offset=offset, **fields)
    if not repeats.keys() <= rows.keys():
        raise ValueError("Missing Rhea polymer definition")
    return rows


def _lengths(pair, indices, repeats):
    """The two slots share an index, not necessarily a molecular length."""
    if len(pair) != 2 or sum(Fraction(p["signed_coefficient"]) for p in pair):
        raise ValueError("Uncoupled Rhea repeat slots")
    slots = [indices[p["accession"]] for p in pair]
    for p, slot in zip(pair, slots, strict=True):
        if any(p[k] != slot[k] for k in ("formula", "charge", "name")):
            raise ValueError("Rhea repeat metadata mismatch")
    a, b = slots
    if a["base"] == b["base"]:
        if {a["offset"], b["offset"]} != {0, 1}:
            raise ValueError("Missing adjacent-length witness")
    elif a["offset"] or b["offset"]:
        raise ValueError("Unpaired redox lengths")
    return sorted(set.intersection(*[{n - s["offset"] for n in repeats[s["base"]]["forms"]
                                     if n > s["offset"]} for s in slots]))


def _molecule(mid, name, form, source, **evidence):
    item = {k: form[k] for k in ("formula", "charge", "graph", "inchikey")}
    if (not name or not item["inchikey"] or not item["graph"]
            or direct._strict(item["graph"], item["formula"], item["charge"], item["inchikey"]) != item["graph"]):
        raise ValueError("Unverified concrete graph: " + mid)
    return dict(mid=mid, name=name, source=source, evidence=evidence, **item)


def _length_form(slot, n, repeats):
    base, length = slot["base"], n + slot["offset"]
    origin = repeats[base]
    form = origin["forms"][length]
    profile = re.fullmatch(r"([A-Za-z0-9]+)\((" + repeat._UNIT + r")\)" + repeat._N, origin["formula"])
    charge = re.fullmatch(r"\((-?\d+)\)\(-1\)" + repeat._N, origin["charge"])
    if not profile or not charge or length < 1:
        raise ValueError("Invalid repeat definition: " + base)
    counts = _composition(profile[1]) + Counter({e: length * v for e, v in _composition(profile[2]).items()})
    if _composition(form["formula"]) != counts or int(charge[1]) - length != form["charge"]:
        raise ValueError("Conflicting finite formula or charge: " + base)
    name = f"{origin['state']} {repeat._FAMILY}({length})"
    return _molecule(f"{base}[{length}]", name, form, "Rhea/ChEBI", length=length, polymer=base,
                     chebi=origin["cid"], structure_id=origin.get("structure_id"),
                     authority=form.get("evidence"), index_offset=slot["offset"])


def _members(family, ontology, by_graph):
    """Use strictly witnessed direct OWL children, whether or not already in AGD."""
    owl, children = ontology
    for cid in sorted(children.get(family, ())):
        row = owl[cid]
        f, z, key, raw = (row.get(k) for k in (
            "generalized_empirical_formula", "charge", "inchi_key_string", "smiles_string"))
        if not key or not row["names"] or not raw or "*" in raw:
            continue
        g = direct._strict(raw, f, z, key)
        if not g or not direct._same_owl(row, g, f, int(z), key):
            continue
        known = [m for m, formula, charge, _ in by_graph.get(g, ())
                 if charge == int(z) and _composition(formula) == _composition(f)]
        name = min(row["names"], key=lambda s: (len(s), s))
        yield _molecule(cid, name, dict(formula=f, charge=int(z), graph=g, inchikey=key),
                        "ChEBI", parent=family, member=cid, registered=known,
                        owl_sha256=direct._CHEBI_SHA, relation="rdfs:subClassOf")


# An ordered pair of source drawings determines the permissible local edit.
# Require complete recovery in both directions, including every substituent.
_REDOX = {
    ("*c1c(*)c(O)c(*)c(*)c1O", "*C1=C(*)C(=O)C(*)=C(*)C1=O"): (
        "[OH:1][c:2]1[c:3][c:4][c:5]([OH:6])[c:7][c:8]1",
        "[O:1]=[C:2]1[C:3]=[C:4][C:5](=[O:6])[C:7]=[C:8]1"),
    ("*C(*)O", "*C(*)=O"): ("[#6:1][CH:2]([OH:3])[#6:4]", "[#6:1][CH0:2](=[OH0:3])[#6:4]"),
}


def _replay(start, end, left, right, restore_carbon=False):
    """Require a unique edited site yielding the independently fixed full graph."""
    reaction = rdChemReactions.ReactionFromSmarts(left + ">>" + right)
    sites = set()
    for product, in reaction.RunReactants((Chem.MolFromSmiles(start),)):
        if Chem.SanitizeMol(product, catchErrors=True):
            continue
        edited = {a.GetIntProp("old_mapno"): a for a in product.GetAtoms() if a.HasProp("old_mapno")}
        if restore_carbon:
            # A carbonyl cannot encode the starting alcohol's tetrahedral tag.
            # Restore only this ONE centre from the independently published graph.
            center = edited[2]
            saved = Chem.ChiralType
            options = (saved.CHI_UNSPECIFIED, saved.CHI_TETRAHEDRAL_CW, saved.CHI_TETRAHEDRAL_CCW)
            for tag in options:
                center.SetChiralTag(tag)
                if Chem.MolToSmiles(product) == end:
                    break
            else:
                continue
        if Chem.MolToSmiles(product) == end:
            # Symmetries may give duplicate RDKit mappings of the same site.
            ids = (2,) if len(edited) == 4 else (2, 5)
            sites.add(tuple(sorted(edited[i].GetIntProp("react_atom_idx") for i in ids)))
    return len(sites) == 1


def _paired(a, b, pattern):
    if (b["charge"] != a["charge"] or
            _composition(b["formula"]) + Counter(H=2) != _composition(a["formula"])):
        return False
    left, right = pattern
    return (_replay(a["graph"], b["graph"], left, right)
            and _replay(b["graph"], a["graph"], right, left, restore_carbon="[CH0:2]" in right))


def _fixed(db, participants, ontology, by_graph):
    """Resolve fixed terms, one free anomer or a pair of coupled R classes."""
    owl, children = ontology
    selected, variable, issues = {}, [], []
    for p in participants:
        mid = p["accession"]
        if not mid.startswith("CHEBI:") or not p.get("formula") or p.get("charge") is None:
            issues.append(dict(mid=mid, name=p["name"], reason="missing_concrete_participant"))
            continue
        raw = direct._material(db, "Rhea", mid)
        if re.search(r"R(?![a-z])", p["formula"]):
            entry = owl.get(mid, {})
            if (not raw.get("smiles") or raw["smiles"] != entry.get("smiles_string")
                    or raw["formula"] != p["formula"] or raw["formula"] != entry.get("generalized_empirical_formula")
                    or str(raw["charge"]) != p["charge"] or p["charge"] != entry.get("charge")):
                issues.append(dict(mid=mid, reason="unverified_generic_class"))
                continue
            template = Chem.MolToSmiles(Chem.MolFromSmiles(raw["smiles"]))
            variable.append((p, template))
            continue
        rows, issue = sources._terms(db, dict(participants=[p]), owl, {})
        if issue:
            issues.append(dict(mid=mid, reason="unverified_fixed_participant"))
            continue
        row = rows[0]
        g = row["graph"]
        if direct._strict(g, row["formula"], row["charge"], row["inchikey"]) == g:
            selected[mid] = _molecule(mid, p["name"], row, "Rhea/ChEBI", chebi=mid)
            continue
        choices = []
        for member in _members(mid, ontology, by_graph):
            sites = _one_anomer(g, member["graph"])
            if sites and direct._member(raw, mid, member["mid"], member["graph"], owl):
                member["evidence"]["anomer_sites"] = sites
                choices.append(member)
        if choices:
            variable.append((p, choices))
        else:
            issues.append(dict(mid=mid, name=p["name"], reason="unspecified_stereo_without_verified_member"))
    if issues:
        return [], issues
    if not variable:
        return [("fixed", selected)], []
    if len(variable) == 1 and isinstance(variable[0][1], list):
        p, choices = variable[0]
        return [("anomer", {**selected, p["accession"]: item}) for item in choices], []
    if len(variable) == 2 and all(isinstance(v, str) for _, v in variable):
        (a, x), (b, y) = sorted(variable, key=lambda item: Fraction(item[0]["signed_coefficient"]))
        pattern = _REDOX.get((x, y))
        if pattern and Fraction(a["signed_coefficient"]) == -Fraction(b["signed_coefficient"]):
            left, right = a["accession"], b["accession"]
            lhs = list(_members(left, ontology, by_graph))
            rhs = list(_members(right, ontology, by_graph))
            pairs = [("paired_class", {**selected, left: u, right: v}) for u in lhs for v in rhs
                     if _paired(u, v, pattern)]
            if pairs:
                return pairs, []
            return [], [dict(reason="no_reversible_member_pair", slots=[left, right],
                             registered_members=[len(lhs), len(rhs)])]
    return [], [dict(reason="uncoupled_generic_classes", slots=[p["accession"] for p, _ in variable])]


def _variants(row):
    """A single unresolved tetrahedral carbon; keep every other atom and bond."""
    mol = Chem.MolFromSmiles(row["graph"])
    sites = [s for s in Chem.FindPotentialStereo(mol) if s.specified != Chem.StereoSpecified.Specified]
    if len(sites) != 1 or sites[0].type != Chem.StereoType.Atom_Tetrahedral:
        return []
    atom = mol.GetAtomWithIdx(sites[0].centeredOn)
    if atom.GetAtomicNum() != 6:
        return []
    results = []
    for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
        atom.SetChiralTag(tag)
        g = Chem.MolToSmiles(mol)
        key = Chem.MolToInchiKey(mol)
        if direct._strict(g, row["formula"], row["charge"], key) != g:
            return []
        form = dict(row, graph=g, inchikey=key)
        results.append(_molecule("hypothesis:" + key, f"Unassigned stereoisomer of {row['mid']}", form,
                                 "stereo_hypothesis", parent=row["mid"], original_graph=row["graph"],
                                 center=atom.GetIdx(), tag=str(tag), published=False))
    return results


def _toggle_nh(g):
    """Reversible two-N ring redox; outside the ring no atom or bond is edited."""
    mol = Chem.MolFromSmiles(g)
    atoms = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 7]
    if (len(atoms) != 2 or len({a.GetTotalNumHs() for a in atoms}) != 1
            or any(not a.IsInRing() or a.GetDegree() != 2 or a.GetFormalCharge()
                   or a.GetTotalNumHs() > 1 for a in atoms)):
        return None
    for atom in atoms:
        h = atom.GetTotalNumHs()
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(1 - h)
        atom.SetIsAromatic(True)
        for bond in atom.GetBonds():
            bond.SetBondType(Chem.BondType.AROMATIC)
            bond.SetIsAromatic(True)
    return None if Chem.SanitizeMol(mol, catchErrors=True) else Chem.MolToSmiles(mol)


def _hypotheses(db, other, owl, repeats, issues):
    if (len(issues) != 2 or any(i["reason"] != "unspecified_stereo_without_verified_member" for i in issues)):
        return []
    rows, issue = sources._terms(db, dict(participants=other), owl, repeats)
    if issue:
        return []
    slots = {i["mid"] for i in issues}
    first, second = [r for r in rows if r["mid"] in slots]
    if Fraction(first["q"]) + Fraction(second["q"]):
        return []
    common = {p["accession"]: _molecule(p["accession"], p["name"], row, "Rhea/ChEBI", chebi=row["mid"])
              for p, row in zip(other, rows, strict=True) if row["mid"] not in slots}
    pairs = [{**common, first["mid"]: a, second["mid"]: b}
             for a in _variants(first) for b in _variants(second)
             if _toggle_nh(a["graph"]) == b["graph"] and _toggle_nh(b["graph"]) == a["graph"]]
    if len(pairs) == 2 and all(len({p[m]["inchikey"] for p in pairs}) == 2 for m in slots):
        return pairs
    return []


def _column(code, record, n, selected, mode, indices, repeats):
    terms = []
    for p in record["participants"]:
        mid = p["accession"]
        if p.get("location") or not Fraction(p["signed_coefficient"]):
            raise ValueError("Unresolved compartment or stoichiometry: " + code)
        if mid in indices:
            slot = indices[mid]
            item = _length_form(slot, n, repeats)
            if slot["offset"]:
                mode = "elongation"
        else:
            item = selected[mid]
        terms.append(dict(item, parent_mid=mid, q=p["signed_coefficient"], role=0))
    delta = balance([(t["formula"], t["charge"], Fraction(t["q"])) for t in terms])
    sig = signature([(t["graph"], t["role"], Fraction(t["q"])) for t in terms])
    if delta or not sig:
        raise ValueError(f"Invalid complete equation: {code}/{n} {delta}")
    return dict(accession=code, equation=record["equation"], n=n, basis=mode,
                chemical_key=_encode_key(sig), terms=terms, represented_by=[], related_by=[], proofs={})


def _representatives(db, nodes, instances):
    """Only equal complete keys mean reuse. H/Q relations are separate evidence."""
    changes = {(r, m): g for r, m, g in db.execute("SELECT * FROM broad_active_repair")}
    columns, exact = defaultdict(list), defaultdict(list)
    for item in instances:
        columns[graph.index(item["terms"])].append(item)
        exact[item["chemical_key"]].append(item)
    for rid, raw, key in db.execute("""SELECT id,terms,chemical_key FROM replay_equation
            WHERE partition='metabolic' AND strict_structure ORDER BY id"""):
        targets = broad._scoped_slots(rid, json.loads(raw), nodes, changes)
        possible = columns.get(graph.index(targets), [])
        if not possible and key not in exact:
            continue
        sig = signature([(t["graph"], t["role"], Fraction(t["q"])) for t in targets])
        if not sig or _encode_key(sig) != key:
            raise ValueError("Changed representative: " + rid)
        for item in exact.get(key, ()):
            item["represented_by"].append(rid)
            item["proofs"][rid] = dict(mode="same_chemical_key", chemical_key=key)
        for item in possible:
            if key == item["chemical_key"]:
                continue
            proof = graph.align(item["terms"], targets)
            if proof:
                item["related_by"].append(rid)
                item["proofs"][rid] = dict(mode="protonation_relation", chemical_key=key, alignment=proof)


def _registry(nodes, instances):
    candidates = defaultdict(list)
    for m, (g, f, z, _) in sorted(nodes.items()):
        if g and f and z is not None:
            candidates[graph.heavy(f)].append((m, g, f, z))

    @lru_cache(None)
    def find(g, f, z):
        same, links = [], []
        for mid, other, formula, charge in candidates.get(graph.heavy(f), ()):
            if direct._strict(other, formula, charge) != other:
                continue
            if other == g and charge == z and _composition(formula) == _composition(f):
                same.append(mid)
            elif graph.transfer(g, other):
                links.append(mid)
        return same, same + links

    for item in instances:
        for term in item["terms"]:
            term["exact"], term["registered"] = find(term["graph"], term["formula"], term["charge"])


def _review(root, db, repeats):
    indices = _indices(root, repeats)
    packets = {}
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND packet LIKE '%POLYMER:%' ORDER BY accession"""):
        packet = json.loads(raw)
        if any(m in repeats for m, _, _ in packet["terms"]):
            packets[code] = packet
    if len(packets) != 19:
        raise ValueError("Unexpected Rhea 143 paired-family cohort")
    records, _ = direct._originals(root, db, set(packets))
    wanted = {p["accession"] for row in records.values() for p in row["participants"]}
    ontology = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), wanted)
    nodes = {m: (g, f, z, n) for m, n, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    by_graph = defaultdict(list)
    for m, (g, f, z, name) in sorted(nodes.items()):
        if g:
            by_graph[g].append((m, f, z, name))
    instances, decisions, hypotheses = [], [], []
    for code, packet in sorted(packets.items()):
        record = records[code]
        if (packet != _rhea_record(record, packet["raw_refs"]) or packet["issue"]
                or packet["transport"] or packet["replacements"]):
            raise ValueError("Unexpected Rhea origin: " + code)
        pair, other = [], []
        for p in record["participants"]:
            (pair if p["accession"] in indices else other).append(p)
        lengths = _lengths(pair, indices, repeats)
        combos, issues = _fixed(db, other, ontology, by_graph)
        if not lengths:
            issues.append(dict(reason="no_joint_witness_length"))
        rows = [_column(code, record, n, selected, mode, indices, repeats)
                for n in lengths for mode, selected in combos]
        if len({row["chemical_key"] for row in rows}) != len(rows):
            raise ValueError("Ambiguous class members: " + code)
        extra = [_column(code, record, n, selected, "stereo_hypothesis", indices, repeats)
                 for selected in _hypotheses(db, other, ontology[0], repeats, issues) for n in lengths]
        if extra:
            hypotheses.extend(extra)
            issues.append(dict(reason="unpublished_paired_stereochemistry", hypotheses=len(extra)))
        decisions.append(dict(accession=code, equation=record["equation"], lengths=lengths,
                              original_terms=record["participants"], instances=len(rows), hypotheses=len(extra),
                              status="verified_structure" if rows else "not_instantiated", issues=issues))
        instances.extend(rows)
    from . import agd_paired_member
    names = agd_paired_member.apply(root, instances)
    _registry(nodes, instances)
    _representatives(db, nodes, instances)
    stats = dict(hypotheses=len(hypotheses), origins=len(records), verified=sum(bool(d["instances"]) for d in decisions),
                 instances=len(instances), represented=sum(bool(x["represented_by"]) for x in instances),
                 related=sum(bool(x["related_by"]) for x in instances),
                 basis=dict(Counter(x["basis"] for x in instances)),
                 issues=dict(Counter(i["reason"] for d in decisions for i in d["issues"])))
    stats["member_names"] = len(names)
    return dict(instances=instances, hypotheses=hypotheses, decisions=decisions, stats=stats)


def review(root, db, repeats=None):
    """Return JSON-ready read-only evidence from all paired Rhea originals, including unlabelled ones."""
    if repeats is None:
        from .agd_paired_authority import load
        repeats = load(root)
    with rdBase.BlockLogs():
        return _review(Path(root), db, repeats)
