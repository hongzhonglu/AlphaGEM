"""Read-only dual Rhea witnesses for a generic A/AH2 pair and explicit flavins.

Both independent, direction-complete parent edges are mandatory. The witness
does not assign an EC or claim a free carrier, terminal acceptor, or activity.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from rdkit import Chem, rdBase

from . import agd_direct_scope as direct
from . import agd_parent_evidence as evidence
from . import agd_shared_group as shared
from .agd_clause_sources import _terms
from .agd_formula_join import balance
from .agd_reconcile_ec import _PAIRS


# Chemical types, not accession or EC rules. Other families require separate
# chemistry and are not inferred by analogy to the protonation of flavins.
_A, _AH2, _H = "CHEBI:13193", "CHEBI:17499", "CHEBI:15378"
_FLAVINS = {name: _PAIRS[name] for name in ("FAD", "FMN")}


def _group(root):
    groups = defaultdict(dict)
    for parent, child, sign in evidence._edges(root):
        if (not child["complete_structure"] or child["ec"] or child["chemistry_issues"]
                or any(row["rhea_status"] != "Approved" or row["source_transport"]
                       or row["known_source_locations"] or not row["source_balance"]
                       or row["source_parse_issues"] for row in (parent, child))):
            continue
        mids = {t["accession"] for t in child["participants"]}
        if not any({ox, red, _H} <= mids for ox, red in _FLAVINS.values()):
            continue
        code, ancestor = child["master_id"], parent["master_id"]
        if ancestor in groups[code]:
            raise ValueError("Repeated carrier parent: " + ancestor)
        groups[code][ancestor] = parent, child, sign
    for group in groups.values():
        for outer, inner, sign in group.values():
            if not {_A, _AH2} <= {t["accession"] for t in outer["participants"]}:
                continue
            for alt, other, orientation in group.values():
                mids = {t["accession"] for t in alt["participants"]}
                if alt["master_id"] == outer["master_id"] or other != inner or alt["ec"]:
                    continue
                for name, (ox, red) in _FLAVINS.items():
                    if {ox, red, _H} <= mids:
                        yield outer, inner, sign, alt, orientation, name


def _links(source, parent, sign):
    left, right = (r["direction_aliases"] for r in (source, parent))
    if (sign not in (-1, 1) or len(left) != 4 or len(right) != 4 or len(set(left + right)) != 8
            or left[0] != source["master_id"] or right[0] != parent["master_id"]):
        raise ValueError("Incomplete direct edge")
    order = [0, 1, 2, 3] if sign == 1 else [0, 2, 1, 3]
    return [[left[i], right[j]] for i, j in enumerate(order)]


def _column(db, row, owl, sign):
    packet = evidence._packet(db, row["master_id"], row)
    if packet != direct._rhea_record(row, packet["raw_refs"]) or packet["replacements"]:
        raise ValueError("Changed direct source: " + row["master_id"])
    items = {}
    for term in row["participants"]:
        cid = term["accession"]
        node = direct._material(db, "Rhea", cid)
        entry = owl[cid]
        g, f, z, key = (node[k] for k in ("smiles", "formula", "charge", "inchikey"))
        if (not g or cid in items or f != term["formula"] or str(z) != term["charge"]
                or key != (term["inchikey"] or "") or entry.get("smiles_string") != g
                or direct._composition(entry["generalized_empirical_formula"]) != direct._composition(f)
                or (cid != _A and int(entry["charge"]) != z)):
            raise ValueError("Unverified class participant: " + cid)
        if key:
            g = direct._graph(g, f, z)
            if not g or not direct._same_owl(entry, g, f, z, key):
                raise ValueError("Unverified full ChEBI key: " + cid)
        items[cid] = dict(graph=g, formula=f, charge=z, inchikey=key,
                          q=int(sign * Fraction(term["signed_coefficient"])))
        if abs(Fraction(term["signed_coefficient"])) != 1:
            raise ValueError("Expected signed unit stoichiometry")
    if balance([(v["formula"], v["charge"], v["q"]) for v in items.values()]):
        raise ValueError("Unbalanced full column")
    return items


def _ledger(primary, child, alternate, name):
    ox, red = _FLAVINS[name]
    fixed = {k: v for k, v in primary.items() if k not in (_A, _AH2)}
    expected = {_A: ("*", Counter(R=1)), _AH2: ("*([H])[H]", Counter(H=2, R=1))}
    for k, (g, formula) in expected.items():
        v = primary[k]
        if (v["graph"] != g or direct._composition(v["formula"]) != formula
                or v["charge"] or v["inchikey"]):
            return
    if (len(fixed) != 2 or set(child) != fixed.keys() | {ox, red, _H}
            or any(child[k] != v for k, v in fixed.items()) or {v["q"] for v in fixed.values()} != {-1, 1}
            or any(child[k] != alternate.get(k) for k in (ox, red, _H))
            or any(not v["inchikey"] for v in child.values())):
        return
    a, b, h = child[ox], child[red], child[_H]
    if (primary[_A]["q"] != a["q"] or primary[_AH2]["q"] != b["q"]
            or a["q"] + b["q"] or a["q"] != h["q"] or abs(a["q"]) != 1
            or (h["graph"], h["formula"], h["charge"]) != ("[H+]", "H", 1)):
        return
    # The two parent slots carry a net gain of H2 and no charge. In the
    # explicit source, count the signed stand-alone proton on its actual side.
    atoms = direct._composition(b["formula"]).copy()
    atoms.subtract(direct._composition(a["formula"]))
    shift = b["charge"] - a["charge"]
    extra = -h["q"] * b["q"]
    if (dict((k, x) for k, x in atoms.items() if x) != {"H": 2 + extra}
            or shift != extra or atoms["H"] - extra != 2 or shift - extra):
        return
    return dict(pair=name, oxidized=ox, reduced=red, proton=_H, fixed=sorted(fixed),
                delta_h=atoms["H"], delta_charge=shift, signed_proton=h["q"],
                oxidized_to_reduced_protons=extra, net_h=atoms["H"] - extra, net_charge=shift - extra,
                reverse_net_h=extra - atoms["H"], reverse_net_charge=extra - shift)


def _stereo(alt, child, children):
    """A broad unresolved alpha center may only narrow along a named OWL edge."""
    same = {k for k, v in alt.items() if child.get(k) == v}
    left, right = alt.keys() - same, child.keys() - same
    if len(left) != 1 or len(right) != 1:
        return
    p, = left
    c, = right
    a, b = alt[p], child[c]
    if (c not in children.get(p, ()) or not a["inchikey"] or not b["inchikey"]
            or any(a[k] != b[k] for k in ("formula", "charge", "q"))):
        return
    mol = Chem.MolFromSmiles(b["graph"])
    candidates = []
    for atom in mol.GetAtoms():
        tag = atom.GetChiralTag()
        if tag not in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            continue
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        projected = Chem.MolToSmiles(mol)
        atom.SetChiralTag(tag)
        if projected == a["graph"] and Chem.MolToSmiles(mol) == b["graph"]:
            candidates.append(dict(parent=p, child=c, atom=atom.GetIdx(), tag=str(tag),
                                   mode="explicit_chebi_subclass_one_center", preserved=sorted(same)))
    return candidates[0] if len(candidates) == 1 else None


def collect(root, db):
    """Return (child master, generic parent master) -> chemical evidence only."""
    root = Path(root)
    direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    triples = list(_group(root))
    wanted = {t["accession"] for primary, child, _, alt, _, _ in triples
              for row in (primary, child, alt) for t in row["participants"]}
    owl, children = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), wanted)
    results = {}
    with rdBase.BlockLogs():
        for primary, child, sign, alt, other_sign, name in triples:
            code, parent = child["master_id"], primary["master_id"]
            broad = _column(db, primary, owl, sign)
            alternate = _column(db, alt, owl, other_sign)
            concrete = _column(db, child, owl, 1)
            terms, issue = _terms(db, child, owl, {})
            if issue or not all(direct._strict(t["graph"], t["formula"], t["charge"],
                                               t["inchikey"]) == t["graph"] for t in terms):
                raise ValueError("Child lacks a complete stereochemical graph: " + code)
            ledger = _ledger(broad, concrete, alternate, name)
            if not ledger:
                continue
            match = shared.check(db, alt, child, other_sign) or _stereo(alternate, concrete, children)
            if not match:
                continue
            if (code, parent) in results:
                raise ValueError("Ambiguous second parent: " + code)
            results[code, parent] = dict(
                mode="dual_direct_carrier_edge", source=code, parent=parent, sign=sign,
                direction_links=_links(child, primary, sign), carrier_parent=alt["master_id"],
                carrier_sign=other_sign, carrier_direction_links=_links(child, alt, other_sign),
                carrier_equation=alt["equation"], carrier_match=match, ledger=ledger,
                shared_primary_pmids=sorted(set(primary["pmids"]) & set(child["pmids"])),
                shared_carrier_pmids=sorted(set(alt["pmids"]) & set(child["pmids"])),
                primary_terms=broad, carrier_terms=alternate, child_terms=concrete,
                orientation="all_terms_in_child_direction", rdf_sha256=direct._RDF_SHA,
                chebi_sha256=direct._CHEBI_SHA, scope="chemical_class_only",
                terminal_acceptor_inferred=False, free_carrier_inferred=False,
                specific_activity_inferred=False, assay_direction=None, flux_transfer=False)
    return results
