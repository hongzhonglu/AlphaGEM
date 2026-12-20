"""Read-only two-edge audit for an explicit flavin path.

Input: one agd_class_paths.audit() info record (already pinned RDF and OWL).
check returns only an in-scope class witness. explain also exposes a structural
veto. Neither rewrites a source, promotes a reaction nor infers a carrier role.
"""
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from . import agd_carrier_edges as flavin
from . import agd_direct_scope as direct
from . import agd_shared_group as shared
from .agd_formula_join import balance


_A, _AH2, _H = flavin._A, flavin._AH2, flavin._H
_OX, _RED = flavin._FLAVINS["FAD"]
_FIXED = {_OX, _RED, _H}
_CORES = {-1: "*[C@@H](O)C(=O)[O-]", 1: "*C(=O)C(=O)[O-]"}
_VETO = "Branching in a substrate at the C-3 position results in loss of activity."
_NOTES = ("Has broad substrate specificity, with 2-oxo-monocarboxylates and "
          "2-oxo-dicarboxylates acting as substrates.", _VETO,
          "The enzyme from Proteus sp. is inactivated by oxygen.")


def _column(db, node, sign):
    """Re-read every signed source term in the orientation of the ancestor."""
    code = node["id"]
    sources = db.execute("SELECT equation_id,packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                         (code,)).fetchall()
    if len(sources) != 1 or (sources[0][0] or "") != node["equation_id"]:
        return
    packet = json.loads(sources[0][1])
    if (packet["id"] != code or packet["source"] != "Rhea" or packet["status"] != "Approved"
            or packet["issue"] or packet["transport"] or packet["replacements"]
            or packet["equation"] != node["equation"] or packet["direction_aliases"] != node["direction_aliases"]
            or packet["terms"] != node["signed_terms"] or packet.get("source_terms", packet["terms"]) != packet["terms"]
            or node["issues"] or node["transport"] or not node["source_balance"] or node["status"] != "Approved"):
        return
    terms = {}
    for cid, role, amount in packet["terms"]:
        if cid in terms or role != "0" or amount not in ("-1", "1"):
            return
        row = direct._material(db, "Rhea", cid)
        g, f, z, key = (row[k] for k in ("smiles", "formula", "charge", "inchikey"))
        if cid in (_A, _AH2):
            # Pinned OWL has no formal charge on abstract A. Never supply it
            # as a concrete charge: use Rhea's own neutral placeholder pair.
            if key or z != 0 or (g, f) != (("*", "R") if cid == _A else ("*([H])[H]", "H2R")):
                return
        elif key:
            g = direct._strict(g, f, z, key)
        else:
            g = shared._pattern(row)
        if not g:
            return
        terms[cid] = dict(q=sign * int(amount), graph=g, formula=f, charge=z, inchikey=key)
    if (len({t["graph"] for t in terms.values()}) != len(terms)
            or balance([(v["formula"], v["charge"], v["q"]) for v in terms.values()])):
        return
    return terms


def _path(info):
    if (len(info["paths"]) != 1 or info["identity_issue"] or info["registered_sign"] not in (-1, 1)
            or info["eligibility"] or info["source_ec"] or info["intermediate_conflicts"] or info["nearer_conflicts"]
            or info["adverse"] or info["prior_link"] or info["represented_by"] or info["direct_edge"]
            or info["relation"] != "rdfs:subClassOf"):
        return
    path, = info["paths"]
    nodes, chain, links = info["nodes"], path["chain"], path["links"]
    if (len(chain) != 3 or len(links) != 2 or len(set(chain)) != 3 or set(chain) != nodes.keys()
            or path["issues"] or path["shadow"] or path["divergent"] or path["sign"] != info["sign"]
            or [chain[0], chain[-1]] != [info["source"], info["parent"]]):
        return
    c, m, p = [nodes[k] for k in chain]
    if ([n["id"] for n in (c, m, p)] != chain or c["equation_id"] != path["rid"]
            or c["equation"] != info["equation"] or p["equation"] != info["parent_equation"]
            or c["unverified_drawings"] or m["unverified_drawings"] or p["unverified_drawings"] != [_A]
            or path["unverified_drawings"] != {p["id"]: [_A]} or c["classification"] or m["classification"]
            or p["current_clauses"] != info["current_clauses"] or info["ec"] not in p["current_clauses"]):
        return
    for i, link in enumerate(links):
        a, b = chain[i:i+2]
        x, y = (dict(nodes[n], master_id=n) for n in (a, b))
        if (link["child"] != a or link["parent"] != b or link["sign"] not in (-1, 1)
                or link["direction_links"] != flavin._links(x, y, link["sign"])):
            return
    if links[0]["sign"] * links[1]["sign"] == path["sign"]:
        return path, c, m, p


def _site(graph, cut):
    """Trace C1-C2-C3 in the full graph. Ignore branches beyond C3."""
    mol = Chem.MolFromSmiles(graph)
    pattern = Chem.MolFromSmarts("[O-]-[C;X3](=O)-[C]-[C;X4;!R;+0]")
    hits = []
    for _, c1, _, c2, c3 in mol.GetSubstructMatches(pattern):
        if mol.GetBondBetweenAtoms(c2, c3).GetIdx() != cut:
            continue
        root = mol.GetAtomWithIdx(c3)
        carbons = sorted(a.GetIdx() for a in root.GetNeighbors() if a.GetAtomicNum() == 6)
        if root.GetDegree() != len(carbons) or root.GetTotalNumHs() + len(carbons) != 4:
            return
        hits.append(dict(c1=c1, c2=c2, c3=c3, carbon_neighbors=carbons,
                         hydrogens=root.GetTotalNumHs(), c3_branched=len(carbons) >= 3))
    if len(hits) == 1:
        return hits[0]


def _match(parent, middle, child):
    if (len(parent) != 4 or len(middle) != 5 or len(child) != 5
            or not {_A, _AH2} <= parent.keys() or not _FIXED <= middle.keys()
            or any(middle[k] != child.get(k) for k in _FIXED)
            or parent[_A]["q"] != -1 or parent[_AH2]["q"] != 1):
        return
    groups = parent.keys() - {_A, _AH2}
    if (middle.keys() - _FIXED != groups or any(parent[k] != middle[k] for k in groups)
            or {parent[k]["q"]: parent[k]["graph"] for k in groups} != _CORES):
        return
    organic = child.keys() - _FIXED
    if not all(t["inchikey"] for t in child.values()) or {child[k]["q"] for k in organic} != {-1, 1}:
        return
    slots = []
    for mid in sorted(groups, key=lambda m: parent[m]["q"]):
        q, core = parent[mid]["q"], parent[mid]["graph"]
        cid, = [k for k in organic if child[k]["q"] == q]
        full = child[cid]["graph"]
        cut = shared._cut(core, full)
        if not cut or not (site := _site(full, cut[1])):
            return
        slots.append(dict(parent=mid, child=cid, signed_q=str(q), core=core, graph=full,
                          rooted_fragment=cut[0], canonical_bond=cut[1], site=site))
    left, right = slots
    if (left["rooted_fragment"] != right["rooted_fragment"]
            or left["site"]["c3_branched"] != right["site"]["c3_branched"]
            or any(shared._join(a["core"], b["rooted_fragment"]) != a["graph"]
                   for a, b in ((left, right), (right, left)))):
        return
    # The two generic cores are identical across the second edge. After
    # independently proving both concrete substitutions, reuse the strict
    # ledger with those two concrete slots as its fixed terms.
    fixed = {m: child[m] for m in organic}
    ledger = flavin._ledger({_A: parent[_A], _AH2: parent[_AH2], **fixed}, child, middle, "FAD")
    if ledger:
        return slots, ledger


def _registered(db, info, rid, child):
    target = direct._cols(db, rid)
    if (target["partition"] != "metabolic" or target["chemical_key"] != info["chemical_key"]
            or any(t["role"] for t in target["terms"]) or len(target["terms"]) != len(child)):
        return False
    factor = int(info["registered_sign"]) * info["sign"]
    actual = {(t["graph"], t["formula"], int(t["charge"]), Fraction(t["q"])) for t in target["terms"]}
    return actual == {(t["graph"], t["formula"], t["charge"], factor*t["q"]) for t in child.values()}


def explain(db, info):
    """Return a verified positive or a documented C3 exclusion, otherwise None."""
    path_info = _path(info)
    if not path_info or tuple(b.strip() for b in info["parent_notes"].split("-!-") if b.strip()) != _NOTES:
        return
    path, c, m, p = path_info
    with rdBase.BlockLogs():
        child = _column(db, c, path["sign"])
        middle = _column(db, m, path["links"][1]["sign"])
        parent = _column(db, p, 1)
        if not child or not middle or not parent or not _registered(db, info, path["rid"], child):
            return
        match = _match(parent, middle, child)
    if not match:
        return
    slots, ledger = match
    excluded = slots[0]["site"]["c3_branched"]
    return dict(method="explicit_flavin_intermediate", scope="chemical_class_only",
                state="excluded_c3_branch" if excluded else "verified",
                excluded=excluded, sign=path["sign"], chain=path["chain"], links=path["links"],
                original_equations=[n["equation"] for n in (c, m, p)], slots=slots, ledger=ledger,
                terms_in_ancestor_direction={c["id"]: child, m["id"]: middle, p["id"]: parent},
                note_review=[dict(block=_VETO, reason="c3_branched" if excluded else "c3_unbranched")],
                symbolic_charge=dict(id=_A, owl_charge=None, rhea_charge=parent[_A]["charge"]),
                chebi_sha256=direct._CHEBI_SHA, rdf_sha256=direct._RDF_SHA,
                parent_ec_transfer=False, terminal_acceptor_inferred=False, free_carrier_inferred=False,
                specific_activity_inferred=False, target_protein_assigned=False,
                flux_transfer=False, assay_direction=None)


def check(db, info):
    proof = explain(db, info)
    if proof and not proof["excluded"]:
        return proof
