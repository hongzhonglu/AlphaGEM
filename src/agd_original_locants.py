"""R17: review EC-specific inositol locants and explicitly named fucosides.

Positions are atom indices in the stored SMILES. A conflict with a CA clause
does not propagate to an unrelated EC. An unambiguous name/graph conflict
instead concerns the named molecule, even outside the transforming bond.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read
from .agd_position_rules import Unclear, face, unique
from .agd_union_prepare import dump
from .agd_variant_cofactors import _clauses


# Do not read the '2' of 2-amino-2-deoxy or '5' of 5-O-acyl as a glycosyl position.
_MYO = re.compile(r"\bmyo-inositol\s+([1-6])-(?:(?:alpha|beta|α|β)-)?(?:[dl]-)?[a-z]+oside\b", re.I)
_FUC = re.compile(r"(?<!\w)(alpha|beta|α|β)-([dl])-fucopyranoside\b", re.I)
_LINK = Chem.MolFromSmarts("[O;!R;D2]-[CH;R1]-[O;R1]")
_DEOXY = Chem.MolFromSmarts(
    "[CH3]-[CH;R1]1[O;R1][CH;R1]([O;!R;D2])[CH;R1]([O])[CH;R1]([O])[CH;R1]1[O]")
_SCHEMA = """CREATE TABLE original_locant(
    equation_id TEXT REFERENCES annotation_equation,ec TEXT,decision TEXT NOT NULL,
    withheld INTEGER NOT NULL CHECK(withheld IN (0,1)),detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,ec)) WITHOUT ROWID"""


def _requirements(clauses):
    """Keep all alternatives; a non-positional alternative precludes a blanket refusal."""
    result = {}
    for ec, lines in clauses.items():
        positions = [_MYO.findall(line) for line in sorted(lines)]
        if any(positions):
            result[ec] = dict(clauses=sorted(lines), positions=sorted({int(n) for line in positions for n in line}),
                              explicit=all(len(p) == 1 for p in positions))
    return result


def _molecule(graph):
    mol = Chem.MolFromSmiles(graph) if graph else None
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        raise Unclear("missing or disconnected graph")
    return mol


def _inositol(graph):
    """Anchor numbering to C2, never to an acyl substituent or a traversal direction."""
    mol = _molecule(graph)
    rings = mol.GetRingInfo().AtomRings()
    ring = unique(r for r in rings if len(r) == 6 and all(
        mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and mol.GetAtomWithIdx(i).GetTotalNumHs() == 1
        and any(n.GetAtomicNum() == 8 for n in mol.GetAtomWithIdx(i).GetNeighbors()) for i in r))
    arms = [unique(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                   if n.GetAtomicNum() == 8 and not n.IsInRing()) for i in ring]
    faces = [face(mol.GetAtomWithIdx(i), [ring[j - 1], ring[(j + 1) % 6], arms[j]]) for j, i in enumerate(ring)]
    # Five equatorial groups and one axial one. C2 borders both equal-face edges.
    equal = [j for j in range(6) if faces[j] == faces[j - 1]]
    if len(equal) != 2:
        raise Unclear("not a myo-inositol ring")
    c2 = unique(j for j in equal if (j + 1) % 6 in equal)
    oxygen, carbon, oxide = unique(hit for hit in mol.GetSubstructMatches(_LINK) if hit[0] in arms)
    sugar = unique(r for r in rings if carbon in r and oxide in r)
    if (len(sugar) not in {5, 6} or any(mol.GetAtomWithIdx(i).GetAtomicNum() != 6
                                       for i in sugar if i != oxide)):
        raise Unclear("not a single five- or six-membered sugar ring")
    link = arms.index(oxygen)
    distance = (link - c2) % 6
    positions = sorted({1 + (1 + d) % 6 for d in (distance, -distance)})
    return dict(ring=ring, faces=faces, c2=ring[c2], glycosyl_site=ring[link], sugar_c1=carbon,
                possible_positions=positions)


def _fucose(name, graph):
    """Require a single sugar-end descriptor and a single eligible 6-deoxy ring."""
    proof = dict(name=name)
    try:
        if len(re.findall(r"fucopyranosid", name, re.I)) != 1:
            raise Unclear("multiple fucosyl names")
        label, series = unique(_FUC.findall(name.casefold()))
        expected = ("alpha" if label in {"alpha", "α"} else "beta") + "-" + series.upper()
        mol = _molecule(graph)
        me, c5, ox, c1, o1, c2, o2, c3, o3, c4, o4 = unique(mol.GetSubstructMatches(_DEOXY))
        ring = [ox, c1, c2, c3, c4, c5]
        faces = [face(mol.GetAtomWithIdx(ring[j]), [ring[j - 1], ring[(j + 1) % 6], ext])
                 for j, ext in enumerate((o1, o2, o3, o4, me), 1)]
        # Fucose is 6-deoxygalactose. In ring order O,C1,...,C5 the four
        # D-series side arms have signs +---; the L series is its mirror.
        series = {(1, -1, -1, -1): "D", (-1, 1, 1, 1): "L"}.get(tuple(faces[1:]))
        if not series:
            raise Unclear("not a fucose configuration")
        actual = ("alpha" if faces[0] != faces[4] else "beta") + "-" + series
        return dict(proof, ring=ring, faces=faces, glycosidic_oxygen=o1,
                    expected=expected, actual=actual, state="match" if expected == actual else "conflict")
    except Unclear as exc:
        return dict(proof, state="unverified", reason=str(exc))


def _retention(mid, proof, terms, graphs):
    """Show whether the complete named graph occurs on the opposite side.

    The position of the single additional bond is checked on the retained
    molecule. This is not a claim about an enzyme mechanism or direction.
    """
    small = _molecule(graphs[mid])
    side, q = unique((k, Fraction(q)) for m, k, q in terms if m == mid)
    hits = []
    for other, k, amount in terms:
        if k != side or Fraction(amount) != -q or not graphs[other]:
            continue
        large = Chem.MolFromSmiles(graphs[other])
        if not large or large.GetNumAtoms() <= small.GetNumAtoms():
            continue
        for match in large.GetSubstructMatches(small, useChirality=True, uniquify=False, maxMatches=2):
            edges = [(i, n.GetIdx()) for i, target in enumerate(match)
                     for n in large.GetAtomWithIdx(target).GetNeighbors() if n.GetIdx() not in match]
            if len(edges) == 1 and large.GetNumBonds() > small.GetNumBonds():
                hits.append((other, match, edges[0]))
    if len(hits) == 1:
        other, match, (site, extra) = hits[0]
        if site not in (*proof["ring"], proof["glycosidic_oxygen"]):
            return dict(other=other, image=match, branch_site=site, extra_atom=extra,
                        observation="fucosidic_c1_link_retained", enzyme_counterevidence=False)
    return None


def _review(ec, terms, requirements, sites, names, graphs, reuse):
    molecules = sorted({mid for mid, k, q in terms})
    fucosides = {}
    for mid in molecules:
        if mid not in names:
            continue
        proof = dict(names[mid])
        if proof["state"] == "conflict":
            proof["retention"] = _retention(mid, proof, terms, graphs)
        fucosides[mid] = proof
    rule = requirements.get(ec)
    found = {mid: sites[graphs[mid]] for mid in molecules if graphs[mid] in sites}
    detail = dict(requirement=rule, inositol=found, fucosides=fucosides,
                  shared_drawings={mid: sorted(reuse[graphs[mid]]) for mid in molecules if graphs[mid] in reuse})
    if any(item["state"] == "conflict" for item in fucosides.values()):
        return "fucoside_identity_conflict", True, detail
    if rule:
        if len(found) != 1 or not rule["explicit"]:
            return "ambiguous_locant", False, detail
        observed = next(iter(found.values()))["possible_positions"]
        if set(observed).isdisjoint(rule["positions"]):
            return "inositol_glycosyl_locant_conflict", True, detail
        return "locant_not_excluded", False, detail
    if any(item["state"] == "unverified" for item in fucosides.values()):
        return "ambiguous_fucoside", False, detail
    return ("fucoside_name_matches" if fucosides else "no_applicable_locant"), False, detail


def audit(root, db):
    """Read R16 as-is. Record conflict and effective loss of handoff separately."""
    text = _read(Path(root), _ENZYME, _PINS["enzyme.dat"]).decode()
    clauses = _clauses(text)
    requirements = _requirements(clauses)
    graphs, names, sites, reuse = {}, {}, {}, defaultdict(set)
    db.execute(_SCHEMA)
    with rdBase.BlockLogs():
        for mid, name, graph in db.execute("SELECT id,name,smiles FROM witness_compound ORDER BY id"):
            graphs[mid] = graph
            if _FUC.search(name or ""):
                names[mid] = _fucose(name, graph)
                if names[mid]["state"] == "conflict":
                    reuse[graph].add(mid)
        for ec in requirements:
            for raw, in db.execute("SELECT terms FROM annotation_lookup WHERE ec=?", (ec,)):
                for mid, _, _ in json.loads(raw):
                    graph = graphs[mid]
                    try:
                        proof = _inositol(graph)
                    except Unclear:
                        continue
                    sites[graph] = proof
                    reuse[graph].add(mid)
        affected = set(names) | {m for m, graph in graphs.items() if graph in reuse}
        targets = {rid for rid, m in db.execute("SELECT equation_id,mid FROM annotation_term") if m in affected}
        decisions, blocked = Counter(), Counter()
        for rid, ec, raw, ready, evidence in db.execute("""
                SELECT equation_id,ec,terms,ez_ready AND NOT scope_conflict AND NOT unverified_only,evidence
                FROM annotation_lookup ORDER BY 1,2"""):
            if ec not in requirements and rid not in targets:
                continue
            terms = json.loads(raw)
            decision, conflict, detail = _review(ec, terms, requirements, sites, names, graphs, reuse)
            withheld = int(ready and conflict)
            detail.update(prior_eligible=bool(ready), conflict=conflict, evidence=evidence,
                          terms=terms, enzyme_sha256=_PINS["enzyme.dat"])
            db.execute("INSERT INTO original_locant VALUES(?,?,?,?,?)",
                       (rid, ec, decision, withheld, dump(detail)))
            decisions[decision] += 1
            if withheld:
                blocked[decision] += 1
    return dict(clauses=len(clauses), requirements=requirements, inositol_graphs=len(sites),
                named_fucosides=names, pairs=sum(decisions.values()), decisions=dict(decisions),
                withheld=sum(blocked.values()), withheld_by_reason=dict(blocked),
                enzyme_sha256=_PINS["enzyme.dat"])
