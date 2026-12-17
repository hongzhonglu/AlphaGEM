"""Equijoin exact molecular cuts over both sides of a generic equation."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
import json
from math import prod

from rdkit import Chem

from .agd_ez_index import _composition
from .agd_formula_graph import pattern
from .agd_formula_scope import scope_conflict
from .agd_formula_trace import _rows


def signature(terms):
    """Graph, relative site and signed rational proportion, independent of orientation."""
    if (len({(g, r) for g, r, q in terms}) != len(terms)
            or {q > 0 for g, r, q in terms} != {True, False} or any(not q for g, r, q in terms)):
        return None
    choices = []
    roles = sorted({r for g, r, q in terms})
    for ordering in permutations(roles):
        column = sorted((g, ordering.index(r), q) for g, r, q in terms)
        pivot = column[0][2]
        choices.append(tuple((g, r, q / pivot) for g, r, q in column))
    return min(choices)


def balance(terms):
    result = Counter()
    for formula, charge, q in terms:
        for element, count in _composition(formula).items():
            result[element] += count * q
        result["charge"] += Fraction(str(charge)) * q
    return {k: str(v) for k, v in sorted(result.items()) if v}


def _parts(sites, mode):
    if mode == "single":
        return (sites[0][0],)
    if mode == "split":
        return tuple((s[0], s[1]) for s in sites)
    return _site_group(sites)


def _site_group(sites):
    """A symmetric core can change aromaticity without moving a side chain.

    Only fold single-bond, one-carbon contexts when *all* R sites are
    equivalent. Retain every fragment and its distances to all other sites.
    """
    if {s[2] for s in sites} in ({"*C"}, {"*c"}) and all(s[1] == 6 for s in sites):
        return tuple(json.dumps((s[0], s[1], "*C", s[3])) for s in sites)
    return tuple(json.dumps(s) for s in sites)


def _consume(slots, domains, remaining):
    """Look up only tuples possible from the other side, with exact multiplicity."""
    if not slots:
        if not any(remaining.values()):
            yield []
        return
    slot, q = slots[0]
    domain = domains[slot]
    size = len(next(iter(domain)))
    keys = sorted(k for k, count in remaining.items() if count >= q)
    for pieces in combinations_with_replacement(keys, size):
        if pieces not in domain:
            continue
        rest = remaining.copy()
        for piece in pieces:
            rest[piece] -= q
        if any(v < 0 for v in rest.values()):
            continue
        for tail in _consume(slots[1:], domains, rest):
            for hit in domain[pieces]:
                yield [(slot, hit)] + tail


def join(rows, matches):
    """Meet at R fragments, not a Cartesian product of reactant and product IDs."""
    sides = [[], []]
    for i, row in enumerate(rows):
        q = Fraction(row["coefficient"])
        sides[q > 0].append((i, abs(q)))
    if not all(sides):
        return
    mode = "split"
    if len(rows) == 2 and rows[0]["graph"].count("*") == rows[1]["graph"].count("*"):
        mode = "single" if rows[0]["graph"].count("*") == 1 else "paired"
    domains = [defaultdict(list) for row in rows]
    for i, row in enumerate(rows):
        for target, sites in matches[row["graph"]]:
            domains[i][tuple(sorted(_parts(sites, mode)))].append((target, sites))
    first, second = sorted(sides, key=lambda side: prod(len(domains[i]) for i, _ in side))
    for terms in product(*(domains[i].items() for i, _ in first)):
        remaining = Counter()
        for (pieces, _), (_, q) in zip(terms, first):
            for key in pieces:
                remaining[key] += q
        for tail in _consume(second, domains, remaining):
            for head in product(*(options for _, options in terms)):
                chosen = dict(tail)
                chosen.update((i, hit) for (i, _), hit in zip(first, head))
                yield [chosen[i] for i in range(len(rows))]


@lru_cache(None)
def _rooted_contexts(graph):
    mol = Chem.MolFromSmiles(graph)
    star, = (a.GetIdx() for a in mol.GetAtoms() if not a.GetAtomicNum())
    distances = Chem.GetDistanceMatrix(mol)[star]
    # The closest conserved feature is elemental identity; bond order and
    # aromaticity can legitimately change in redox reactions.
    element = mol.GetAtomWithIdx(star).GetNeighbors()[0].GetAtomicNum()
    return (element,) + tuple(Chem.MolFragmentToSmiles(
        mol, [i for i, d in enumerate(distances) if d <= radius], rootedAtAtom=star)
        for radius in range(1, int(max(distances)) + 1))


def _single_site_exchange(rows, assignment):
    """Separate parallel one-R transformations by the nearest distinctive shell.

    Matching all fragments globally can swap substituents between two different
    backbones, even when every bond ends on carbon and the equation balances.
    """
    entries = [(r["graph"], Fraction(r["coefficient"]), sites[0][0])
               for r, (_, sites) in zip(rows, assignment) if len(sites) == 1]
    if len(entries) <= 2 or len({f for _, _, f in entries}) == 1:
        return ""
    left = sum(q < 0 for _, q, _ in entries)
    for shells in zip(*(_rooted_contexts(g) for g, _, _ in entries)):
        if len(set(shells)) != left or left * 2 != len(entries):
            continue
        delta, sides = Counter(), set()
        for shell, (_, q, fragment) in zip(shells, entries):
            sides.add((shell, q > 0))
            delta[shell, fragment] += q
        if len(sides) == len(entries):
            return "backbone_exchange" if any(delta.values()) else ""
    return "unresolved_parallel_backbones"


def _check_assignment(rows, assignment):
    chosen = {}
    for row, (target, sites) in zip(rows, assignment):
        if chosen.setdefault(row["metabolite_id"], target) != target:
            return "inconsistent_cross_site_identity"
        reason = scope_conflict(row["source_name"], row["graph"], target,
                                tuple(s[0] for s in sites), tuple(s[1] for s in sites))
        if reason:
            return reason
    # A split/join has no global orientation for inequivalent R positions with
    # the same anchor element. Do not infer acyl positions from a bag of tails.
    if len(rows) > 2 or len(assignment[0][1]) != len(assignment[1][1]):
        groups = Counter()
        sizes = Counter()
        for r, (_, sites) in zip(rows, assignment):
            if len(sites) > 1:
                q = Fraction(r["coefficient"])
                sizes[len(sites)] += q
                groups[_site_group(sites)] += q
        if not any(sizes.values()):
            # Cofactor and substrate must not trade fragments, even if the
            # pooled counts across all slots would happen to be conserved.
            if any(groups.values()):
                return "multi_site_exchange"
            return _single_site_exchange(rows, assignment)
        by_element = defaultdict(set)
        for _, sites in assignment:
            for piece, atom, context, _ in sites:
                by_element[atom].add(piece)
        for _, sites in assignment:
            for _, atom, context, _ in sites:
                if len(by_element[atom]) > 1 and len({s[2] for s in sites if s[1] == atom}) > 1:
                    return "unresolved_attachment_positions"
    return ""


class Expansion:
    def __init__(self, db, stage):
        self.status, self.graphs, self.by_graph = {}, {}, {}
        for r in _rows(stage / "molecules.tsv"):
            mid = r["metabolite_id"]
            self.status[mid] = r["status"]
            if r["status"] == "ok":
                self.graphs[mid] = r["smiles"]
                # A graph can have several AGD IDs. Keep all in the inventory;
                # materialize it once using the first (lowest) AGD identifier.
                self.by_graph.setdefault(r["smiles"], mid)
        self.matches = defaultdict(list)
        for r in _rows(stage / "cuts.tsv"):
            self.matches[r["pattern"]].append((r["smiles"], json.loads(r["fragments"])))
        self.composition = {m: (f, charge) for m, f, charge in db.execute(
            "SELECT id,formula,charge FROM metabolite WHERE formula IS NOT NULL")}
        self.gaps = defaultdict(list)
        for row in _rows(stage / "trace/missing_terms.tsv"):
            self.gaps[row["reaction_id"]].append(row)
        self.terms = defaultdict(list)
        for rid, mid, role, q in db.execute(
                "SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term ORDER BY reaction_id,slot"):
            self.terms[rid].append((mid, role, Fraction(q)))
        self.existing = defaultdict(list)
        self.ambiguous = set()
        for rid, terms in self.terms.items():
            if all(mid in self.graphs for mid, role, q in terms):
                key = self.key(terms)
                if key:
                    self.existing[key].append(rid)
                else:
                    net = Counter()
                    for m, role, q in terms:
                        net[self.graphs[m], role] += q
                    key = signature([(g, role, q) for (g, role), q in net.items() if q])
                    if key:
                        self.ambiguous.add(key)

    def key(self, terms):
        return signature([(self.graphs[m], role, q) for m, role, q in terms])

    def evaluate(self, parent, *, adjust=None, matches=None):
        rid = parent["reaction_id"]
        rows = self.gaps[rid]
        if parent["causes"] != "R":
            return "non_R_gap:" + parent["causes"], {}, {}
        if len({r["slot"] for r in rows}) != len(rows):
            return "merged_generic_slot", {}, {}
        issues = Counter()
        for r in rows:
            status, r["graph"] = pattern(r["smiles"], r["formula"], r["charge"])
            if status != "ok":
                issues[status] += 1
        if issues:
            return "invalid_generic_structure", issues, {}
        missing_slots = {int(r["slot"]) for r in rows}
        fixed = [term for i, term in enumerate(self.terms[rid]) if i not in missing_slots]
        if adjust:
            fixed = adjust(fixed)
        residual = balance([(*self.composition[m], q) for m, _, q in fixed] +
                           [(r["formula"], r["charge"], Fraction(r["coefficient"])) for r in rows])
        if residual:
            return "generic_imbalance", residual, {}
        issues = Counter(self.status[m] for m, _, _ in fixed if m not in self.graphs)
        if issues:
            return "unverified_fixed_structure", issues, {}
        matches = self.matches if matches is None else matches
        missing = {r["compound_id"]: r["source_name"] for r in rows if not matches[r["graph"]]}
        if missing:
            return "no_concrete_match", missing, {}
        decisions = {}
        for assignment in join(rows, matches):
            reason = _check_assignment(rows, assignment)
            if reason:
                issues[reason] += 1
                continue
            proof = {int(r["slot"]): dict(compound=r["compound_id"], generic=r["metabolite_id"],
                                          pattern=r["graph"], sites=sites, specific=self.by_graph[target])
                     for r, (target, sites) in zip(rows, assignment)}
            terms = [(proof[i]["specific"] if i in proof else m, role, q)
                     for i, (m, role, q) in enumerate(self.terms[rid])]
            if adjust:
                terms = adjust(terms)
            if {r for m, r, q in terms} != {r for m, r, q in self.terms[rid]}:
                issues["lost_compartment"] += 1
                continue
            key = self.key(terms)
            if not key:
                issues["duplicate_or_cancelled_slot"] += 1
                continue
            if balance([(*self.composition[m], q) for m, _, q in terms]):
                raise ValueError(f"Unexpected nonconservation in {rid}: {proof}")
            if key in self.ambiguous or len(self.existing.get(key, [])) > 1:
                issues["competing_existing_equations"] += 1
                continue
            decisions.setdefault(key, (terms, proof))
        if decisions:
            return "instantiated", issues, decisions
        return "rejected_assignments" if issues else "no_consistent_fragments", issues, {}
