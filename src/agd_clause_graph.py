"""R24. Signed whole-column comparisons across published protonation states."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

from rdkit import Chem

from . import agd_direct_scope as direct
from .agd_ez_index import _composition
from .agd_formula_graph import unresolved_stereo
from .agd_formula_join import balance
from .agd_formula_residual import _replay


def heavy(formula):
    """This is only a prefilter. Neither composition nor an InChI prefix proves identity."""
    atoms = _composition(formula)
    if not atoms:
        return None
    atoms.pop("H", None)
    return tuple(sorted(atoms.items()))


def index(rows):
    slots = [(heavy(t["formula"]), Fraction(t["q"])) for t in direct._nonproton(rows)]
    if not slots or any(atoms is None for atoms, _ in slots):
        return None
    return min(tuple(sorted((atoms, sign * q) for atoms, q in slots)) for sign in (1, -1))


@lru_cache(16384)
def transfer(a, b):
    """Replay H and charge at the same atoms, then undo with the inverse map."""
    if a == b:
        return dict(mode="identical") if a else None
    if not a or not b:
        return
    src, dst = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if not src or not dst or unresolved_stereo(dst):
        return
    delta = Chem.GetFormalCharge(dst) - Chem.GetFormalCharge(src)
    if (not delta or any(t.GetIsotope() or t.GetAtomMapNum() or t.GetNumRadicalElectrons()
                         for m in (src, dst) for t in m.GetAtoms())):
        return
    proof = _replay(src, dst)
    if not proof:
        return
    for side, amount in (("forward", delta), ("reverse", -delta)):
        edits = proof[side]
        if (not edits or sum(row[-1] for row in edits) != amount
                or any(row[-1] * amount <= 0 or abs(row[-1]) != 1 for row in edits)):
            return
    left, right = direct._key(a), direct._key(b)
    if left and right:
        return dict(mode="atom_hq", **proof, source_key=left, target_key=right,
                    changed_prefix=left[:14] != right[:14])


def _slot(a, b):
    if heavy(a["formula"]) != heavy(b["formula"]):
        return
    return transfer(a["graph"], b["graph"])


def align(source, target, compare=_slot):
    """Only explicit H+ may move; water, cofactors and signed coefficients stay."""
    if any(len({r["mid"] for r in rows}) != len(rows) or any(
            int(r.get("role", 0)) or not Fraction(r["q"]) for r in rows) for rows in (source, target)):
        return
    proof = direct._unique_pairs(direct._nonproton(source), direct._nonproton(target), compare)
    if not proof:
        return
    # A repeat is resolved to its published charge and formula before checking
    # balance. Its displayed example is never used as the unrepeated molecule.
    completed = {p["source"]: p["evidence"]["instance"] for p in proof["slots"]
                 if p["evidence"]["mode"] == "repeat"}
    restored = [dict(t, **{k: completed[t["mid"]][k] for k in ("graph", "formula", "charge")})
                if t["mid"] in completed else t for t in source]
    for rows in (restored, target):
        if (any(t["graph"] == "[H+]" and (t["formula"], t["charge"]) != ("H", 1) for t in rows)
                or balance([(t["formula"], t["charge"], Fraction(t["q"])) for t in rows])):
            return
    src, dst = ({r["mid"]: r for r in rows} for rows in (restored, target))
    change = sum(Fraction(src[p["source"]]["q"]) * (src[p["source"]]["charge"] - dst[p["target"]]["charge"])
                 for p in proof["slots"])
    old, new = (sum(Fraction(r["q"]) for r in rows if r["graph"] == "[H+]") for rows in (restored, target))
    if (old + change) * proof["scale"] != new:
        return
    return dict(proof, protons=dict(before=str(old), change=str(change), after=str(new)))


def equivalent(left, right):
    """An existing approved conjugate of this EC takes priority for retrieval."""
    from .agd_broad_scope import _equivalence

    return align(left["terms"], right["terms"]) or _equivalence(left, right)


def could_contain(key, fixed, n):
    if len(key) != len(fixed) + n:
        return False
    return any(Counter(fixed) <= Counter((atoms, q * sign) for atoms, q in key) for sign in (1, -1))


def _published(a, b):
    """A KEGG acid may depict a localized phosphate; replay only supported P edits."""
    if heavy(a["formula"]) != heavy(b["formula"]):
        return
    start = a["graph"]
    if proof := transfer(start, b["graph"]):
        return proof
    from .agd_ionic_phosphate import _phosphate

    phosphate = _phosphate((a["formula"], a["charge"], start))
    if phosphate:
        start = phosphate["intermediate"]
    # Neutral amino acids may also have a zwitterionic representation. The
    # prior conjugate verifier requires identical full non-proton InChI layers.
    proof = transfer(start, b["graph"]) or direct._ion(start, b["graph"])
    if proof and not proof.get("terminal_n"):
        return dict(mode="published_form", phosphate=phosphate, comparison=proof)


def published_slot(a, b):
    if proof := _published(a, b):
        return proof
    key = direct._key(a["graph"])
    if not key or key[:-1] != direct._key(b["graph"])[:-1]:
        return
    # A formal charge can be delocalized. Require unchanged attached H per
    # atom, the exact original InChI, and regeneration of the source drawing.
    mol = Chem.MolFromSmiles(a["graph"])

    def normalized(form):
        # ResonanceMolSupplier can return a localized aromatic bond pattern.
        molecule = Chem.Mol(form)
        Chem.SanitizeMol(molecule)
        return Chem.MolToSmiles(molecule)

    matches = {}
    for alt in Chem.ResonanceMolSupplier(mol):
        name = normalized(alt)
        if (name == a["graph"] or direct._key(name) != key or any(
                x.GetTotalNumHs() != y.GetTotalNumHs() for x, y in zip(mol.GetAtoms(), alt.GetAtoms(), strict=True))):
            continue
        proof = _published(dict(a, graph=name), b)
        if proof and any(normalized(r) == a["graph"] for r in Chem.ResonanceMolSupplier(Chem.MolFromSmiles(name))):
            matches[name] = dict(mode="resonance", original=a["graph"], resonance=name, comparison=proof)
    return next(iter(matches.values())) if len(matches) == 1 else None
