"""Whole-graph inverse controls for R11 address spaces."""

from unittest.mock import patch

from rdkit import Chem

from src import agd_domain_address as addresses
from src.agd_replay_forms import _draw, sites


def _form(smiles, formula):
    axes, blockers = sites(smiles)
    assert not blockers
    return {"spec": ["test", formula, 0, smiles], "axes": axes, "records": {}, "reason": ""}


def _forward(form, n):
    return _draw(tuple(form["spec"]), tuple(map(tuple, form["axes"])), n)


def test_thirty_bit_glucan_has_one_shared_digit_without_search():
    # Frozen R15 drawings: two compartment IDs, one stereochemical choice.
    source = ("OCC1OC(OC2C(CO)OC(OC3C(CO)OC(OC4C(CO)OC(OC5C(CO)OC(OC6C(CO)OC(O)"
              "C(O)C6O)C(O)C5O)C(O)C4O)C(O)C3O)C(O)C2O)C(O)C(O)C1O")
    goal = ("OC[C@H]1O[C@H](O[C@H]2[C@H](O)[C@@H](O)[C@@H](O[C@H]3[C@H](O)[C@@H](O)"
            "[C@@H](O[C@H]4[C@H](O)[C@@H](O)[C@@H](O[C@H]5[C@H](O)[C@@H](O)[C@@H](O"
            "[C@H]6[C@H](O)[C@@H](O)[C@@H](O)O[C@@H]6CO)O[C@@H]5CO)O[C@@H]4CO)"
            "O[C@@H]3CO)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@@H]1O")
    form = _form(source, "C36H62O31")
    desc = {"size": str(2**30), "axes": [[["a", "b"], 2**30, []]]}
    forms = {"a": form, "b": form}
    addresses._inverse.cache_clear()
    with patch.object(addresses, "_draw", wraps=_draw) as replay:
        address = addresses.ordinal(desc, forms, {"a": goal, "b": goal})
        assert address == 357864009
        assert replay.call_count == 1
    assert _forward(form, address) == goal
    assert addresses.ordinal(desc, forms, {"a": goal, "b": _forward(form, address ^ 1)}) is None
    assert addresses.ordinal(desc, forms, {"a": goal}) is None


def test_mixed_radix_uses_witness_index_and_double_bond_controllers():
    a = _form("CC(O)C(F)Cl", "C3H6ClFO")
    b = _form("FC(Cl)=C(Br)I", "C2BrClFI")
    common = sorted(_forward(a, n) for n in (0, 2, 3))
    desc = {"size": "6", "axes": [[["a"], 3, common], [["b"], 2, []]]}
    for i, first in enumerate(common):
        for j in (0, 1):
            other = Chem.MolFromSmiles(_forward(b, j))
            reversed_order = Chem.MolToSmiles(other, rootedAtAtom=other.GetNumAtoms() - 1, canonical=False)
            assert addresses.ordinal(desc, {"a": a, "b": b},
                                     {"a": first, "b": reversed_order}) == i + 3 * j
    assert addresses.ordinal(desc, {"a": a, "b": b}, {"a": _forward(a, 1), "b": _forward(b, 0)}) is None


def test_fixed_stereo_skeleton_and_ionic_form_cannot_change():
    desc = {"size": "2", "axes": [[["a"], 2, []]]}
    a = _form("C[C@H](O)C(F)Cl", "C3H6ClFO")
    for invalid in ("C[C@@H](O)[C@H](F)Cl", "C[C@H](O)C(F)Cl", "C[C@H](F)[C@H](O)Cl"):
        assert addresses.ordinal(desc, {"a": a}, {"a": invalid}) is None
    acid = _form("O=C(O)C(F)Cl", "C2H2ClFO2")
    assert addresses.ordinal(desc, {"a": acid}, {"a": "O=C([O-])[C@H](F)Cl"}) is None


def test_symmetry_lost_centre_needs_actual_replay():
    a = _form("CC(O)C(O)C(O)C", "C5H12O3")
    desc = {"size": "8", "axes": [[["a"], 8, []]]}
    target = "C[C@@H](O)C(O)[C@@H](C)O"
    n = addresses.ordinal(desc, {"a": a}, {"a": target})
    assert _forward(a, n) == target
    addresses._inverse.cache_clear()
    with patch.object(addresses, "_draw", return_value="C"):
        assert addresses.ordinal(desc, {"a": a}, {"a": target}) is None
    addresses._inverse.cache_clear()
