"""Compare compact, independently screened addresses with full structural replay."""
from itertools import product

import pytest

from src.agd_domain_factors import _factor as prior_factor
from src.agd_finite_digits import _chunk
from src.agd_finite_domains import _binary, _factor, address, rank_of
from src.agd_replay_forms import space, sites
from src.agd_witness_retry import _retry


def test_multiaxis_inclusions_and_holes_including_large_ordinals():
    a, b = {}, {}
    _binary(a, 6, 0b100100)
    _binary(b, 5, 0b11011)
    huge = 1 << 138
    axes = [dict(a, radix="6"), dict(b, radix="5"),
            dict(count=str(huge-1), radix=str(huge), exclude=[17])]
    screen = dict(axes=axes, retained=str(8*(huge-1)), size=str(30*huge))
    assert rank_of(screen, 30*17+2) is None
    assert rank_of(screen, 30*20+12+2) is None
    for i, j, k in product((0, 1), range(4), (0, 16, 17, huge-2)):
        raw = [2, 5][i] + 6*[0, 1, 3, 4][j] + 30*(k + (k >= 17))
        rank = i + 2*j + 8*k
        assert address(screen, rank) == raw
        assert rank_of(screen, raw) == rank
    for value in [-1, True, 0.0, 30*huge]:
        with pytest.raises(IndexError):
            address(screen, value)
        with pytest.raises(IndexError):
            rank_of(screen, value)


def _form(spec):
    axes, issues = sites(spec[-1])
    assert not issues
    return dict(spec=spec, records={}, axes=axes, edits={}, reason="")


def test_shared_geometry_screen_for_two_aliases_and_opposite_compartments():
    specs = {m: (name, "C4H8", 0, "CC=CC") for m, name in [("x", "butene"), ("y", "(E)-but-2-ene")]}
    forms = {m: _form(s) for m, s in specs.items()}
    desc = space([("x", 1, -1), ("y", 0, 1)], specs, forms, "h")
    old, prior = prior_factor(desc, specs, {}, {}, limit=1)
    masks = {m: int(_chunk(([m], specs[m], forms[m], 0, 2))["mask"], 16) for m in forms}
    data = ({}, specs, forms, {"p": desc}, {})
    state, result = _factor("p", old, prior, data, masks, set())
    assert state == "exact" and result["retained"] == "1"
    assert [address(result, 0)] == [n for n in range(2) if _retry(desc, specs, forms, n, {})[0]]
    with pytest.raises(ValueError, match="source address lost"):
        _factor("p", old, prior, data, masks, {1-address(result, 0)})


def test_reject_only_the_specific_same_site_collision():
    specs = {"a": ("butanol", "C4H10O", 0, "CCC(C)O"),
             "b": ("butanol", "C4H10O", 0, "CC[C@H](C)O")}
    forms = {"a": _form(specs["a"])}
    desc = space([("a", 0, -1), ("b", 0, 1)], specs, forms, "h")
    old, prior = prior_factor(desc, specs, {}, {}, limit=1)
    state, result = _factor("p", old, prior, ({}, specs, forms, {"p": desc}, {}), {}, set())
    assert state == "exact" and result["rejected"] == "1"
    assert [address(result, 0)] == [i for i in range(2) if _retry(desc, specs, forms, i, {})[0]]
