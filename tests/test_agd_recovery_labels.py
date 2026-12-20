"""Negative controls for literal names, checked class edges and source scope."""
from copy import deepcopy

from src.agd_recovery_labels import _archive_check, _key, _named_path, _optical, _owl


def test_cas_name_reordering_preserves_exact_qualifiers():
    assert _optical("2-Butanol, (-)-isomer") == _optical("(-)-2-butanol")
    assert _optical("2-Butanol, (-)-isomer") != _optical("(+)-2-butanol")
    assert _optical("2-Butanol, (-)-isomer") != _optical("(-)-1-butanol")
    assert _optical("(-)-perillyl alcohol") == _optical("(-)-Perillylalcohol")
    assert _optical("Limonene-1,2-epoxide, trans-(+)-isomer") != _optical("(+)-limonene oxide")


def test_a_sign_is_not_a_cip_rule_and_requires_a_real_edge():
    parent, one, two = "CCC(C)O", "CC[C@H](C)O", "CC[C@@H](C)O"

    def entry(graph, name):
        return dict(names={name}, smiles_string=graph, charge="0", generalized_empirical_formula="C4H10O",
                    inchi_key_string=_key(graph))

    entries = {"parent": entry(parent, "2-butanol"), "one": entry(one, "(R)-2-butanol"),
               "two": entry(two, "(S)-2-butanol")}
    links = {"parent": {"one", "two"}}

    def run(graph):
        return _owl("2-Butanol, (-)-isomer", "C4H10O", 0, parent, graph, {"chebi": ["parent"]}, entries, links)

    assert run(one)["rule"] == "no_named_member"
    entries["one"]["names"].add("(-)-2-butanol")
    assert run(one)["rule"] == "named_member"
    assert run(two)["rule"] == "different_named_member"
    links.clear()
    assert run(one)["rule"] == "no_named_member"
    links.update({"parent": {"one", "two"}})
    entries["two"]["names"].add("(-)-2-butanol")
    assert run(one)["rule"] == "ambiguous_named_members"
    entries["two"]["names"].clear()
    entries["one"]["inchi_key_string"] = _key(two)
    assert run(one)["rule"] == "no_named_member"


def test_face_qualifier_and_spelling_need_a_documented_bridge():
    entries = {"root": {"names": {"epoxide"}}, "middle": {"names": {"(+)-oxide", "epoxide"}},
               "leaf": {"names": {"(+)-trans-oxide"}}}
    name = "epoxide, trans-(+)-isomer"
    path = ["root", "middle", "leaf"]
    assert _named_path(name, path, entries)["bridge"] == ["epoxide", "(+)-oxide"]
    assert not _named_path("epoxide, cis-(+)-isomer", path, entries)
    assert not _named_path("epoxide, trans-(-)-isomer", path, entries)
    entries["middle"]["names"].remove("(+)-oxide")
    assert not _named_path(name, path, entries)


def test_an_unsigned_synonym_cannot_borrow_a_sign_from_a_different_name():
    entries = {"root": {"names": {"A"}}, "leaf": {"names": {"A", "(+)-B"}}}
    assert not _named_path("(+)-A", ["root", "leaf"], entries)


def test_a_provider_must_name_all_affected_slots_and_cannot_vote_twice():
    specs = {"x": ("molecule",), "y": ("molecule 2-O-sulfate",)}
    meta = {m: {"cross_references": {}} for m in specs}
    a = dict(source="ModelSEED", prior=False, providers={
        "x": [dict(name="molecule", code="P")], "y": [dict(name="molecule-2-O-sulfate", code="Q")]})
    b = deepcopy(a)
    assert _archive_check([a, b], specs, specs, meta) == "unresolved"
    b["source"] = "MetaCyc"
    assert _archive_check([a, b], specs, specs, meta) == "registered"
    b["providers"]["y"][0]["name"] = "molecule-3-O-sulfate"
    assert _archive_check([a, b], specs, specs, meta) == "unresolved"
    a["prior"] = True
    meta["x"]["cross_references"]["seed.compound"] = ["P"]
    assert _archive_check([a], specs, specs, meta) == "unresolved"
    meta["y"]["cross_references"]["seed.compound"] = ["Q"]
    assert _archive_check([a], specs, specs, meta) == "registered"


def test_salt_or_optical_name_cannot_be_confirmed_by_a_generic_archive():
    hits = [dict(source="BiGG", prior=True)]
    assert _archive_check(hits, ["m"], {"m": ("glycopeptide monobrosylate",)}, {}) == "source_specific"
    assert _archive_check(hits, ["m"], {"m": ("(+)-generic",)}, {}) == "unresolved"
    assert _archive_check([], ["m"], {"m": ("salt",)}, {}) == "unresolved"
