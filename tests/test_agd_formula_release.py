"""Chemistry and indexing regressions for the closed generic annotation layer."""

from collections import defaultdict
from fractions import Fraction
import sqlite3

import pytest

from src.agd_formula_graph import pattern, search
from src.agd_formula_join import join, signature, _check_assignment, _single_site_exchange
from src.agd_formula_release import _alignment
from src.agd_reaction_database import AGDReactionDatabase


def _hits(templates, targets):
    hits = defaultdict(list)
    for graph, target, proof in search(templates, targets, 1):
        hits[graph].append((target, proof))
    return hits


def _pair(a, b, targets):
    rows = [dict(graph=a, coefficient="-1"), dict(graph=b, coefficient="1")]
    hits = _hits([a, b], targets)
    return {(x[0], y[0]) for x, y in join(rows, hits)}


def test_single_r_requires_the_same_structure_not_the_same_formula():
    forms = ["CCCCO", "CC(C)CO", "CCCC=O", "CC(C)C=O"]
    assert _pair("*CO", "*C=O", forms) == {
        ("CCCCO", "CCCC=O"), ("CC(C)CO", "CC(C)C=O")}
    assert _pair("*CO", "*C=O", ["C[C@@H](F)CO", "C[C@H](F)C=O"]) == set()


def test_multi_r_and_ester_cuts_keep_positions():
    assert _pair("*C(*)O", "*C(*)=O", ["CC(O)C", "CC(C)=O"]) == {("CC(O)C", "CC(C)=O")}
    rows = [dict(graph="*OC(*)=O", coefficient="-1"),
            dict(graph="*O", coefficient="1"), dict(graph="*C(=O)O", coefficient="1")]
    targets = ["CCOC(C)=O", "CO", "CCO", "CC(=O)O", "CCC(=O)O"]
    hits = _hits([r["graph"] for r in rows], targets)
    assert [[g for g, _ in hits] for hits in join(rows, hits)] == [
        ["CCOC(C)=O", "CCO", "CC(=O)O"]]


def test_repeated_term_is_not_two_independently_replaceable_groups():
    rows = [dict(graph="*S", coefficient="-2"), dict(graph="*SS*", coefficient="1")]
    hits = _hits(["*S", "*SS*"], ["CS", "CCS", "CSSC", "CSSCC"])
    assert [[g for g, _ in pair] for pair in join(rows, hits)] == [["CS", "CSSC"]]
    rows = [dict(metabolite_id="same", source_name="RSH", graph="*S")] * 2
    assert _check_assignment(rows, [("CS", [("*C", 16)]), ("CCS", [("*CC", 16)])])


def test_structure_checks_reject_star_only_and_invalid_source_composition():
    assert pattern("*", "R", "0")[0] == "no_attachment_core"
    assert pattern("*O", "HOR", 0) == ("ok", "*O")
    assert pattern("*O", "OR", "0")[0] == "graph_formula_conflict"
    assert pattern("*O", "HOR", "-1")[0] == "graph_charge_conflict"
    assert pattern("C*C", "C2H6R", "0")[0] == "nonterminal_or_nonsingle"


def test_transport_dedup_respects_relative_site_and_orientation():
    half = Fraction(1, 2)
    first = [("a", 0, -half), ("b", 0, -1), ("a", 1, half), ("b", 1, 1)]
    reverse = [(m, 1 - r, -3*q) for m, r, q in first]
    antiport = [(m, r if m == "a" else 1-r, q) for m, r, q in first]
    assert signature(first) == signature(reverse) != signature(antiport)
    assert signature([("a", 0, -1), ("a", 0, 1)]) is None
    alignments = _alignment({"a": "a", "b": "b"}, first, reverse)
    assert any(a["signed_scale"] == "-3" for a in alignments)


def test_reused_overlay_does_not_promote_an_open_reaction(tmp_path):
    path = tmp_path / "master.sqlite"
    db = sqlite3.connect(path)
    db.executescript("""
        PRAGMA user_version=2;
        CREATE TABLE reaction(id,name,partition,annotations);
        CREATE TABLE reaction_ec_evidence(reaction_id,ec);
        CREATE TABLE reaction_accession(reaction_id,namespace,accession);
        CREATE TABLE generic_instance(parent_id,child_id);
        CREATE TABLE generic_lookup(parent_id,child_id,ec,proof);
        INSERT INTO reaction VALUES ('C','open','metabolic','{}');
        INSERT INTO reaction_accession VALUES ('C','ec','1.2.3.4');
        INSERT INTO generic_lookup VALUES ('P','C','2.3.4.5','{"slots":[]}');
    """)
    db.close()
    with AGDReactionDatabase(path) as agd:
        assert not agd.find_by_ec("2.3.4.5", include_annotation_only=False)
        assert agd.find_by_ec("1.2.3.4", include_annotation_only=False)
        assert agd.find_generic_instances(ec="2.3.4.5")[0]["child_id"] == "C"
        assert agd.find_generic_instances(parent_id="P")[0]["proof"] == {"slots": []}
        with pytest.raises(ValueError):
            agd.find_generic_instances(ec="1.2.-.-")


def test_parallel_backbones_must_keep_their_own_fragments():
    # The first two bonds and the overall fragment counts agree either way.
    cores = ["*CC(O)CO", "*CC(N)CO", "*CC(O)C=O", "*CC(N)C=O"]
    rows = [dict(graph=g, coefficient="-1" if i < 2 else "1") for i, g in enumerate(cores)]
    fragments = [("", [(f, 6)]) for f in ("*C", "*CC", "*C", "*CC")]
    assert not _single_site_exchange(rows, fragments)
    fragments[2:] = reversed(fragments[2:])
    assert _single_site_exchange(rows, fragments) == "backbone_exchange"


def test_short_molecules_do_not_establish_long_chain_or_lipid_membership():
    from src.agd_formula_scope import scope_conflict
    assert scope_conflict("Long-chain ketone", "*CC(=O)C*", "OCC(=O)CO", ("*O", "*O"))
    assert scope_conflict("Lipid hydroperoxide", "*OO", "CC(C)(C)OO", ("*C(C)(C)C",))
    assert scope_conflict("Monocarboxylic acid amide", "*C(N)=O", "COC(N)=O", ("*OC",))
    assert not scope_conflict("Long-chain ketone", "*CC(=O)C*", "CCCCCCC(=O)CCCCCC",
                              ("*CCCCC", "*CCCCC"))
