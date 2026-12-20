"""Adverse controls for terminal imine and full-equation verification."""
from fractions import Fraction
import json
import sqlite3

from rdkit import Chem

from src.agd_formula_join import signature
from src.agd_recovery_centres import _compare, _seed_missing, _sites, _terminal
from src.agd_union_catalogue import _encode_key


def test_terminal_ion_requires_one_reversible_hydrogen_per_site_and_preserves_known_geometry():
    old = ("N=C[C@@H](O)C", "C3H7NO", 0)
    ion = ("[NH2+]=C[C@@H](O)C", "C3H8NO", 1)
    proof = _terminal("", old, ion)
    assert proof["method"] == "terminal_ion" and proof["delta"] == 1
    assert proof["reverse"] == [[j, i, e, -v] for i, j, e, v in proof["forward"]]
    assert not _terminal("", old, ("[NH2+]=C[C@H](O)C", "C3H8NO", 1))
    assert not _terminal("", old, (ion[0], ion[1], 0))
    assert not _terminal("", ("N=CC(O)C", "C3H7NO", 0), ion)


def test_only_a_recorded_terminal_h_can_define_an_unresolved_imine_bond():
    old = ("N=C[C@@H](O)C", "C3H7NO", 0)
    target = ("[H]/N=C/[C@@H](O)C", "C3H7NO", 0)
    proof = _terminal("", old, target)
    assert proof["method"] == "explicit_original_h" and proof["archived"][0]["stereo"] == "STEREOE"
    assert not _terminal("", old, old)
    assert not _terminal("", old, ("[H]/N=C/[C@H](O)C", "C3H7NO", 0))
    assert not _terminal("", ("CCC=CC", "C5H10", 0), ("CC/C=C/C", "C5H10", 0))
    assert not _terminal("", target, ("[H]/N=C\\[C@@H](O)C", "C3H7NO", 0))


def test_other_geometry_is_never_an_imine():
    for graph in ("N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N", "N=[N+]=CC"):
        sites, terminal = _sites(Chem.MolFromSmiles(graph))
        assert sites and not terminal


def test_missing_seed_graph_requires_unambiguous_direct_alias_and_two_agreeing_originals():
    db = sqlite3.connect(":memory:")
    try:
        db.execute("CREATE TABLE annotation_molecule(source,accession,packet,issue)")
        db.execute("CREATE TABLE modelseed_compound_intake(source_id,metabolite_id,decision)")
        graph = ("CO", "CH4O", 0)
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph[0]))
        item = dict(source="ModelSEED", id="A", formula="CH4O", charge=0)
        link = dict(accession="A", target="X", upstream_aliases="Name: x|ChEBI: 1",
                    original_formula="CH4O", original_charge=0)
        db.execute("INSERT INTO modelseed_compound_intake VALUES('A','X',?)", (json.dumps(link),))
        db.execute("INSERT INTO annotation_molecule VALUES('ModelSEED','A',?,'missing_or_generic_structure')",
                   (json.dumps(item),))
        db.execute("INSERT INTO annotation_molecule VALUES('Rhea','CHEBI:1',?,'')", (json.dumps(dict(inchikey=key)),))

        def check():
            return _seed_missing(db, "A", lambda source, code: graph, {"X": graph})

        assert not check()
        db.execute("INSERT INTO annotation_molecule VALUES('MNX','mnx',?,'')",
                   (json.dumps(dict(inchikey=key, preferred="chebi:1")),))
        assert check()["mid"] == "X"
        db.execute("UPDATE modelseed_compound_intake SET decision=?",
                   (json.dumps(dict(link, upstream_aliases="ChEBI: 1|ChEBI: 2")),))
        assert not check()
    finally:
        db.close()


def test_equation_requires_the_original_and_a_matching_local_proton_ledger():
    graphs = {"old": ("CC=N", "C2H5N", 0), "ion": ("CC=[NH2+]", "C2H6N", 1),
              "p": ("[H+]", "H", 1), "other": ("C=CN", "C2H5N", 0)}
    parent = [("old", 0, Fraction(-1)), ("other", 0, Fraction(1))]
    target = [("ion", 0, Fraction(-1)), ("other", 0, Fraction(1)), ("p", 0, Fraction(1))]

    def witness(m, t):
        if m == t:
            return dict(method="identical")
        return _terminal("", graphs[m], graphs[t])

    def compare(terms, refs):
        key = _encode_key(signature([(graphs[m][0], k, q) for m, k, q in terms]))
        columns = {"a": ("metabolic", parent, "", None), "b": ("metabolic", terms, key, None)}
        return _compare("a", "b", {"old": "unsupported_centres"}, columns, graphs, witness,
                        lambda rid, signed: dict(originals=refs))[0]

    assert compare(target, ["original"]) == "registered"
    assert compare(target, []) == "no_exact_original"
    assert compare(target[:-1], ["original"]) == "proton_mismatch"
