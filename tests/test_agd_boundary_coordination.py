"""Connectivity controls; no structure generation or model insertion."""
from fractions import Fraction

from rdkit import Chem

from src.agd_boundary_coordination import _source, classify
from src.agd_formula_join import signature


def category(graph):
    mol = Chem.MolFromSmiles(graph)
    assert mol
    return classify(mol)[0]


def test_identical_single_donor_groups_are_order_invariant():
    graph = Chem.MolFromSmiles("N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N")
    reverse = Chem.RenumberAtoms(graph, list(reversed(range(graph.GetNumAtoms()))))
    for mol in (graph, reverse):
        status, sites = classify(mol)
        assert status == "equivalent_octahedral"
        assert sites[0]["groups"] == [1] * 6
        assert len({ligand["rooted"] for ligand in sites[0]["ligands"]}) == 1


def test_donor_or_isotope_change_cannot_pass():
    assert category("N#C[Fe-3](C#N)(C#N)(C#N)(C#N)N#C") == "different_monodentates"
    assert category("N#C[Fe-4](C#N)(C#N)(C#N)(C#N)Cl") == "different_monodentates"
    assert category("N#C[Fe-4](C#N)(C#N)(C#N)(C#N)[13C]#N") == "unsupported_geometry"


def test_identical_donor_elements_are_insufficient_for_chelation():
    assert category("[Fe]12(C#N)(C#N)(NCCN1)NCCN2") == "several_polydentates"
    assert category("[Fe]1(Cl)(Cl)(Cl)(Cl)NCCN1") == "polydentate_plus_single"


def test_wrong_scope_does_not_inherit_the_octahedral_exception():
    assert category("Cl[Fe](Cl)(Cl)(Cl)(Cl)Cl") == "unsupported_geometry"
    assert category("Cl[Fe](Cl)(Cl)Cl") == "unsupported_geometry"
    assert category("Cl[Fe](Cl)O[Fe](Cl)Cl") == "linked_centres"
    assert category("C=C") == "unsupported_geometry"


def test_signed_original_cannot_silently_switch_charge_or_chemical_identifier():
    # Formal graph comparison only; a full original is mandatory.
    a = "N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N"
    b = "N#C[Fe-3](C#N)(C#N)(C#N)(C#N)C#N"
    graph = {"a": (a, "C6FeN6", -4), "b": (b, "C6FeN6", -3),
             "x": ("[Fe+3]", "Fe", 3), "y": ("[Fe+2]", "Fe", 2)}
    members = {m: dict(id=m, source="MNX", preferred="chebi:" + m,
                       inchikey=Chem.MolToInchiKey(Chem.MolFromSmiles(g))) for m, (g, f, z) in graph.items()}
    sites = {g: dict(chebi="CHEBI:" + m.upper(), formula=f, charge=z, inchikey=members[m]["inchikey"])
             for m, (g, f, z) in graph.items() if m in ("a", "b")}
    terms = [["a", "D", "-1"], ["x", "D", "-1"], ["b", "D", "1"], ["y", "D", "1"]]
    column = signature([(graph[m][0], 0, Fraction(q)) for m, k, q in terms])
    packet = dict(source="MNX", issue="", id="record", refs={}, balance_flag="B", terms=terms)

    def review(row, molecules):
        return _source(row, column, sites, molecules, lambda source, code: graph[code])

    assert review(packet, members) == "exact_column"
    assert review(dict(packet, projection=True), members) == "unverified_source"
    assert review(dict(packet, terms=terms[:-1]), members) == "unbalanced_source"
    assert review(packet, dict(members, a=dict(members["a"], preferred="chebi:b"))) == "unconfirmed_mnx_identity"
    assert review(packet, dict(members, a=dict(members["a"], inchikey="other"))) == "unconfirmed_mnx_identity"


def test_symmetric_ligands_still_need_the_exact_checkable_drawings():
    from src.agd_ionic_sites import _validated

    g = "N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N"
    assert classify(_validated((g, "C6FeN6", -4), False))[0] == "equivalent_octahedral"
    assert classify(_validated((g, "C6FeN6", -3), False))[0] == "unsupported_geometry"
    assert classify(_validated((g, "C6FeN5", -4), False))[0] == "unsupported_geometry"
