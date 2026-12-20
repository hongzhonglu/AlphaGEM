"""Position checks must survive atom reordering and reject broader name matches."""
import json

from rdkit import Chem

from src.agd_position_rules import assess


def _expect(state, name, original, graph):
    status, detail = assess(name, original, graph)
    assert status == state, detail
    assert detail.get("rule") and json.loads(json.dumps(detail)) == detail
    if graph and original:
        mol = Chem.MolFromSmiles(graph)
        order = list(range(mol.GetNumAtoms()))[::-1]
        reversed_graph = Chem.MolToSmiles(Chem.RenumberAtoms(mol, order), canonical=False)
        assert assess(name, original, reversed_graph) == (status, detail)
    return detail


def test_ring_face_is_not_the_exocyclic_alkene():
    name = "Cis-3-(3-carboxyethenyl)-3,5-cyclohexadiene-1,2-diol"
    skeleton = "O=C([O-])C=CC1=CC=CC(O)C1O"
    for direction in ("/", "\\"):
        graph = "O=C([O-])/C=C" + direction + "C1=CC=C[C@@H](O)[C@H]1O"
        result = _expect("compatible", name, skeleton, graph)
        assert result["observed"] == "cis"
        _expect("conflict", name, skeleton, graph.replace("[C@H]", "[C@@H]"))
        _expect("unresolved", name.replace("ethenyl", "ethyl"), skeleton, graph)


def test_fused_ring_mirror_pair_preserves_trans():
    name = "1,2-Dihydroxy-1,2-dihydronaphthalene, (trans)-isomer"
    source = "OC1C=Cc2ccccc2C1O"
    for graph in ("O[C@H]1C=Cc2ccccc2[C@@H]1O", "O[C@@H]1C=Cc2ccccc2[C@H]1O"):
        _expect("compatible", name, source, graph)
    _expect("conflict", name, source, "O[C@@H]1c2ccccc2C=C[C@@H]1O")
    _expect("unresolved", name, source, source)


def test_acid_numbering_and_ordered_epoxide_centres():
    name = "13-hydroperoxy-(9Z,11E)-octadecadienoic acid"
    graph = r"CCCCC[C@H](/C=C/C=C\CCCCCCCC(=O)[O-])OO"
    source = graph.replace("[C@H]", "C")
    _expect("compatible", name, source, graph)
    _expect("conflict", name.replace("9Z,11E", "9E,11Z"), source, graph)
    _expect("conflict", name.replace("13-", "12-"), source, graph)
    _expect("unresolved", name.replace("9Z,11E", "9Z,9E"), source, graph)
    _expect("unresolved", name.replace("9Z,11E", "9Z"), source, graph)
    branched = graph.replace("CCCCC", "CC(C)CC", 1)
    _expect("unresolved", name, branched, branched)
    epoxy = "10-Hydroxy-11S,12S-Epoxy-5Z,8Z,14Z-Eicosatrienoic Acid"
    acid = r"CCCCC/C=C\C[C@@H]1O[C@H]1[C@H](O)/C=C\C/C=C\CCCC(=O)[O-]"
    _expect("compatible", epoxy, acid, acid)
    _expect("conflict", epoxy.replace("11S", "11R"), acid, acid)


def test_sugar_stereochemistry_is_a_local_projection():
    name = "D-fructose 6-phosphate"
    original = "O=C(CO)C(O)C(O)C(O)COP(=O)([O-])[O-]"
    graph = "O=C(CO)[C@@H](O)[C@H](O)[C@H](O)COP(=O)([O-])[O-]"
    _expect("compatible", name, original, graph)
    _expect("conflict", name, original, graph.replace("@@", "@"))
    _expect("unresolved", "D-fructose 1-phosphate", original, graph)
    _expect("unresolved", "GDP-L-fucose", original, graph)


def test_additional_nucleoside_inversion_is_not_a_sugar_match():
    name = "DTDP-4-amino-4,6-dideoxy-D-galactose"
    source = "Cc1cn(C2CC(O)C(COP(=O)([O-])OP(=O)([O-])OC3OC(C)C([NH3+])C(O)C3O)O2)c(=O)[nH]c1=O"
    graph = ("Cc1cn([C@H]2C[C@H](O)[C@@H](COP(=O)([O-])OP(=O)([O-])O[C@H]3O[C@H](C)"
             "[C@H]([NH3+])[C@H](O)[C@H]3O)O2)c(=O)[nH]c1=O")
    valid = _expect("compatible", name, source, graph)
    flipped = _expect("conflict", name, source, graph.replace("[C@H]2", "[C@@H]2"))
    assert flipped["observed"][0] == valid["expected"][0]
    assert flipped["observed"][1] != valid["expected"][1]


def test_normalize_phosphate_only_and_retain_known_stereochemistry():
    name = "GDP-L-fucose"
    source = ("C[C@@H]1OC(OP(=O)(O)OP(=O)(O)OC[C@H]2O[C@@H](n3cnc4c(=O)[nH]c(N)nc43)"
              "[C@H](O)[C@@H]2O)[C@@H](O)[C@H](O)[C@@H]1O")
    graph = source.replace("1OC(", "1O[C@H](").replace("P(=O)(O)", "P(=O)([O-])")
    assert _expect("compatible", name, source, graph)["reference"] == "terminal_phosphate"
    _expect("unresolved", name, source, graph.replace("[C@@H]1", "[C@H]1", 1))
    _expect("unresolved", name, source, graph.replace("nc43", "cc43"))


def test_steroid_side_chain_does_not_resolve_the_nucleus():
    name = "(22R,23R)-28-Homocastasterone"
    source = ("CC[C@@H](C(C)C)[C@@H](O)[C@H](O)[C@@H](C)C1CCC2C3CC(=O)[C@H]4C[C@H](O)"
              "[C@H](O)C[C@]4(C)C3CC[C@@]21C")
    complete = ("CC[C@@H](C(C)C)[C@@H](O)[C@H](O)[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC(=O)"
                "[C@H]4C[C@H](O)[C@H](O)C[C@]4(C)[C@H]3CC[C@]12C")
    detail = _expect("unresolved", name, source, complete)
    assert detail["observed"] == detail["expected"] == "RR"
    _expect("conflict", name.replace("22R", "22S"), source, complete)


def test_no_optical_sign_guess_or_source_free_assignment():
    for tag in ("@", "@@"):
        _expect("unresolved", "2-Butanol, (-)-isomer", "CCC(C)O", f"CC[C{tag}H](C)O")
    _expect("unresolved", "Glutamic acid, (D)-isomer", "", "N[C@H](CCC(=O)O)C(=O)O")
    _expect("unresolved", "Glutamic acid, (D)-isomer", "CCO", "N[C@H](CCC(=O)O)C(=O)O")
    _expect("unresolved", "Glutamic acid, (D)-isomer mixture", "NC(CCC(=O)O)C(=O)O",
            "N[C@H](CCC(=O)O)C(=O)O")
