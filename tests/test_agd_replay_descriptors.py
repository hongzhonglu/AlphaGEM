"""Independent negatives: unplaced locants, alternative labels and side ordering."""
from src.agd_replay_descriptors import conflict


def test_original_stereo_not_erased_by_charge_or_conjugation():
    known = "CC=C/C=C/C(=O)O"
    assert not conflict("", known, "C/C=C/C=C/C(=O)[O-]")
    assert conflict("", known, r"C/C=C/C=C\C(=O)[O-]") == "original_stereo_conflict"
    assert conflict("", "O=C(O)[C@H](O)C", "C[C@H](O)C(=O)[O-]") == "original_stereo_conflict"
    assert not conflict("", "O=C(O)[C@H](O)C", "C[C@@H](O)C(=O)[O-]")
    assert conflict("", "CCO", "COC") == "original_connectivity_conflict"
    assert not conflict("", "C[C@@H](O)C(=O)O", "CC(O)C(=O)O")


def test_equal_counts_do_not_allow_swapping_numbered_positions():
    acid = "O=C(O)[C@H](O)[C@@H](O)C"
    assert not conflict("(2R,3S)-2,3-dihydroxybutanoic acid", "", acid)
    assert conflict("(2S,3R)-2,3-dihydroxybutanoic acid", "", acid) == "acid_locant_conflict"
    diene = r"C/C=C/C=C\C(=O)O"
    assert not conflict("(2Z,4E)-2,4-hexadienoic acid", "", diene)
    assert conflict("(2E,4Z)-2,4-hexadienoic acid", "", diene) == "acid_locant_conflict"


def test_hydroxyacyl_coa_c3_is_not_a_cofactor_stereocentre():
    # Minimal thioester with one S and one R in both orientations.
    acyl_s = "C[C@H](O)CC(=O)SC[C@H](O)C"
    acyl_r = "C[C@@H](O)CC(=O)SC[C@@H](O)C"
    for name in ["3(S)-hydroxybutanoyl-CoA", "(3S)-3-hydroxybutanoyl Coenzyme A",
                 "Cis-(3S)-hydroxytetradec-7-enoyl-CoA"]:
        assert not conflict(name, "", acyl_s)
        assert conflict(name, "", acyl_r) == "acyl_coa_c3_conflict"
    assert conflict("(3R)-3-hydroxybutanoyl-CoA", "", acyl_s) == "acyl_coa_c3_conflict"
    for name in ["13(S)-hydroxyacyl-CoA", "hydroxyacyl-CoA", "3(S)-hydroxyacyl-ACP"]:
        assert not conflict(name, "", acyl_r)
    name = "3(S)-hydroxybutanoyl-CoA"
    assert not conflict(name, "", "CC(O)CC(=O)SC[C@@H](O)C")
    assert not conflict(name, "", "C[C@@H](O)CC(=O)SCCSC(=O)C[C@@H](O)C")
    assert not conflict(name, "", "C[C@@H](O)CC(=O)S.CC(=O)SC[C@@H](O)C")


def test_mixed_descriptors_and_underdetermined_labels_are_not_negatives():
    graph = r"CCCCC/C=C\C/C=C\CCCCCC[C@@H](OO)C(=O)[O-]"
    assert not conflict("(2R,9Z,12Z)-2-hydroperoxyoctadecadienoate", graph, graph)
    assert conflict("(2S,9Z,12Z)-2-hydroperoxyoctadecadienoate", graph, graph)
    assert not conflict("S-acetylcysteine", "", "CC(=O)SC[C@H](N)C(=O)O")
    assert not conflict("(2R)-hydroxypropanoic acid", "", "CC(O)C(=O)O")
    assert not conflict("trans-lactone", "", r"C/C=C\C1CCOC1=O")
    assert not conflict("cis-1,2-cyclohexanediol", "", "O[C@H]1CCCC[C@@H]1O")
    assert not conflict("racemic (R)-acid", "", "C[C@H](O)C(=O)O")


def test_amino_acid_series_does_not_use_one_global_cip_label():
    for g in ["N[C@@H](CS)C(=O)O", "[NH3+][C@@H](CS)C(=O)[O-]"]:
        assert not conflict("L-cysteine", "", g)
        assert conflict("D-cysteine", "", g) == "amino_acid_series_conflict"
    assert not conflict("L-alanine", "", "N[C@@H](C)C(=O)O")
    assert not conflict("D-glucose", "", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")


def test_position_and_configuration_are_independent_negatives():
    name = "2-Acyl-sn-glycero-3-phosphoethanolamine"
    assert not conflict(name, "", "CC(=O)O[C@H](CO)COP(=O)([O-])OCC[NH3+]")
    assert not conflict(name, "", "CC(=O)OC(CO)COP(=O)([O-])OCC[NH3+]")
    assert conflict(name, "", "CC(=O)O[C@@H](CO)COP(=O)([O-])OCC[NH3+]") == "sn_glycerol_configuration_conflict"
    assert conflict(name, "", "CC(=O)OCC(O)COP(=O)([O-])OCC[NH3+]") == "sn_acyl_position_conflict"
    dag = "CC(=O)OC[C@@H](CO)OC(=O)C"
    assert conflict("1,2-diacyl-sn-glycerol", "", dag) == "sn_glycerol_configuration_conflict"
    assert not conflict("2,3-diacyl-sn-glycerol", "", dag)


def test_acyclic_double_bonds_and_phosphate_resonance():
    assert conflict("Trans4Decenoyl Coenzyme A", "", r"CCCCC/C=C\CCC(=O)SC") == "acyclic_alkene_geometry_conflict"
    assert not conflict("Trans4Decenoyl Coenzyme A", "", "CCCCC/C=C/CCC(=O)SC")
    assert not conflict("trans-2-butenoic acid", "", "CC=CC(=O)O")
    example = "CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C(C)=C/COP(=O)([O-])OP(=O)([O-])[O-]"
    assert conflict("geranylgeranyl pyrophosphate, (Z,e,e)-isomer", "", example) == "double_bond_descriptor_conflict"
    assert not conflict("tri-trans-prenyl diphosphate", "", example)
    assert conflict("di-trans-prenyl diphosphate", "", example) == "prenyl_geometry_conflict"


def test_aldehydo_requires_a_cyclic_contradiction_not_merely_absence():
    name = "aldehydo-D-allose"
    assert conflict(name, "", "OC[C@H]1O[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O") == "cyclic_instead_of_named_aldehyde"
    assert not conflict(name, "", "O=CC(O)C(O)C(O)C(O)CO")
    assert not conflict("aldehydo-N-glycolylneuraminate", "", "O=C(CO)NC(C(O)C(O)C(O)CO)C(O)CC(=O)C(=O)[O-]")
