"""Independent stereochemical and subtype counterexamples."""
import unittest

from rdkit import Chem

from src import agd_local_classes as local


class ChemistryTest(unittest.TestCase):
    def test_epoxide_opposite_openings(self):
        g = "C[C@H]1O[C@H]1CC(=O)[O-]"
        a = local._epoxide(g, "C[C@H](O)[C@@H](O)CC(=O)[O-]")
        b = local._epoxide(g, "C[C@@H](O)[C@H](O)CC(=O)[O-]")
        self.assertEqual({a["inversion_position"], b["inversion_position"]}, {3, 4})
        for other in ("C[C@H](O)[C@H](O)CC(=O)[O-]", "C[C@@H](O)[C@@H](O)CC(=O)[O-]",
                      "CC(O)C(O)CC(=O)[O-]", "CC[C@@H](O)[C@H](O)C(=O)[O-]"):
            self.assertIsNone(local._epoxide(g, other))

    def test_separate_amino_acid_subtypes(self):
        for group, subtype in (("[C@@H](C)", "neutral_nonaromatic_L"),
                               ("[C@@H](Cc1ccccc1)", "aromatic_L"),
                               ("[C@@H](CC(=O)[O-])", "nonneutral_L"), ("C", "glycine")):
            amino = group + "C(=O)[O-]"
            amide = "CC(=O)N" + amino
            aa = Chem.MolToSmiles(Chem.MolFromSmiles("[NH3+]" + amino))
            products = [aa, "CC(=O)[O-]"]
            broad = local._amide(amide, products, False)
            self.assertEqual(broad["subtype"], subtype)
            self.assertEqual(broad["subtype_aligned"], subtype == "neutral_nonaromatic_L")
            self.assertEqual(local._amide(amide, products, True) is not None, subtype == "aromatic_L")

    def test_alpha_nitrogen_required(self):
        self.assertIsNone(local._amide("CC(=O)NCCCC[C@H]([NH3+])C(=O)[O-]",
                                       ["CC(=O)[O-]", "[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]"], False))
        self.assertIsNone(local._amide("CC(=O)N[C@H](C)C(=O)[O-]",
                                       ["CC(=O)[O-]", "C[C@@H]([NH3+])C(=O)[O-]"], False))
        self.assertIsNone(local._amide("CC(=O)N[C@@H](C)C(=O)[O-]",
                                       ["CC(=O)[O-]", "C[C@@H]([NH3+])C(=O)[O-]"], False))
