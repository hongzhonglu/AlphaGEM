"""Synthetic graph and signed-column tests (no database mutations)."""
import json
import sqlite3
import unittest

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_shared_group as shared


class TestConservedFragment(unittest.TestCase):
    def setUp(self):
        self.db = sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.execute("CREATE TABLE annotation_molecule(source, accession, packet)")

    def row(self, *structures):
        terms = []
        for mid, q, graph in structures:
            cid = "CHEBI:" + str(mid)
            mol = Chem.MolFromSmiles(graph)
            key = "" if "*" in graph else Chem.MolToInchiKey(mol)
            f = CalcMolFormula(mol).replace("*", "R")
            data = dict(source="Rhea", id=cid, charge=0, smiles=graph, formula=f, inchikey=key)
            self.db.execute("INSERT INTO annotation_molecule VALUES ('Rhea', ?, ?)",
                            (cid, json.dumps(data)))
            terms.append(dict(accession=cid, signed_coefficient=str(q), side="left" if q < 0 else "right",
                              coefficient=str(abs(q)), charge="0", formula=f, inchikey=key, location=""))
        return dict(complete_structure=all(t["inchikey"] for t in terms), participants=terms,
                    rhea_status="Approved", known_source_locations=[], source_parse_issues=[],
                    source_balance=True, source_transport=False)

    def pair(self, a, b):
        outer = self.row((1, -1, "F[C@H](Cl)*"), (2, 1, "F[C@@H](Cl)*"))
        inner = self.row((3, -1, "F[C@H](Cl)" + a), (4, 1, "F[C@@H](Cl)" + b))
        return shared.check(self.db, outer, inner, 1)

    def test_chiral_tail(self):
        proof = self.pair("[C@H](Br)C", "[C@H](Br)C")
        self.assertTrue(proof["stereo_roundtrip"])
        self.assertIn("@", proof["pair"][0]["rooted_fragment"])
        json.dumps(proof)

    def test_tail_stereocenter_changed(self):
        self.assertIsNone(self.pair("[C@H](Br)C", "[C@@H](Br)C"))

    def test_tail_alkene_changed(self):
        self.assertIsNone(self.pair("C/C=C/C", "C/C=C\\C"))

    def test_same_formula_different_attachment(self):
        self.assertIsNone(self.pair("CCC", "C(C)C"))

    def test_preserve_declared_orientation(self):
        outer = self.row((1, -1, "CC/C=C/*"), (2, 1, "CC/C=C\\*"))
        inner = self.row((3, 1, "CC/C=C/CCC"), (4, -1, "CC/C=C\\CCC"))
        self.assertIsNone(shared.check(self.db, outer, inner, 1))
        self.assertIsNone(shared.check(self.db, outer, inner, 0))
        self.assertEqual(shared.check(self.db, outer, inner, -1)["parent_sign"], -1)

    def test_fixed_identity_and_coefficient(self):
        outer = self.row((1, -1, "CC/C=C/*"), (2, 1, "CC/C=C\\*"),
                         (5, -1, "COC"), (6, 1, "CCO"))
        inner = self.row((3, -1, "CC/C=C/CCC"), (4, 1, "CC/C=C\\CCC"),
                         (5, -1, "COC"), (6, 1, "CCO"))
        self.assertEqual(shared.check(self.db, outer, inner, 1)["fixed"]["CHEBI:5"], "-1")
        for term in inner["participants"][2:]:
            term.update(signed_coefficient=str(int(term["signed_coefficient"]) * 2), coefficient="2")
        self.assertIsNone(shared.check(self.db, outer, inner, 1))
        other = self.row((3, -1, "CC/C=C/CCC"), (4, 1, "CC/C=C\\CCC"),
                         (7, -1, "COC"), (6, 1, "CCO"))
        self.assertIsNone(shared.check(self.db, outer, other, 1))

    def test_indistinguishable_cuts(self):
        outer = self.row((1, -1, "CC/C=C/*"), (2, 1, "CC/C=C\\*"))
        inner = self.row((3, -1, "CC/C=C/CC"), (4, 1, "CC/C=C\\CC"))
        self.assertIsNone(shared.check(self.db, outer, inner, 1))

    def test_malformed_core(self):
        for g, f in [("*", "R"), ("*C*", "CH2R2"), ("*CC", "C2H4R"),
                     ("*CC", "C2H5X"), ("*=CC", "C2H4R"), ("*CC.O", "C2H7OR")]:
            self.assertIsNone(shared._pattern(dict(smiles=g, formula=f, charge=0)))


if __name__ == "__main__":
    unittest.main()
