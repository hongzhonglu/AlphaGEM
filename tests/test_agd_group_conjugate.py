"""Synthetic checks for formal graph replacements, independent of release files."""
import json
import unittest

from rdkit import Chem, rdBase

from src import agd_group_conjugate as conjugate


class Drawings:
    def __init__(self):
        self.rows = {}

    def execute(self, sql, args):
        self.row = self.rows[args[0]]
        return self

    def fetchone(self):
        return self.row

    def term(self, key, graph, formula, charge, q):
        fixed = "*" not in graph
        with rdBase.BlockLogs():
            ik = Chem.MolToInchiKey(Chem.MolFromSmiles(graph)) if fixed else None
        self.rows[key] = (json.dumps(dict(id=key, smiles=graph, formula=formula, charge=charge, inchikey=ik)),
                          graph if fixed else "")
        return dict(accession=key, signed_coefficient=str(q), formula=formula, charge=str(charge),
                    location="", inchikey=ik)


class ConjugateCheck(unittest.TestCase):
    def setUp(self):
        self.db = Drawings()
        term = self.db.term
        donor = term("D", "CO[C@@H](F)C(=O)[O-]", "C3H4FO3", -1, -1)
        carrier = term("L", "C[O-]", "CH3O", -1, 1)
        base = dict(rhea_status="Approved", source_balance=True, source_transport=False,
                    known_source_locations=[], source_parse_issues=[])
        self.parent = dict(base, complete_structure=False, participants=[
            donor, carrier, term("RH", "*[H]", "HR", 0, -1),
            term("RG", "*[C@H](F)C(=O)[O-]", "C2HFO2R", -1, 1),
            term("H", "[H+]", "H", 1, 1)])
        self.child = dict(base, complete_structure=True, participants=[
            donor.copy(), carrier.copy(), term("A", "CC[O-]", "C2H5O", -1, -1),
            term("P", "CCO[C@H](F)C(=O)[O-]", "C4H6FO3", -1, 1)])

    def check_column(self, sign=1):
        return conjugate.check(self.db, self.parent, self.child, sign)

    def test_whole_formal_replacement(self):
        proof = self.check_column()
        self.assertEqual(proof["product_cut"]["release"]["mode"], "exact")
        self.assertEqual(proof["parent_protons"] + proof["signed_delta"], proof["child_protons"])
        self.assertIsNone(self.check_column(-1))
        for t in self.child["participants"]:
            t["signed_coefficient"] = str(-int(t["signed_coefficient"]))
        self.assertEqual(self.check_column(-1)["product"], "P")

    def test_wrong_stereocentre_or_carrier(self):
        self.child["participants"][-1] = self.db.term("P", "CCO[C@@H](F)C(=O)[O-]", "C4H6FO3", -1, 1)
        self.assertIsNone(self.check_column())
        self.assertIsNone(conjugate._pair("CO[C@@H](F)C(=O)[O-]", "CC[O-]", "CC[O-]",
                                           "CCO[C@H](F)C(=O)[O-]", "*[C@H](F)C(=O)[O-]"))

    def test_proton_is_not_optional(self):
        self.parent["participants"][-1]["signed_coefficient"] = "-1"
        self.assertIsNone(self.check_column())
        self.parent["participants"].pop()
        self.assertIsNone(self.check_column())

    def test_only_local_n_resonance(self):
        mol = Chem.MolFromSmiles("Cc1nn[n-]n1")
        index = next(a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() == -1)
        reference = Chem.MolToSmiles(Chem.MolFromSmiles("Cc1nnn[n-]1"))
        self.assertEqual(conjugate._resonance(mol, reference, index)["mode"], "local_aromatic_n_resonance")
        self.assertIsNone(conjugate._resonance(mol, "Cc1nnn[nH]1", index))
