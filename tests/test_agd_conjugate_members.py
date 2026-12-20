"""Synthetic, complete-column controls for O-conjugate membership."""
import json
import unittest

from rdkit import Chem, rdBase

from src import agd_conjugate_members as members


class Drawings:
    """Only the read-only annotation_molecule query is supported."""
    def __init__(self):
        self.rows = {}

    def execute(self, sql, params):
        assert sql.startswith("SELECT packet,graph FROM annotation_molecule")
        self.row = self.rows.get(params[0])
        return self

    def fetchone(self):
        return self.row

    def term(self, key, drawing, formula, charge, q):
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(drawing)
            ik = Chem.MolToInchiKey(mol) if "*" not in drawing else None
        packet = dict(id=key, smiles=drawing, formula=formula, charge=charge, inchikey=ik)
        self.rows[key] = json.dumps(packet), Chem.MolToSmiles(mol) if ik else ""
        return dict(accession=key, signed_coefficient=str(q), coefficient="1", formula=formula,
                    side="left" if q < 0 else "right", location="", charge=str(charge), inchikey=ik)


class TestConjugateMembers(unittest.TestCase):
    def setUp(self):
        self.db = Drawings()
        term = self.db.term
        donor = term("D", "CO[C@@H](F)C(=O)[O-]", "C3H4FO3", -1, -1)
        leaving = term("L", "C[O-]", "CH3O", -1, 1)
        self.proton = term("H", "[H+]", "H", 1, 1)
        self.base = dict(rhea_status="Approved", source_balance=True, source_transport=False,
                         known_source_locations=[], source_parse_issues=[], chemistry_issues=[])
        self.outer = dict(self.base, complete_structure=False, participants=[
            donor, leaving, term("RH", "*[H]", "HR", 0, -1),
            term("RG", "*[C@H](F)C(=O)[O-]", "C2HFO2R", -1, 1), self.proton])
        self.fixed = [donor.copy(), leaving.copy()]

    def column(self, a="CCO", af="C2H6O", product="CCO[C@H](F)C(=O)[O-]", pf="C4H6FO3", ion=False):
        terms = self.fixed + [self.db.term("A", a, af, -int(ion), -1),
                              self.db.term("P", product, pf, -1, 1)]
        if not ion:
            terms.append(self.proton.copy())
        return dict(self.base, complete_structure=True, participants=terms)

    def check(self, row, sign=1):
        return members.check(self.db, self.outer, row, sign)

    def test_whole_graph_and_composed_orientation(self):
        child = self.column()
        result = self.check(child)
        self.assertEqual(result["mode"], "direct_RH")
        self.assertEqual(result["forward"]["restored_product"], result["aligned_child_column"]["P"]["graph"])
        self.assertEqual(result["reverse"]["restored_acceptor"], "CCO")
        self.assertEqual(result["child_protons"], 1)
        self.assertIsNone(self.check(child, -1))
        for term in child["participants"]:
            q = -int(term["signed_coefficient"])
            term.update(signed_coefficient=str(q), side="left" if q < 0 else "right")
        self.assertEqual(self.check(child, -1)["direction_sign"], -1)
        self.assertIsNone(self.check(child))

    def test_attached_and_remote_oxygen_are_distinct(self):
        attached = self.check(self.column("CC[O-]", "C2H5O", ion=True))
        self.assertEqual(attached["mode"], "attached_O_minus")
        remote = self.check(self.column("OCCCOCC[O-]", "C5H11O3",
                                        "OCCOCCCO[C@H](F)C(=O)[O-]", "C7H12FO5", True))
        self.assertEqual(remote["mode"], "remote_O_minus")
        self.assertNotEqual(remote["forward"]["link_o"], remote["forward"]["protonated_o"])
        for proof in (attached, remote):
            self.assertEqual(proof["parent_protons"] + proof["signed_delta"], proof["child_protons"])
            self.assertEqual(proof["forward"]["formal"], proof["reverse"]["formal"])
            self.assertEqual(proof["child_protons"], 0)
            json.dumps(proof)

    def test_same_formula_wrong_graph_or_stereochemistry(self):
        self.assertIsNone(self.check(self.column(a="COC")))
        self.assertIsNone(self.check(self.column(product="CCO[C@@H](F)C(=O)[O-]")))
        retained = self.db.term("D", "CO[C@H](F)C(=O)[O-]", "C3H4FO3", -1, -1)
        self.outer["participants"][0] = retained
        self.fixed[0] = retained.copy()
        self.assertIsNone(self.check(self.column()))

    def test_symmetric_competing_oxygen_choices_are_not_unique(self):
        self.assertIsNone(self.check(self.column("OCCC[O-]", "C3H7O2",
                                                 "OCCCO[C@H](F)C(=O)[O-]", "C5H8FO4", True)))

    def test_wrong_proton_topology_and_stale_drawings(self):
        child = self.column()
        child["participants"].pop()
        self.assertIsNone(self.check(child))
        self.assertIsNone(self.check(dict(self.column(), source_transport=True)))
        child = self.column()
        child["participants"][2]["side"] = "right"
        self.assertIsNone(self.check(child))
        child = self.column()
        self.db.rows.pop("A")
        self.assertIsNone(self.check(child))
