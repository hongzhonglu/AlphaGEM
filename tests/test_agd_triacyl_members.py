"""Independent chemical column controls; no external archive required."""
import json
import re
import sqlite3
import unittest

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_triacyl_members as tri


_TRI = "CCCC(=O)OCC(COC(=O)CCC)OC(=O)CCC"
_DAG = "CCCC(=O)OC[C@@H](CO)OC(=O)CCC"
_ACID = "CCCC(=O)[O-]"
_NAME = "2,3-dibutanoyl-sn-glycerol"


class TestTriacyl(unittest.TestCase):
    def setUp(self):
        self.db = sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.execute("CREATE TABLE annotation_source(source,accession,packet)")
        self.db.execute("CREATE TABLE annotation_molecule(source,accession,packet,graph,issue)")
        self.outer = self.row("100", [
            ("W", "O", -1), ("H", "[H+]", 1),
            ("T", "*C(=O)OCC(COC(*)=O)OC(*)=O", -1, "C6H5O6R3"),
            ("D", "*OCC(CO*)O*", 1, "C5H6O5R2"),
            ("F", "*C(=O)[O-]", 1, "CO2R")])
        self.inner = self.row("200", [
            ("W", "O", -1), ("H", "[H+]", 1), ("tri", _TRI, -1),
            (_NAME, _DAG, 1), ("fatty", _ACID, 1)])
        self.db.execute("PRAGMA query_only=ON")

    def row(self, code, entries):
        terms = []
        for name, drawing, q, *formula in entries:
            key = "CHEBI:" + name
            with rdBase.BlockLogs():
                mol = Chem.MolFromSmiles(drawing)
                f = formula[0] if formula else re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
                ik = "" if formula else Chem.MolToInchiKey(mol)
            z = Chem.GetFormalCharge(mol)
            item = dict(source="Rhea", id=key, name=name, smiles=drawing, inchikey=ik, formula=f, charge=z)
            if code == "100" or name not in {"W", "H"}:
                self.db.execute("INSERT INTO annotation_molecule VALUES(?,?,?,?,?)",
                                ("Rhea", key, json.dumps(item), "" if formula else Chem.MolToSmiles(mol),
                                 "missing_or_generic_structure" if formula else ""))
            terms.append(dict(accession=key, name=name, formula=f, charge=str(z), location="",
                              signed_coefficient=str(q), coefficient="1", inchikey=ik or None,
                              side="left" if q < 0 else "right"))
        row = dict(rhea_status="Approved", source_balance=True, source_transport=False,
                   known_source_locations=[], source_parse_issues=[], chemistry_issues=[],
                   participants=terms, master_id=code, complete_structure=code != "100",
                   balance_state="not_recomputed", recommended_disposition="", equation="synthetic " + code,
                   replacement_links=[], pmids=[], direction_aliases=[code], ec=[])
        packet = tri.direct._rhea_record(row, {})
        self.db.execute("INSERT INTO annotation_source VALUES(?,?,?)", ("Rhea", code, json.dumps(packet)))
        return row

    def test_new_center_requires_both_equivalent_cuts_and_original_product(self):
        p = tri.check(self.db, self.outer, self.inner, 1)
        self.assertEqual(p["retained_sn"], [2, 3])
        self.assertEqual(p["cleaved_sn"], 1)
        self.assertEqual(len({x["new_tag"] for x in p["equivalent_cuts"]}), 2)
        self.assertTrue(p["reverse"]["equivalent_arms_restored"])
        self.assertEqual(p["reverse"]["restored"], _TRI)
        self.assertIsNone(tri.check(self.db, self.outer, self.inner, -1))
        json.dumps(p)

    def test_achiral_substrate_does_not_choose_the_enantiomer(self):
        other = _DAG.replace("@@", "@")
        self.assertIsNone(tri._replay(_TRI, other, _ACID, _NAME))
        self.assertIsNone(tri._replay(_TRI, _DAG.replace("[C@@H]", "C"), _ACID, _NAME))
        p = tri._replay(_TRI, other, _ACID, "1,2-dibutanoyl-sn-glycerol")
        self.assertEqual(p["retained_sn"], [1, 2])
        self.assertEqual(p["cleaved_sn"], 3)

    def test_existing_configuration_is_never_rechosen(self):
        original = "CCCC(=O)OC[C@@H](COC(=O)CC)OC(=O)CCC"
        p = tri._replay(original, _DAG, "CCC(=O)[O-]", _NAME)
        self.assertEqual(p["mode"], "configuration_retained")
        self.assertEqual(len(p["equivalent_cuts"]), 1)
        self.assertIsNone(tri._replay(original.replace("@@", "@"), _DAG, "CCC(=O)[O-]", _NAME))
        self.assertIsNone(tri._replay(original.replace("[C@@H]", "C"), _DAG, "CCC(=O)[O-]", _NAME))

    def test_retained_positions_and_fatty_chain_geometry(self):
        middle = "CCCC(=O)OCC(O)COC(=O)CCC"
        self.assertIsNone(tri._replay(_TRI, middle, _ACID, _NAME))
        p = tri._replay(_TRI, middle, _ACID, "1,3-dibutanoylglycerol")
        self.assertEqual(p["cleaved_sn"], 2)
        self.assertIsNone(tri._replay(_TRI, _DAG, "CC(C)C(=O)[O-]", _NAME))
        original = Chem.CanonSmiles("CCCC(=O)OCC(COC(=O)CCC)OC(=O)/C=C/C")
        expected = Chem.CanonSmiles("CCCC(=O)OC[C@@H](CO)OC(=O)/C=C/C")
        flipped = Chem.CanonSmiles("CCCC(=O)OC[C@@H](CO)OC(=O)/C=C\\C")
        name = "2-(2E)-butenoyl-3-butanoyl-sn-glycerol"
        self.assertTrue(tri._replay(original, expected, _ACID, name))
        self.assertIsNone(tri._replay(original, flipped, _ACID, name))

    def test_missing_originals_changed_terms_and_compartments_fail(self):
        for name in ("replacement_links", "known_source_locations"):
            self.assertIsNone(tri.check(self.db, self.outer, dict(self.inner, **{name: ["x"]}), 1))
        for name in ("100", "200"):
            absent = dict(self.outer if name == "100" else self.inner, master_id="absent")
            args = (absent, self.inner) if name == "100" else (self.outer, absent)
            self.assertIsNone(tri.check(self.db, *args, 1))
        self.inner["participants"][0]["name"] = "changed"
        self.assertIsNone(tri.check(self.db, self.outer, self.inner, 1))
        self.inner["participants"][0]["name"] = "W"
        self.db.execute("PRAGMA query_only=OFF")
        self.db.execute("DELETE FROM annotation_molecule WHERE accession='CHEBI:D'")
        self.db.execute("PRAGMA query_only=ON")
        self.assertIsNone(tri.check(self.db, self.outer, self.inner, 1))
