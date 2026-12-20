"""Synthetic, balanced lipid columns; no identifiers select a reaction."""
import re
import unittest

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src import agd_class_lipids as lipid


def evidence(head, note, reactant, *products):
    parent, = [name for name, kind in lipid._EQUATIONS.items() if kind == head]
    row = dict(rhea_status="Approved", source_balance=True, source_parse_issues=[],
               known_source_locations=[], source_transport=False, complete_structure=True,
               participants=[])
    info = dict(identity=[], sign=1, registered_sign=-1, parent_equation=parent, parent_notes=note)
    with rdBase.BlockLogs():
        for index, string in enumerate((reactant, "O", "[H+]", *products)):
            mol = Chem.MolFromSmiles(string)
            f = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
            key, z = Chem.MolToInchiKey(mol), Chem.GetFormalCharge(mol)
            q = -1 if index < 2 else 1
            tag = f"slot{index}"
            row["participants"].append(dict(accession=tag, signed_coefficient=str(q), location="",
                                             formula=f, charge=str(z), inchikey=key))
            info["identity"].append(dict(chebi=tag, graph=Chem.MolToSmiles(mol), inchikey=key,
                                         charge=z, formula=f, same_identity=True,
                                         registered_q=str(-q), source_q=str(q)))
    return row, info


class LipidTest(unittest.TestCase):
    substrate = "CC(=O)OC[C@H](COP(=O)([O-])[O-])OC(=O)CC"
    lysolipid = "OC[C@H](COP(=O)([O-])[O-])OC(=O)CC"
    acetate = "CC(=O)[O-]"

    def test_sn1_not_sn2(self):
        args = evidence("phosphate", lipid._SN2, self.substrate, self.lysolipid, self.acetate)
        self.assertEqual(lipid.verify(*args)["proof"]["cleavage"], "sn1_ester")
        different = "CC(=O)OC[C@H](COP(=O)([O-])[O-])O"
        args = evidence("phosphate", lipid._SN2, self.substrate, different, "CCC(=O)[O-]")
        self.assertIsNone(lipid.verify(*args))

    def test_epimer_and_undocumented_exclusions(self):
        args = evidence("phosphate", lipid._SN2, self.substrate.replace("@", "@@"),
                        self.lysolipid.replace("@", "@@"), self.acetate)
        self.assertIsNone(lipid.verify(*args))
        row, info = evidence("phosphate", lipid._SN2, self.substrate, self.lysolipid, self.acetate)
        info["parent_notes"] += " -!- No such activity."
        self.assertIsNone(lipid.verify(row, info))

    def test_headgroup(self):
        note = lipid._PC_PE + " -!- " + lipid._NO_TRANSFER
        text = self.substrate.replace("[O-])[O-]", "[O-])OCCNC(=O)C")
        args = evidence("N_acyl_ethanolamine", note, text, self.substrate, "OCCNC(=O)C")
        self.assertEqual(lipid.verify(*args)["proof"]["cleavage"], "phosphodiester")
        pe = self.substrate.replace("[O-])[O-]", "[O-])OCC[NH3+]")
        args = evidence("N_acyl_ethanolamine", note, pe, self.substrate, "OCC[NH3+]")
        self.assertIsNone(lipid.verify(*args))

    def test_registered_sign(self):
        row, info = evidence("phosphate", lipid._SN2, self.substrate, self.lysolipid, self.acetate)
        info["identity"][0]["registered_q"] = "-1"
        self.assertIsNone(lipid.verify(row, info))
