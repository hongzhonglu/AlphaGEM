"""Tests for chemistry-only replay, using synthetic source IDs throughout."""
import unittest

from src import agd_clause_discrepancy as audit


class DiscrepancyTest(unittest.TestCase):
    def test_column_orientation_is_global(self):
        src = dict(complete_structure=True, source_balance=True, source_parse_issues=[],
                   known_source_locations=[], source_transport=False, participants=[
                       dict(graph=a, inchikey=a, formula="CH2", charge=0, signed_coefficient=q)
                       for a, q in (("A", "-1"), ("B", "1"))])
        parts = [dict(smiles=a, inchikey=a, formula="CH2", charge=0, role=0, q=q) for a, q in (("A", 1), ("B", -1))]
        self.assertEqual(audit._orientation(parts, src), -1)
        for delta in (dict(q=1), dict(role=1), dict(charge=-1), dict(inchikey="C"), dict(smiles="C")):
            self.assertEqual(audit._orientation([parts[0], dict(parts[1], **delta)], src), 0)

    def test_repeat_bounds_need_both_slots_and_the_same_starter(self):
        generic = dict(equation="C00100 + n C00101 <=> C00102 + n C00103",
                       comment="multistep-reaction (n = 10-55)")
        for n in (8, 10, 55, 56):
            fixed = dict(equation=f"C00100 + {n} C00101 <=> C00104 + {n} C00103")
            self.assertEqual(audit._range_check(fixed, generic)["in_range"], 10 <= n <= 55)
        for text in ("C00100 + 8 C00101 <=> C00104 + 9 C00103",
                     "C00999 + 8 C00101 <=> C00104 + 8 C00103",
                     "C00100 + 8 C00101 + 8 C00103 <=> C00104"):
            self.assertIsNone(audit._range_check(dict(equation=text), generic))

    def test_parent_ec_is_not_direct_child_support(self):
        eq = "A + a quinone = B + a quinol"
        notes = "(EC 1.2.3.4) uses quinone as electron acceptor."
        edges = [dict(child="x", parent="y"), dict(child="y", parent="z")]
        sources = {"x": dict(ec=[]), "y": dict(ec=[]), "z": dict(equation=eq, ec=["1.2.3.4"])}
        args = (sources, {"z": {"id": "r"}}, {"1.2.3.4": {eq}})
        proof, = audit._other_paths(["x"], edges, *args, notes)
        self.assertFalse(proof["explicit_on_child"])
        self.assertEqual(proof["path"], ["x", "y", "z"])
        self.assertEqual(audit._other_paths(["x"], edges[1:], *args, notes), [])
        self.assertEqual(audit._other_paths(["x"], edges, *args, ""), [])
        sources["x"]["ec"] = ["1.2.3.4"]
        proof, = audit._other_paths(["x"], edges, *args, notes)
        self.assertTrue(proof["explicit_on_child"])

    def test_oxygen_alone_does_not_prove_substitution(self):
        src = dict(participants=[dict(name=name, signed_coefficient=q, inchikey=name)
                                 for name, q in (("A", "-1"), ("B", "1"),
                                                 ("fumarate", "-1"), ("succinate", "1"))])
        parts = [dict(role=0, smiles=name, inchikey=name, mid=name, q=q)
                 for name, q in (("A", -1), ("B", 1), ("O=O", -1), ("OO", 1))]
        note = "Molecular oxygen can replace fumarate in vitro."
        self.assertFalse(audit._oxygen(parts, src, note, [], {}))
        self.assertFalse(audit._oxygen(parts, src, "", [], {}))
