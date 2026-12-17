"""Family evidence must retain signed slot identity, chemical forms and coupling."""

from fractions import Fraction

from src.agd_rescue_authority import _coupling, _descendant, _identity, _path


def test_generic_deprotonation_replays_the_same_attachment_and_stereo():
    original = ("acid", "C2H2FO2R", "0", "*[C@H](F)C(O)=O")
    status, proof = _identity(original, "*[C@H](F)C([O-])=O", "C2HFO2R", "-1", True)
    assert status == "ok"
    assert [e[-1] for e in proof["forward"]] == [-1]
    assert [e[-1] for e in proof["reverse"]] == [1]
    assert _identity(original, "*[C@@H](F)C([O-])=O", "C2HFO2R", "-1", True)[0] != "ok"
    assert _identity(original, "*OC([O-])=CF", "C2HFO2R", "-1", True)[0] != "ok"


def test_named_path_is_directed_and_can_contain_a_cycle():
    parents = {"C": {"B"}, "B": {"C", "A"}}
    assert _path("C", "A", parents) == ("C", "B", "A")
    assert _path("A", "C", parents) is None
    assert _path("C", "C", parents) is None


def test_subclass_needs_fixed_identity_and_a_signed_bijection():
    def term(key, q, formula, fixed=True):
        return dict(accession=key, formula=formula, charge="0", signed_coefficient=str(q),
                    inchikey=key if fixed else None)

    parent = dict(participants=[term("acid", -1, "CHO2R", False), term("alcohol", -1, "CH4O"),
                                term("ester", 1, "C2H3O2R", False), term("water", 1, "H2O")])
    child = dict(rhea_status="Approved", complete_structure=True, source_transport=False,
                 known_source_locations=[], participants=[term("acetate", 1, "C2H4O2"),
                 term("alcohol", 1, "CH4O"), term("methyl_acetate", -1, "C3H6O2"), term("water", -1, "H2O")])
    parents = {"acetate": {"acid"}, "methyl_acetate": {"ester"}}
    assert _descendant(parent, child, -1, parents)[0] == "ok"
    assert _descendant(parent, child, 1, parents)[0] != "ok"
    assert _descendant(parent, child, -1, {})[0] == "child_no_unique_is_a"
    child["participants"][1]["inchikey"] = "isomer"
    assert _descendant(parent, child, -1, parents)[0] == "child_fixed_identity"


def test_transport_keeps_cofactors_on_the_correct_side():
    source = [("moved", 0, -1), ("moved", 1, 1), ("water", 0, -1)]
    target = [("cargo", 1, Fraction(-1)), ("cargo", 0, Fraction(1))]
    graphs = {"a": "O", "cargo": "CC"}
    compounds = {"water": ("H2O", "H2O", "0", "O")}
    assert _coupling(source, "cargo", "moved", target, graphs, compounds) == []
    assert _coupling(source, "cargo", "moved", target + [("a", 0, -1)], graphs, compounds) == []
    matches = _coupling(source, "cargo", "moved", target + [("a", 1, -1)], graphs, compounds)
    assert matches == [dict(roles=(1, 0), scale="1", edits={})]


def test_published_bridge_is_not_interpreted_as_a_terminal_substituent():
    original = ("diacid", "C2O4R", "-2", "O=C([O-])*C(=O)[O-]")
    assert _identity(original, "[O-]C(=O)*C([O-])=O", "C2O4R", "-2", True)[0] == "ok"
    assert _identity(original, "[O-]C(=O)*C([O-])=O", "C2O4R", "-1", True)[0] != "ok"
    assert _identity(original, "[O-]C(=O)*C([O-])=O", "C2O4R2", "-2", True)[0] != "ok"
