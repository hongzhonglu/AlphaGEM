"""BiGG parent recovery needs both an address and an independent whole column."""

from src.agd_direct_parent import _verify
from src.agd_ionic_assignments import _signature


def _sample(specs, col, source, replay, edited=False):
    terms = [[m, k, q, source.get(m, specs[m][3])] for m, k, q in col]
    molecules = {"x" + m: dict(graph=g, name=specs[m][0], formula=specs[m][1], charge=specs[m][2],
                         evidence=[], provenance="direct_xml_full_key") for m, k, q, g in terms}
    data = dict(chemical_key=_signature(terms)[1], crossed=sorted("x" + m for m in source),
                packet=dict(terms=[["x" + m, k, q] for m, k, q in col]), molecules=molecules)
    forms = {m: dict(edits=edited, spec=specs[m]) for m in source}
    if edited:
        forms["a"]["spec"] = ("amine", "C3H9NO4P", -1, replay[0][3])
    return data, _signature(replay), replay, specs, forms, col


def _stereo():
    specs = {m: ("2-butene", "C4H8", 0, "CC=CC") for m in ("a", "b")}
    col = [["a", 0, "-1"], ["b", 1, "1"]]
    source = dict.fromkeys(specs, "C/C=C/C")
    return _sample(specs, col, source, [[m, k, q, source[m]] for m, k, q in col])


def _ionic():
    specs = {"a": ("amine", "C3H10NO4P", 0, "COP(=O)(O)OCCN"),
             "b": ("isomer", "C3H10NO4P", 0, "CCOP(=O)(O)OCN"),
             "h": ("H+", "H", 1, "[H+]")}
    col = [["a", 0, "-1"], ["b", 0, "1"]]
    source = {"a": "COP(=O)([O-])OCC[NH3+]"}
    replay = [["a", 0, "-1", "COP(=O)([O-])OCCN"], ["b", 0, "1", specs["b"][3]],
              ["h", 0, "-1", "[H+]"]]
    return _sample(specs, col, source, replay, True)


def test_stereo_refinement_requires_both_compartments_and_original_names():
    case = _stereo()
    decision, proof = _verify(*case)
    assert decision == "verified" and proof["match"] == "exact_column"
    case[0]["molecules"]["xa"]["name"] = "other"
    assert _verify(*case)[0] == "no_original_label_or_key"
    case = _stereo()
    case[0]["crossed"].remove("xb")
    assert _verify(*case)[0] == "no_original_label_or_key"


def test_alternative_isomer_and_modified_original_slots_cannot_be_rescued():
    data, record, terms, specs, forms, col = _stereo()
    other = [[m, k, q, "C/C=C\\C"] for m, k, q, _ in terms]
    assert _verify(data, _signature(other), other, specs, forms, col)[0] == "distinct_column"
    col[0][2] = "-2"
    assert _verify(data, record, terms, specs, forms, col)[0] == "original_stoichiometry_conflict"


def test_reversible_ionic_replay_keeps_both_signatures_and_the_local_proton():
    decision, proof = _verify(*_ionic())
    assert decision == "verified" and proof["match"] == "reversible_ionic"
    assert proof["source_chemical_key"] != proof["replay_chemical_key"]
    assert proof["proofs"]["a"]["forward"]["delta"] == -1
    assert proof["proofs"]["a"]["reverse"]["delta"] == 1
    assert proof["ledger"]["target_h"] == "-1" and proof["ledger"]["source_h"] == "0"


def test_deleting_the_proton_or_moving_it_across_roles_fails():
    data, record, terms, specs, forms, col = _ionic()
    no_h = terms[:-1]
    assert _verify(data, _signature(no_h), no_h, specs, forms, col)[0] != "verified"
    terms[-1][1] = 1
    assert _verify(data, _signature(terms), terms, specs, forms, col)[0] == "distinct_column"
