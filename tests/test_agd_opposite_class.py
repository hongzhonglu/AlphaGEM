"""Small negative controls for the read-only whole-equation comparison."""
import json

from rdkit import Chem

from src import agd_opposite_class as opposite


def canonical(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


def sugars():
    broad, concrete, parents = {}, {}, {}
    for i, (core, (family, q)) in enumerate(opposite._SUGARS.items()):
        base = "*n1cnc2c(O)ncnc21" if family == "ribo" and q == 1 else "*n1cnc2c(=O)[nH]cnc21"
        p, c = "p"+str(i), "c"+str(i)
        broad[p] = (q, core, True)
        concrete[c] = (q, opposite.shared._join(core, canonical(base)), False)
        parents[c] = {p}
    return broad, concrete, parents


def test_nucleoside_exact_or_single_local_shift():
    broad, concrete, parents = sugars()
    proof = opposite._nucleosides(broad, concrete, parents)
    assert len(proof["slots"]) == 4
    assert [r["mode"] for r in proof["cross_join"]].count("one_reversible_aromatic_ocn_proton_shift") == 2
    assert not opposite._nucleosides(broad, concrete, {})
    concrete["c1"] = (1, opposite.shared._join(broad["p1"][1], "*n1cnc2c(=O)[nH]c(N)nc21"), False)
    assert not opposite._nucleosides(broad, concrete, parents)


def test_no_tautomer_collapse_or_stereo_loss():
    assert not opposite._compare(canonical("O=C1CCCCC1"), canonical("OC1=CCCCC1"))
    assert not opposite._compare(canonical("O=c1[nH]cccc1[C@@H](O)C"), canonical("Oc1ncccc1[C@H](O)C"))
    assert not opposite._compare(canonical("O=c1[nH]ccc(=O)[nH]1"), canonical("Oc1nccc(O)n1"))


def steroids():
    fixed = {"CHEBI:58349": (-1, "NADP", False), "CHEBI:57783": (1, "NADPH", False),
             "CHEBI:15378": (1, "[H+]", False)}
    core, = [g for g, label in opposite._STEROIDS.items() if label == "3beta"]
    broad = dict(fixed, p=(-1, core, True), q=(1, opposite._OXO, True))
    concrete = dict(fixed, x=(-1, "C[C@]12CC[C@H](O)C[C@@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)C(=O)CC[C@@H]12", False),
                    y=(1, "C[C@]12CCC(=O)C[C@@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)C(=O)CC[C@@H]12", False))
    return broad, concrete, {"x": {"p"}, "y": {"q"}}


def test_c3_exact_edit_preserves_remote_stereo_and_cofactors():
    broad, concrete, parents = steroids()
    proof = opposite._steroids(broad, concrete, parents)
    assert proof["stereo"] == "3beta" and not proof["literal_single_R"]
    assert not opposite._steroids(broad, concrete, {})
    assert opposite._steroids(broad, concrete, {"y": {"q"}})["missing_paths"] == ["x"]
    remote_epimer = concrete["y"][1].replace("C[C@@H]1", "C[C@H]1", 1)
    assert not opposite._steroids(broad, dict(concrete, y=(1, remote_epimer, False)), parents)
    c3_epimer = concrete["x"][1].replace("[C@H](O)", "[C@@H](O)")
    assert not opposite._steroids(broad, dict(concrete, x=(-1, c3_epimer, False)), parents)
    concrete["CHEBI:15378"] = (2, "[H+]", False)
    assert not opposite._steroids(broad, concrete, parents)


def test_rdf_aliases_untouched_no_direction_licensed(monkeypatch):
    broad, concrete, parents = steroids()
    a = dict(master_id="1", direction_aliases=list("1234"))
    b = dict(master_id="5", direction_aliases=list("5678"), complete_structure=True)
    monkeypatch.setattr(opposite.shared, "_column", lambda db, row, sign, generic: broad if generic else concrete)
    assert not opposite.check(None, a, b, 1, parents)
    assert not opposite.check(None, a, b, 0, parents)
    proof = opposite.check(None, a, b, -1, parents)
    assert proof["direction_links"] == [["5", "1"], ["6", "3"], ["7", "2"], ["8", "4"]]
    assert proof["direction_conflict"] and not proof["direction_authorized"]
    assert proof["comparison_sign"] == 1 and proof["sign"] == -1
    assert json.loads(json.dumps(proof)) == proof
    assert not opposite.check(None, a, dict(b, complete_structure=False), -1, parents)
    assert not opposite.check(None, a, dict(b, direction_aliases=list("5675")), -1, parents)
