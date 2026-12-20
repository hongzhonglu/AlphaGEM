"""Ensure historical ionic registration cannot rescue an altered reaction."""
from copy import deepcopy
from fractions import Fraction
import sqlite3

from rdkit import Chem

from src.agd_finite_withdrawn import _label, _replay, _where
from src.agd_ionic_columns import match
from src.agd_ionic_sites import prove
from src.agd_union_prepare import dump


def test_only_the_same_fixed_drawing_on_both_sides_is_eligible():
    flags = [dict(scope=s, mid="x", graph="C", original="C", reason="absolute_descriptor_conflict")
             for s in ("parent_projection", "child")]
    assert _where(flags, {}) == {"x"}
    assert not _where(flags, {"x": "stereo"})
    assert not _where(flags[:1], {})
    for other in [dict(original="CC"), dict(reason="acid_locant_conflict"), dict(mid="y")]:
        assert not _where([flags[0], dict(flags[1], **other)], {})


def test_same_formula_or_shared_alias_cannot_legitimize_a_different_graph():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE metabolite(id,annotations)")
    graph = "CC[C@H](C)O"
    mol = Chem.MolFromSmiles(graph)
    key, name, f = Chem.MolToInchiKey(mol), "butan-2-ol", "C4H10O"
    source = dict(original_name="old", cross_references={
        "smiles": [graph], "metanetx.chemical": ["m"], "chebi": ["A", "B"]})
    db.execute("INSERT INTO metabolite VALUES('x',?)",
               (dump(dict(representative_legacy_id="rep", source_members=dict(rep=source))),))
    mnx = dict(m=dict(preferred="b", inchikey=key, smiles=graph, name=name, formula=f, charge=0))
    entity = dict(names={name}, smiles_string=graph, inchi_string=Chem.MolToInchi(mol),
                  inchi_key_string=key, generalized_empirical_formula=f, charge="0")
    primary = dict(participants=[dict(accession="B", name=name, inchikey=key)])
    args = (db, "x", ("old", f, 0, graph), mnx)
    assert _label(*args, {"B": entity}, primary, {"m"})["chebi"] == "B"
    assert not _label(*args, {"A": entity}, primary, {"m"})
    assert not _label(*args, {"B": entity}, primary, set())
    assert not _label(*args, {"B": entity}, dict(participants=[]), {"m"})
    for changed in [dict(names={"other"}), dict(smiles_string="CC[C@@H](C)O"), dict(charge=1)]:
        assert not _label(*args, {"B": dict(entity, **changed)}, primary, {"m"})


def _ionic_case():
    # A stereospecific phosphate salt and the corresponding acid; the neutral
    # phosphorus is a temporary projection, not a newly resolved stereocentre.
    specs = {"a": ("ester", "C4H11O4P", 0, "CC(C)OP(=O)(O)OC"),
             "b": ("ester", "C4H10O4P", -1, "CC(C)OP(=O)([O-])OC"),
             "h": ("proton", "H", 1, "[H+]")}
    specs = {m: (n, f, z, Chem.MolToSmiles(Chem.MolFromSmiles(g)))
             for m, (n, f, z, g) in specs.items()}
    compounds = {m: (g, f, z) for m, (n, f, z, g) in specs.items()}
    left = [("a", 0, Fraction(1)), ("h", 0, Fraction(-1))]
    right = [("b", 0, Fraction(1))]
    decision, proof = match(left, right, compounds,
                            lambda m, t: prove(specs[m][0], compounds[m], compounds[t]))
    assert decision == "verified_column" and proof["slots"][0]["evidence"]["ionic"]
    return left, right, specs, {"a": "unsupported_centres"}, {}, proof, {"a": "b"}


def test_phosphate_projection_rechecks_protons_sites_and_stored_proof():
    args = _ionic_case()
    detail = {}
    assert _replay(*args, detail) == "registered"
    assert detail["ionic_screen"]["a"]["before"][1]["reverse"]
    left, right, *rest = args
    assert _replay(left[:1], right, *rest, {}) == "proton_mismatch"
    assert _replay([left[0], ("h", 1, Fraction(-1))], right, *rest, {}) == "slot_count"
    stale = deepcopy(args)
    stale[-2]["protons"][0] = "0"
    assert _replay(*stale, {}) == "different_proof"
    assert _replay(*args[:-1], {"a": "c"}, {}) == "different_proof"
