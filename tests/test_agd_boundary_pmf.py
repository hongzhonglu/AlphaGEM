"""An explicit independent transfer is evidence only for its complete equation."""
import json
import sqlite3
from fractions import Fraction

import pytest
from rdkit import Chem

from src.agd_boundary_pmf import _cargo_form, _pair, _parent, _review
from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key


def _terms(cargo, carrier):
    return [[cargo, 0, "-1"], [carrier, 0, "-2"], [cargo, 1, "1"], [carrier, 1, "2"]]


def test_signed_coupling_is_independent_of_global_scale_and_orientation():
    terms = _terms("solute", "MNXM01")
    assert _pair(terms, "MNXM01") == ("solute", Fraction(1, 2))
    assert _pair([(m, k, -3 * int(q)) for m, k, q in terms], "MNXM01") == ("solute", Fraction(1, 2))
    terms[0][2], terms[2][2] = "1", "-1"
    assert _pair(terms, "MNXM01") == ("solute", Fraction(-1, 2))
    assert not _pair(terms[1::2], "MNXM01")
    assert not _pair(terms + [["water", 0, "1"]], "MNXM01")
    assert not _pair(_terms("MNXM1", "MNXM01"), "MNXM01")


@pytest.mark.parametrize("field,value", [(0, "another"), (1, "?"), (1, 0), (2, "0"), (2, "n"), (2, "3")])
def test_partial_or_changed_slots_never_disappear(field, value):
    terms = _terms("solute", "MNXM01")
    terms[-1][field] = value
    assert not _pair(terms, "MNXM01")


def test_mnx_pmf_needs_the_original_signed_scheme_and_two_marked_sides():
    rec = dict(source="MNX", transport=True, balance_flag="B", issue="proton_motive_force",
               terms=[[m, str(k), q] for m, k, q in _terms("MNXM17", "MNXM01")],
               equation="1 MNXM17@0 + 2 MNXM01@0 = 1 MNXM17@1 + 2 MNXM01@1")
    terms = _terms("a", "abstract")
    assert _parent(terms, {"abstract"}, rec) == ("a", "MNXM17", Fraction(1, 2))
    assert not _parent(terms, set(), rec)
    assert not _parent(terms, {"abstract"}, dict(rec, equation=rec["equation"].replace("MNXM01", "MNXM1")))
    terms[-1][2], terms[1][2] = "1", "-1"
    assert not _parent(terms, {"abstract"}, rec)


def test_same_inchikey_does_not_justify_unsupported_or_charged_drawing():
    left = ("biuret", "C2H5N3O2", 0, "NC(=O)NC(N)=O")
    right = ("biuret", "C2H5N3O2", 0, "[NH2+]=C([O-])NC(=[NH2+])[O-]")
    assert _cargo_form(left, right)[0] == "no_reversible_edit"
    alanine = ("alanine", "C3H7NO2", 0, "C[C@H](N)C(=O)O")
    assert _cargo_form(alanine, (*alanine[:3], "C[C@@H](N)C(=O)O"))[0] == "different_cargo_key"
    assert _cargo_form(alanine, ("alanine", "C3H6NO2", -1, "C[C@H](N)C(=O)[O-]"))[0] == "cargo_composition_change"


def test_publisher_must_name_a_proton_separately_and_support_the_entire_child():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_equation(id,partition,strict_structure,terms,chemical_key)")
    db.execute("CREATE TABLE annotation_molecule(source,accession,packet,graph,issue)")
    db.execute("CREATE TABLE metabolite(id,annotations)")
    refs = {"metanetx.chemical": ["MNXM17"], "seed.compound": ["cpd12345"]}
    db.execute("INSERT INTO metabolite VALUES('parent',?)", (json.dumps(dict(cross_references=refs)),))
    specs = {"parent": ("glycine", "C2H5NO2", 0, "NCC(=O)O"),
             "cargo": ("glycine", "C2H5NO2", 0, "[NH3+]CC(=O)[O-]"),
             "ion": ("proton", "H", 1, "[H+]")}
    for source, code, mid in (("MNX", "MNXM17", "parent"), ("ModelSEED", "cpd12345", "cargo"),
                              ("ModelSEED", "cpd00067", "ion")):
        name, formula, z, graph = specs[mid]
        packet = dict(source=source, id=code, name=name, formula=formula, charge=z,
                      smiles=graph, inchikey=Chem.MolToInchiKey(Chem.MolFromSmiles(graph)))
        db.execute("INSERT INTO annotation_molecule VALUES(?,?,?,?,'')", (source, code, json.dumps(packet), graph))
    terms = _terms("cargo", "ion")
    key = _encode_key(signature([(specs[m][3], k, Fraction(q)) for m, k, q in terms]))
    db.execute("INSERT INTO annotation_equation VALUES('child','transport',1,?,?)", (json.dumps(terms), key))
    rec = dict(source="ModelSEED", id="rxn1", status="OK", refs={"MNX": ["MNXR1"]},
               terms=[[m, str(k), q] for m, k, q in _terms("cpd12345", "cpd00067")],
               equation="(1) cpd12345[0] + (2) cpd00067[0] <=> (1) cpd12345[1] + (2) cpd00067[1]")
    mnx = dict(id="MNXR1", refs={"ModelSEED": ["rxn1"]}, preferred="")

    def review(markers=(), ratio=Fraction(1, 2), **changes):
        return _review(db, ("parent", "MNXM17", ratio), mnx, "ModelSEED", dict(rec, **changes),
                       "child", markers, specs)

    result, substitutions, proof = review()
    assert result == "verified" and proof["form"] == "reversible_form"
    assert substitutions == {"parent": specs["cargo"][3]}
    assert review(markers={"ion"})[0] == "missing_unique_free_proton"
    assert review(ratio=Fraction(-1, 2))[0] == "different_coupling"
    assert review(equation=rec["equation"].replace("cpd00067", "PMF"))[0] == "publisher_text_disagrees"
    assert review(refs={})[0] == "missing_reaction_link"
    assert review(projection=True)[0] == "no_independent_record"
    db.execute("UPDATE metabolite SET annotations='{}'")
    assert review()[0] == "missing_cargo_link"
    db.close()
