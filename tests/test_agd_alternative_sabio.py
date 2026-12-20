"""The printed source, concrete structures and EC clause are distinct checks."""
import pytest

from src.agd_alternative_sabio import _amine, _bridge, _column, _replace_azido, _reviewed, _terms


def test_printed_equation_must_match_signed_rows_with_protons():
    entries = {1: {"name": "B"}, 2: {"name": "H+"}, 3: {"name": "BH2"}}
    rows = [dict(compound_id=m, compound_name=entries[m]["name"], stoch_value=q, role=side)
            for m, q, side in [(1, "1", "Substrate"), (2, "2", "Substrate"), (3, "1", "Product")]]
    data = dict(compound_in_reaction=rows, reaction_equation="2 H+ + B = BH2")
    assert _terms(data, entries) == {1: -1, 2: -2, 3: 1}
    for wrong in ("BH2 = B + 2 H+", "H+ + B = BH2", "2 H+ + B + X = BH2"):
        with pytest.raises(ValueError):
            _terms(dict(data, reaction_equation=wrong), entries)


def test_only_actual_amine_proton_can_fill_rh_and_product_must_match_stereo():
    generic = "[C@@H]1(*)O[C@H](C([O-])=O)[C@H]([C@@H]([C@H]1O)O)O"
    product = "C[N+](C)(C)[C@@H]1O[C@H](C(=O)O)[C@@H](O)[C@H](O)[C@H]1O"
    assert _amine("C[NH+](C)C", product, generic)
    assert not _amine("CN(C)C", product, generic)
    assert not _amine("C[NH+](C)C", product.replace("@@", "@", 1), generic)
    assert not _bridge("C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)[O-]")


def test_no_compensating_proton_for_unbalanced_source():
    terms = {1: -1, 2: 1}
    acid = dict(cid="acid", graph="CC(=O)O", formula="C2H4O2", charge=0)
    base = dict(cid="base", graph="CC(=O)[O-]", formula="C2H3O2", charge=-1)
    target = [dict(mid="a", graph=acid["graph"], q="-1", classification="no_exception"),
              dict(mid="b", graph=base["graph"], q="1", classification="no_exception"),
              dict(mid="h", graph="[H+]", q="1", classification="no_exception")]
    assert _column(terms, {1: ([acid], ""), 2: ([base], "")}, target)[0] != "verified_column"
    assert _column(terms, {1: ([acid], ""), 2: ([], "missing")}, target)[0] == "source_graph_incomplete"


def test_analog_substitution_and_reviewed_evidence_are_both_required():
    assert _replace_azido("C[C@H](F)N=[N+]=[N-]")["restored"] != _replace_azido(
        "C[C@@H](F)N=[N+]=[N-]")["restored"]
    assert not _replace_azido("CC(F)N")
    # Even a reviewed alias by itself is insufficient without shared experimental evidence.
    raw = ("Entry\tEC number\tCatalytic activity\tFunction [CC]\n"
           "P\t1.2.3.4\tCATALYTIC ACTIVITY: Reaction=A + B = C; Xref=Rhea:RHEA:1, "
           "ChEBI:CHEBI:2; EC=1.2.3.4; Evidence={ECO:0000269|PubMed:5};\tAZT (PubMed:6)\n")
    entry = dict(name="Zidovudine", synonyms=["AZT"])
    ref = dict(code="1", equation="A + B = C")
    assert not _reviewed({"uniprot-X.tsv": raw.encode()}, "1.2.3.4", ref, entry)
    for claim in ("Does not phosphorylate AZT", "Inhibited by AZT", "No activation of drugs such as AZT"):
        negative = raw.replace("AZT (PubMed:6)", claim + " (PubMed:5)")
        assert not _reviewed({"uniprot-X.tsv": negative.encode()}, "1.2.3.4", ref, entry)
