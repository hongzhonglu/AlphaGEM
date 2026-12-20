"""Negative controls for false structure recovery and stereochemical leakage."""
from collections import defaultdict
import gzip

from src.agd_expand_witness import _chebi, _compatible, _select, _strict, stereo_conflict


def test_no_accession_no_assignment_and_no_formula_substitution():
    token = ("ModelSEED", "cpd00001")
    bank = defaultdict(list, {token: [(token, "O", "H2O", 0, "", "publisher", {})]})
    record = ("H2O", 0, "", "source", {token}, [])
    assert _select(record, bank, {})[0]["smiles"] == "O"
    assert not _select(("H2O", 0, "", "source", set(), []), bank, {})
    assert not _select(("H2O", 1, "", "source", {token}, []), bank, {})
    assert not _strict("CCO", "C2H4O", 0)
    assert not _strict("CCO", "C2H6O", 0, "unrelated")
    assert not _strict("CC(O)CC", "C4H10O", 0)
    assert not _strict("O.[Na+]", "H2ONa", 1)


def test_stereo_completion_requires_the_entire_original_graph():
    before = "C[C@H](O)CC(O)CC"
    child = "C[C@H](O)C[C@@H](O)CC"
    assert _compatible(before, child)
    assert not _compatible(before, child.replace("[C@H]", "[C@@H]"))
    assert not _compatible("C/C=C/C(O)CC", "C/C=C\\[C@@H](O)CC")
    assert not _compatible("*C(O)CC", "C[C@@H](O)CC")
    assert not _compatible("[13CH3]C(O)CC", "C[C@@H](O)CC")


def test_name_is_only_a_veto():
    assert not stereo_conflict("(R)-butan-2-ol", "C[C@@H](O)CC")
    assert stereo_conflict("(S)-butan-2-ol", "C[C@@H](O)CC")
    assert stereo_conflict("rac-butan-2-ol", "C[C@@H](O)CC")
    assert stereo_conflict("(+)-butan-2-ol", "C[C@@H](O)CC")
    assert not stereo_conflict("all-trans-hexadiene", "C/C=C/C=C/C")
    assert stereo_conflict("all-trans-hexadiene", "C/C=C/C=C\\C")
    assert stereo_conflict("(2E)-butene", "C/C=C\\C")
    assert not stereo_conflict("Lipid class", "C/C=C\\C")


def test_relative_name_on_an_existing_sugar_scaffold_only_allows_free_anomer():
    plain = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"
    for tag in ("[C@H]", "[C@@H]"):
        child = plain.replace("1OC(O)", "1O" + tag + "(O)")
        assert not stereo_conflict("D-glucose", child, original=plain)
        assert stereo_conflict("alpha-D-glucose", child, original=plain)
        assert stereo_conflict("β-glucose", child, original=plain)
        assert stereo_conflict("D-glucose", child.replace("OC[C@H]1", "OC[C@@H]1"), plain)
    unassigned = plain.replace("[C@H](O)", "C(O)")
    assert stereo_conflict("D-glucose", child, unassigned)
    off_site = child.replace("[C@@H]1O", "C1O")
    assert stereo_conflict("D-glucose", child, off_site)


def test_assigned_carbon_cannot_be_inverted_when_sulfur_is_refined():
    plain = "C[S+](CC[C@H]([NH3+])C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O"
    child = plain.replace("[S+]", "[S@@+]")
    assert not stereo_conflict("S-adenosyl-L-methionine", child, plain)
    assert stereo_conflict("S-adenosyl-L-methionine", child.replace("CC[C@H]", "CC[C@@H]"), plain)
    assert stereo_conflict("L-lactate", "C[C@@H](O)C(=O)[O-]", "CC(O)C(=O)[O-]")


def test_chebi_ignores_anonymous_restrictions_and_deprecated_records(tmp_path):
    path = tmp_path / "sample.gz"
    with gzip.open(path, "wt") as fh:
        for i in range(3):
            fh.write(f'<rdf:Description rdf:about="http://purl.obolibrary.org/obo/CHEBI_{i}">\n')
            if i == 1:
                fh.write('<rdfs:subClassOf rdf:nodeID="bn123"/>\n')
            else:
                fh.write('<rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/CHEBI_5"/>\n')
            if i == 2:
                fh.write("<owl:deprecated>true</owl:deprecated>\n")
            fh.write("</rdf:Description>\n")
    entries = list(_chebi(path, {"CHEBI:5"}))
    assert len(entries) == 1 and entries[0][0] == "CHEBI:0" and entries[0][-1] == {"CHEBI:5"}
