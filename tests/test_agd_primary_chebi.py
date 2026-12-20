"""ChEBI source evidence must be an exact graph, never a key-only rescue."""
import re

import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from src.agd_primary_chebi import _certificate, _compare, _owl_hydrogens


def _entry(graph, archived=None):
    mol = Chem.MolFromSmiles(graph)
    f = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    z = str(Chem.GetFormalCharge(mol))
    entry = dict(smiles_string=archived or graph, names={"test compound"}, charge=z,
                 inchi_string=Chem.MolToInchi(mol), inchi_key_string=Chem.MolToInchiKey(mol),
                 generalized_empirical_formula=f)
    return entry, [(graph, f, z, "42", "CHECKED")]


def test_only_the_published_nh_positions_can_be_recovered():
    source = "C[C@H](O)c1cc[nH]c1"
    damaged = source.replace("[nH]", "n")
    status, proof = _certificate("CHEBI:42", *_entry(source, damaged))
    assert status == "verified" and len(proof["aromatic_nh_positions"]) == 1
    assert proof["graph"] == Chem.MolToSmiles(Chem.MolFromSmiles(source))
    assert proof["archived_smiles"] == damaged
    for conflict in (damaged.replace("@", "@@"), damaged.replace("O", "N"), "not-a-molecule",
                     source.replace("@", "@@"), source.replace("[nH]", "[n-]")):
        assert _owl_hydrogens(conflict, Chem.MolFromSmiles(source)) is None


def test_two_valid_tautomers_with_the_same_full_inchi_still_conflict():
    enol, keto = "Oc1ccccn1", "O=c1cccc[nH]1"
    assert Chem.MolToInchi(Chem.MolFromSmiles(enol)) == Chem.MolToInchi(Chem.MolFromSmiles(keto))
    status, proof = _certificate("CHEBI:42", *_entry(enol, keto))
    assert status == "conflicting_owl_drawing" and not proof


@pytest.mark.parametrize("field,bad", [
    ("charge", "1"), ("generalized_empirical_formula", "(C4H5N)n"),
    ("inchi_string", "InChI=1S/H2O/h1H2"), ("inchi_key_string", "XLYOFNOQVPJJNP-UHFFFAOYSA-N"),
])
def test_source_chemical_identity_is_not_inferred_from_a_drawing(field, bad):
    entry, registry = _entry("c1cc[nH]c1")
    assert not _certificate("CHEBI:42", dict(entry, **{field: bad}), registry)[1]
    assert not _certificate("CHEBI:42", entry, registry * 2)[1]


def _phosphate():
    certificates = {"CHEBI:42": _certificate("CHEBI:42", *_entry("CCOP(=O)(O)OC")),
                    "CHEBI:43": _certificate("CHEBI:43", *_entry("CCOP(=O)([O-])OC"))}
    slot = dict(certificates["CHEBI:42"][1], source_id="M", preferred="chebi:43")
    refs = {"metanetx.chemical": ["M"], "chebi": list(certificates)}
    return slot, certificates["CHEBI:43"][1], refs, certificates


def test_conjugate_stays_an_acid_receipt_and_needs_a_curated_edge():
    slot, ion, refs, certificates = _phosphate()
    other = _certificate("CHEBI:43", *_entry("CCCOP(=O)([O-])O"))[1]
    edges = {"CHEBI:43": {"CHEBI:42"}}
    verified, records = _compare(slot, other, refs, {}, certificates, edges)
    assert verified == "verified" and [row["form"] for row in records] == ["acid"]
    assert records[0]["bridge"]["reverse"] and not records[0]["shared_mnx_origin"]
    assert not _compare(slot, other, refs, {}, certificates, {})[1]
    assert _compare(slot, ion, refs, {}, certificates, {})[1][0]["form"] == "ion"
    # Same elemental composition and charge of the cited ion, wrong connectivity.
    certificates["CHEBI:43"] = "verified", other
    assert not _compare(slot, ion, refs, {}, certificates, edges)[1]


def test_manual_xref_must_be_explicit_unambiguous_and_representative():
    slot, ion, refs, certificates = _phosphate()
    slot["preferred"] = "keggC:C00001"
    refs = {"metanetx.chemical": ["M"], "kegg.compound": ["C00001"]}
    token = "KEGG COMPOUND", "C00001"
    links = {token: [("CHEBI:42", "row-1")]}
    verified, records = _compare(slot, ion, refs, links, certificates, {})
    assert verified == "verified" and records[0]["manual_id"] == "row-1"
    for bad in (dict(refs, chebi=["CHEBI:43"]), {"metanetx.chemical": ["M"]}, {}):
        assert not _compare(slot, ion, bad, links, certificates, {})[1]
    links[token].append(("CHEBI:43", "row-2"))
    assert _compare(slot, ion, refs, links, certificates, {}) == ("ambiguous_manual_link", [])
