"""Negative controls for strict equation-to-class evidence, independent of any AGD ID."""
import json
import sqlite3
from fractions import Fraction

from rdkit import Chem

from src.agd_formula_join import signature
from src.agd_witness_matches import _kegg_column, _mnx_proofs, _relative, _rename


def _mnx(name, smiles, formula, charge):
    mol = Chem.MolFromSmiles(smiles)
    return [name, "chebi:1", formula, str(charge), "", Chem.MolToInchi(mol),
            Chem.MolToInchiKey(mol), smiles]


def test_only_a_checked_matching_absolute_label_can_replace_a_single_centre_name():
    graph = "C[C@@H](O)C(=O)[O-]"
    tag = Chem.FindMolChiralCenters(Chem.MolFromSmiles(graph))[0][1]
    other = "S" if tag == "R" else "R"
    name = f"({tag})-lactate"
    spec = (f"({other})-lactate", "C3H5O3", -1, graph)
    refs = {"metanetx.chemical": ["m"], "chebi": ["CHEBI:1"]}
    row = _mnx(name, graph, "C3H5O3", -1)
    owl = dict(graph=graph, names=[name], key=row[6], inchi=row[5], registry={"status": "CHECKED"})

    def run(molecule, entry):
        return _rename(spec, refs, {"m": molecule}, {"CHEBI:1": entry})

    assert run(row, owl)["name"] == name
    assert not run(row, dict(owl, key=row[6][:-1] + "X"))
    assert not run(row, dict(owl, names=[]))
    assert not run([spec[0], *row[1:]], dict(owl, names=[spec[0]]))
    assert not run(_mnx(name, graph.replace("@@", "@"), "C3H5O3", -1), owl)


def test_d_or_l_needs_a_documented_conjugate_and_an_explicit_subclass_edge():
    base = "CC(O)C(=O)[O-]"
    target = "C[C@@H](O)C(=O)[O-]"
    acid = "C[C@@H](O)C(=O)O"
    entries = {
        "root": dict(graph=base), "acid": dict(graph="CC(O)C(=O)O"),
        "leaf": dict(graph=target, formula="C3H5O3", charge=-1, names=["lactate"]),
        "named": dict(graph=acid, formula="C3H6O3", charge=0, names=["D-lactic acid"], key="acid-key"),
    }
    links = {"root": {"leaf"}, "acid": {"named"}}

    def run():
        return _relative("lactic acid, (D)-isomer", base, target, {"chebi": ["root", "acid"]},
                         {"chebi": "leaf"}, entries, links)

    assert run()["conjugate"]["delta"] == -1
    entries["named"]["graph"] = acid.replace("@@", "@")
    assert not run()
    entries["named"]["graph"] = acid
    entries["named"]["names"] = ["L-lactic acid"]
    assert not run()
    entries["named"]["names"] = ["D-lactic acid"]
    links["root"].clear()
    assert not run()


def test_archive_requires_matching_signed_stoichiometry_and_the_same_optical_label():
    product = "CC[C@H](C)O"
    materials = {"a": ["O", "H2O", "0"], "b": ["C=CCC", "C4H8", "0"], "c": [product, "C4H10O", "0"]}
    molecules = {m: dict(smiles=g, formula=f, names="(+)-example",
                         inchikey=Chem.MolToInchiKey(Chem.MolFromSmiles(g)))
                 for m, (g, f, _) in materials.items()}
    archive = ({"equation": {"equation": "a[0] + b[0] <=> c[0]"}}, molecules, materials,
               {"keggR:equation": ["parent", "1 keggC:a@IN + 1 keggC:b@IN <=> 1 keggC:c@IN"]})
    key = signature([(s, 0, Fraction(q)) for s, q in (("O", -1), ("C=CCC", -1), (product, 1))])

    def run(sign):
        return _kegg_column("equation", {"owner": "keggR:equation", "id": "parent"}, "c",
                            (sign, "", "example"), product, key, archive)

    assert run("+")
    assert not run("-")
    archive[3]["keggR:equation"][1] = "1 keggC:a@IN + 2 keggC:b@IN <=> 1 keggC:c@IN"
    assert not run("+")


def test_matching_column_does_not_override_boundary_only_origin():
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_source(source,accession,packet)")
    text = "1 a@site + 1 b@site = 1 c@site"
    packet = dict(id="source", source="MNX", issue="", refs={"BiGG": ["example"]},
                  terms=[["a", "site", "-1"], ["b", "site", "-1"], ["c", "site", "1"]],
                  preferred="biggR:example", equation=text)
    db.execute("INSERT INTO annotation_source VALUES('MNX','source',?)", (json.dumps(packet),))
    molecules = {"a": _mnx("water", "O", "H2O", 0), "b": _mnx("ethene", "C=C", "C2H4", 0),
                 "c": _mnx("ethanol", "CCO", "C2H6O", 0)}
    reactions = {"source": (text, packet["preferred"], "", "B", "")}
    key = signature([(s, 0, Fraction(q)) for s, q in (("O", -1), ("C=C", -1), ("CCO", 1))])
    assert _mnx_proofs(db, ["source"], key, reactions, molecules)
    packet["refs"] = {"BiGG": ["EX_example"]}
    db.execute("UPDATE annotation_source SET packet=?", (json.dumps(packet),))
    assert not _mnx_proofs(db, ["source"], key, reactions, molecules)
    db.close()
