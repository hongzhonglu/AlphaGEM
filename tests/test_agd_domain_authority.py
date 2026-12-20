"""Check source synchronization independently of the production EC and molecule IDs."""
from fractions import Fraction
from hashlib import sha256
import json
import sqlite3

import pytest
from rdkit import Chem

from src import agd_domain_authority as authority


def _records():
    page = ("EC 5.1.2.3 Accepted name: rearrangement Reaction: a compound = an isomer "
            "Comments: Test. Links to other databases: [EC 5.1.2.3 created 2026]")
    text = dict(
        iubmb=page, explorenz=page,
        keggec_full=("ENTRY       EC 5.1.2.3 Enzyme\nNAME        rearrangement\n"
                     "REACTION    a compound = an isomer [RN:R11111]\n"
                     "ALL_REAC    R11111\nSUBSTRATE   A [CPD:C11111]\n"
                     "PRODUCT     B [CPD:C22222]\n///"),
        keggr=("ENTRY       R11111 Reaction\nDEFINITION  A <=> B\n"
               "EQUATION    C11111 <=> C22222\nENZYME      5.1.2.3\n///"),
        keggc="".join(f"ENTRY       {cid} Compound\nNAME        {name}\n"
                      "FORMULA     C2H6O\nREACTION    R11111\n///\n"
                      for cid, name in [("C11111", "A"), ("C22222", "B")]))
    urls = dict(iubmb="https://iubmb.qmul.ac.uk/enzyme/EC5/1/2/3.html",
                explorenz="https://www.enzyme-database.org/query.php?ec=5.1.2.3",
                keggr=authority._KEGG + "rn:R11111", keggec_full=authority._KEGG + "ec:5.1.2.3",
                keggc=authority._KEGG + "cpd:C11111+cpd:C22222")
    for cid, graph in [("C11111", "CCO"), ("C22222", "COC")]:
        text[cid] = Chem.MolToMolBlock(Chem.MolFromSmiles(graph))
        urls[cid] = authority._KEGG + "cpd:" + cid + "/mol"
    return text, {k: dict(url=v) for k, v in urls.items()}


def test_both_links_must_agree_and_role_swaps_fail():
    for key, old, new in [("keggr", "5.1.2.3", "5.1.2.4"),
                          ("keggec_full", "R11111", "R22222"),
                          ("keggec_full", "C11111", "C22222"),
                          ("keggc", "R11111", "R22222"),
                          ("explorenz", "Test.", "Inactive.")]:
        text, links = _records()
        text[key] = text[key].replace(old, new)
        with pytest.raises(ValueError):
            authority._references(text, links)


def test_partial_snapshot_fails_even_with_matching_hashes(tmp_path, monkeypatch):
    folder = tmp_path / authority._FOLDER
    folder.mkdir(parents=True)
    data = b"prefix"
    header = json.dumps(dict(url="a", final="a", date="b", sha256=sha256(data).hexdigest(),
                             kept_prefix_before_genes=True)).encode()
    manifest = json.dumps([{"a": sha256(header).hexdigest()}]).encode()
    (folder / "a.txt").write_bytes(data)
    (folder / "a.json").write_bytes(header)
    (folder / "authority_manifest.json").write_bytes(manifest)
    monkeypatch.setattr(authority, "_PIN", sha256(manifest).hexdigest())
    with pytest.raises(ValueError, match="Incomplete"):
        list(authority._snapshots(tmp_path))


def _database():
    db = sqlite3.connect(":memory:")
    db.executescript("""
        CREATE TABLE witness_compound(id,smiles,formula,charge);
        CREATE TABLE replay_equation(id,partition,strict_structure,terms,chemical_key);
        CREATE TABLE annotation_molecule(source,accession,packet,graph,issue);
        CREATE TABLE boundary_active_side(equation_id,side,status);
        CREATE TABLE r7_ec_exception(equation_id,ec,reason);
        CREATE TABLE reconcile_ec(equation_id,ec,decision);
        CREATE TABLE annotation_source(equation_id,source,accession,decision,packet);
        CREATE TABLE witness_outcome(id,ec,ec_decision);
        INSERT INTO witness_outcome VALUES('target','','no_matching_primary_column');
        INSERT INTO boundary_active_side VALUES('target','positive','materials_ready'),
                                               ('target','negative','materials_ready');
    """)
    for cid, g in [("C11111", "CCO"), ("C22222", "COC")]:
        row = dict(id=cid, source="KEGG", smiles=g, formula="C2H6O", charge=0)
        db.execute("INSERT INTO annotation_molecule VALUES('KEGG',?,?,?,'')",
                   (cid, json.dumps(row), g))
        db.execute("INSERT INTO witness_compound VALUES(?,?,?,0)", (g, g, "C2H6O"))
    terms = [["CCO", 0, "-1"], ["COC", 0, "1"]]
    key = authority._encode_key(authority.signature([(g, k, Fraction(q)) for g, k, q in terms]))
    db.execute("INSERT INTO replay_equation VALUES('target','metabolic',1,?,?)", (json.dumps(terms), key))
    labels = ["5.1.2.3"]
    eq = "C11111 <=> C22222"
    packet = dict(id="R11111", source="KEGG", selected="rest", receipt="snapshot",
                  source_equations=dict(rest=eq), terms=[["C11111", "0", "-1"], ["C22222", "0", "1"]],
                  equation=eq, ec=labels + ["5.1.2.-", "5.1.2.4"], ec_evidence=dict(rest=labels, kegg_link=labels))
    db.execute("INSERT INTO annotation_source VALUES('target','KEGG','R11111','exact',?)",
               (json.dumps(packet),))
    return db


def test_only_new_complete_originals_get_member_status(monkeypatch, tmp_path):
    db = _database()
    monkeypatch.setattr(authority, "_snapshots", lambda root: [_records()])
    monkeypatch.setattr(authority, "_read", lambda *args: b"ID   5.1.2.4\nDE   Deleted entry.\n//\n")
    result = authority.audit(tmp_path, db)
    assert result["decisions"] == {"current_class_member": 1, "partial_or_invalid": 1, "deleted": 1}
    ec, raw = db.execute("SELECT ec,detail FROM domain_supplement").fetchone()
    proof = json.loads(raw)
    assert ec == "5.1.2.3" and not proof["assay_evidence"] and not proof["flux_transfer"]
    assert db.execute("SELECT ec FROM witness_outcome").fetchone() == ("",)


@pytest.mark.parametrize("mutation,reason", [
    ("UPDATE replay_equation SET strict_structure=0", "not_strict_metabolic"),
    ("UPDATE annotation_molecule SET graph='COC'", "changed_molecule"),
    ("UPDATE witness_compound SET smiles='COC'", "different_column"),
    ("INSERT INTO r7_ec_exception VALUES('target','5.1.2.3','conflict')", "prior_counterevidence"),
    ("DELETE FROM annotation_molecule", "unverified_molecule"),
])
def test_class_is_not_evidence_of_a_different_equation(mutation, reason):
    db = _database()
    db.execute(mutation)
    packet = json.loads(db.execute("SELECT packet FROM annotation_source").fetchone()[0])
    ref = authority._references(*_records())
    assert authority._verify(db, "target", "5.1.2.3", packet, ref)[0] == reason
