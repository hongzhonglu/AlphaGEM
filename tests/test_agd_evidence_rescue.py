"""Negative controls for independent chemical alternatives and their publication."""
from fractions import Fraction
import sqlite3

import pytest

from src.agd_evidence_rescue import _read
from src.agd_reaction_database import AGDReactionDatabase
from src.agd_rescue_acyl import _cut, _source_cargo
from src.agd_rescue_carriers import _fixed, _electrons


def test_redox_core_keeps_water_and_does_not_treat_metal_symbols_as_carbon():
    graphs = dict(a="CCO", b="CC=O", c="O", d="[H+]", x="[Ca+2]")
    first = _fixed(dict(a=-1, b=1, d=2), graphs, set())
    assert first and first == _fixed(dict(a=2, b=-2), graphs, set())
    assert first != _fixed(dict(a=-1, b=1, c=-1), graphs, set())
    assert not _fixed(dict(a=-1, x=1), graphs, set())
    assert _electrons([("H", 1, 2), ("H2", 0, -1)]) == -2
    assert _electrons([("H2O", 0, -1), ("H2", 0, 1)]) is None
    assert _electrons([("O2", 0, Fraction(-1, 2)), ("H2O", 0, 1)]) == 2


def test_acyl_fragment_preserves_stereo_and_exact_scaffold():
    a = _cut("CCSC(=O)/C=C/C", "CCS")
    assert a and a != _cut("CCSC(=O)/C=C\\C", "CCS")
    assert not _cut("CCSC(=O)/C=C/C", "CCCS")
    assert not _cut("CCSC(=O)CCSC(=O)C", "CCS")
    assert _source_cargo("*SC(=O)C", "C2H3OSR", "*CCS")
    assert not _source_cargo("*SC(=O)C", "C3H5OSR", "*CCS")
    assert not _source_cargo("*SC(=O)*", "COSR2", "*CCS")


@pytest.mark.parametrize("reason,basis", [
    ("independent_equation", "rhea_subclass_chebi"),
    ("no_match", "independent_redox_alternative"),
])
def test_rejected_or_mislabeled_link_aborts_publication(tmp_path, reason, basis):
    module = tmp_path / "carriers"
    module.mkdir()
    (module / "decisions.tsv").write_text("parent_id\treason\tdetail\np\t" + reason + "\t{}\n")
    (module / "links.tsv").write_text("parent_id\tchild_id\tbasis\tproof\np\tc\t" + basis +
                                        '\t{"proof":1}\n')
    with pytest.raises(ValueError, match="Invalid link"):
        _read(tmp_path, {"p": None}, ["carriers"])


def test_lookup_opt_in_returns_only_open_targets_and_no_parent_ec(tmp_path):
    path = tmp_path / "rescue.sqlite"
    db = sqlite3.connect(path)
    db.executescript("""
        PRAGMA user_version=2;
        CREATE TABLE reaction(id,partition,name,lower_bound,upper_bound,annotations);
        CREATE TABLE reaction_accession(reaction_id,namespace,accession);
        CREATE TABLE rescue_decision(parent_id);
        CREATE TABLE rescue_link(parent_id,child_id,relation,methods);
        INSERT INTO rescue_decision VALUES ('p'),('unresolved');
        INSERT INTO reaction VALUES ('a','metabolic','A',0,10,'{}'),
             ('b','metabolic','B',-1,0,'{}'),('c','metabolic','C',0,0,'{}'),
             ('d','metabolic','D',0,1,'{"annotation_only":true}');
        INSERT INTO reaction_accession VALUES ('p','ec','1.2.3.4'), ('b','ec','1.2.3.5');
        INSERT INTO rescue_link VALUES ('p','a','authority_instance','["rhea_subclass_chebi"]'),
             ('p','b','carrier_alternative','["independent_redox_alternative"]'),
             ('p','c','authority_instance','[]'),('p','d','authority_instance','[]');
    """)
    db.close()
    with AGDReactionDatabase(path) as reader:
        assert reader.find_rescues("unresolved") == []
        with pytest.raises(KeyError):
            reader.find_rescues("absent")
        assert [r["reaction_id"] for r in reader.find_rescues("p")] == ["a"]
        a, b = reader.find_rescues("p", include_alternatives=True)
        assert a["ec"] == [] and b["ec"] == ["1.2.3.5"] and b["lower_bound"] == -1
