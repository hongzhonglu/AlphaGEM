"""R20 source lookups distinguish originals, registered forms and projected links."""
import json
import sqlite3

import pytest

from src.agd_ionic_assignments import _signature
from src.agd_reaction_database import AGDReactionDatabase


@pytest.fixture
def sample(tmp_path):
    path = tmp_path / "sources.sqlite"
    db = sqlite3.connect(path)
    db.executescript("""
        PRAGMA user_version=2;
        CREATE TABLE expansion_instance(parent,child,relation,substitutions,proof);
        CREATE TABLE annotation_source(source,accession,equation_id,decision);
        INSERT INTO annotation_source VALUES
            ('BiGG','XML',NULL,'unresolved_compound'),('BiGG','lipid',NULL,'unresolved_compound'),
            ('BiGG','HMR',NULL,'unresolved_compound'),('VMH','HMR',NULL,'unresolved_compound');
        CREATE TABLE annotation_alias(old_id,equation_id);
        CREATE TABLE annotation_equation(id,name,partition,kind,strict_structure,ez_ready,flux_id,chemical_key);
        CREATE VIEW replay_equation AS SELECT * FROM annotation_equation;
        CREATE TABLE annotation_lookup(ec,equation_id,evidence,inherited_only,unverified_only,scope_conflict,
                                       partition,kind,strict_structure,ez_ready);
        CREATE TABLE annotation_compound(id,name,formula,charge,smiles);
        CREATE TABLE annotation_term(equation_id,slot,mid,role,q);
        CREATE TABLE cross_bigg_source(accession,child,detail);
        CREATE VIEW cross_source AS SELECT * FROM cross_bigg_source;
        CREATE TABLE direct_xml(accession,child,detail);
        CREATE VIEW direct_source AS SELECT * FROM cross_source
            UNION ALL SELECT * FROM direct_xml WHERE child IS NOT NULL;
        CREATE TABLE direct_parent_source(accession,decision,detail);
        CREATE TABLE direct_parent(parent,ordinal,source,accession,chemical_key,child,decision,detail);
        CREATE TABLE direct_original AS SELECT * FROM direct_parent;
        CREATE TABLE direct_receipt(parent,ordinal,chemical_key,detail);
        CREATE TABLE direct_added(parent,child,relation,proof);
    """)
    yield path, db
    db.close()


def _register(db, terms, source, accession, replay=None):
    key = _signature(terms)[1]
    replay = replay or terms
    table = "direct_parent" if source == "BiGG" else "direct_original"
    receipt = dict(terms=terms, replay_terms=replay, replay_key=_signature(replay)[1], changes={},
                   originals=[dict(table=table, source=source, accession=accession, ordinal=3)])
    db.execute("INSERT INTO direct_receipt VALUES('r',3,?,?)", (key, json.dumps(receipt)))
    db.execute("INSERT INTO annotation_equation VALUES('r','example','metabolic','open',1,0,NULL,?)", (key,))
    for i, (m, k, q, g) in enumerate(terms):
        db.execute("INSERT INTO annotation_term VALUES('r',?,?,?,?)", (i, m, k, q))
        db.execute("INSERT INTO annotation_compound VALUES(?,?,NULL,0,?)", (m, m, g))
    return key


def _xml(db, name, terms):
    key = _signature(terms)[1]
    data = dict(source="BiGG", accession=name, annotation_transfer=False, chemical_key=key,
                terms=[r[:3] for r in terms], molecules={r[0]: dict(graph=r[3]) for r in terms},
                previous_missing=["a_c"], crossed=["a_c"], packet=dict(prior_targets=[], terms=[r[:3] for r in terms]))
    db.execute("INSERT INTO direct_xml VALUES(?,?,?)", (name, "r" if name == "XML" else None, json.dumps(data)))


def test_xml_sites_are_not_the_numeric_roles_or_a_direction(sample):
    path, db = sample
    _register(db, [["a", 0, "-1", "O"], ["b", 1, "1", "O"]], "BiGG", "XML")
    _xml(db, "XML", [["a_c", "c", "-1", "O"], ["a_p", "p", "1", "O"]])
    db.commit()
    with AGDReactionDatabase(path) as reader:
        out = reader.find_source_annotations("BiGG", "XML")
        assert out["decision"] == "verified_bigg_column"
        assert [v[1] for v in out["original"]["terms"]] == ["c", "p"]
        assert [v["role"] for v in out["equation"]["terms"]] == [0, 1]
        assert not out["original"]["annotation_transfer"]
    db.execute("""UPDATE direct_xml SET detail=json_set(detail,'$.terms[1][1]','e')""")
    db.commit()
    with AGDReactionDatabase(path) as reader, pytest.raises(ValueError):
        reader.find_source_annotations("BiGG", "XML")


def test_only_registered_ionic_form_is_the_source_drawing(sample):
    path, db = sample
    original = [["a", 0, "-1", "COP(=O)([O-])OCC[NH3+]"], ["b", 0, "1", "CCOP(=O)(O)OCN"]]
    replay = [["a", 0, "-1", "COP(=O)([O-])OCCN"], original[1], ["h", 0, "-1", "[H+]"]]
    key = _register(db, original, "BiGG", "lipid", replay)
    _xml(db, "lipid", [[m + "_p", "p", q, g] for m, k, q, g in original])
    report = dict(parent="r", ordinal=3, match="reversible_ionic", source_chemical_key=key,
                  chemical_key=_signature(replay)[1])
    proof = dict(report, original_terms=original, terms=replay, annotation_transfer=False,
                 replay_chemical_key=report["chemical_key"], ledger=dict(source_h="0", target_h="-1"))
    db.execute("INSERT INTO direct_parent_source VALUES('lipid','verified_drawing',?)", (json.dumps(report),))
    db.execute("INSERT INTO direct_parent VALUES('r',3,'BiGG','lipid',?,NULL,'verified_drawing',?)",
               (report["chemical_key"], json.dumps(proof)))
    db.commit()
    with AGDReactionDatabase(path) as reader:
        out = reader.find_source_annotations("BiGG", "lipid")
        rec = out["recovery"]
        assert rec["chemical_key"] == out["original"]["chemical_key"] != rec["replay_key"]
        assert rec["replay_terms"] == replay and rec["terms"] == original
        assert len(out["equation"]["terms"]) == 2
    db.execute("UPDATE direct_receipt SET detail=json_set(detail,'$.replay_key','bad')")
    db.commit()
    with AGDReactionDatabase(path) as reader, pytest.raises(ValueError):
        reader.find_source_annotations("BiGG", "lipid")


def test_projection_is_not_a_second_primary(sample):
    path, db = sample
    terms = [["a", 0, "-1", "CCO"], ["b", 0, "1", "COC"]]
    key = _register(db, terms, "Human-GEM", "MAR")
    packet = dict(chemical_key=key, terms=terms, annotation_transfer=False,
                  originals=[dict(source="Human-GEM", accession="MAR", terms=[["u", "c", "-1"], ["v", "c", "1"]]),
                             dict(source="BiGG", accession="HMR", terms=[["u_c", "c", "-1"], ["v_c", "c", "1"]],
                                  slots={"u": "u_c", "v": "v_c"})],
                  molecules={"u": dict(graph="CCO", site="c"), "v": dict(graph="COC", site="c")})
    for p, i, via, child, decision in (("r", 3, "BiGG", None, "verified_drawing"), ("s", 5, "VMH", "r", "registered")):
        db.execute("INSERT INTO direct_original VALUES(?,?,'Human-GEM','MAR',?,?,?,?)",
                   (p, i, key, child, decision, json.dumps(dict(packet, via=[via, "HMR"]))))
    proof = dict(ordinal=5, chemical_key=key, terms=terms)
    db.execute("INSERT INTO direct_added VALUES('s','r','r20_original',?)", (json.dumps(proof),))
    db.commit()
    with AGDReactionDatabase(path) as reader:
        human = reader.find_source_annotations("Human-GEM", "MAR")
        bigg = reader.find_source_annotations("BiGG", "HMR")
        projection = reader.find_source_annotations("VMH", "HMR")
        assert human["equation"] == bigg["equation"]
        assert len(human["recovery"]["originals"]) == 1
        assert projection["equation"] is None and not projection["instances"]
        assert not projection["related_recoveries"][0]["independent"]
        assert human["related_recoveries"] == projection["related_recoveries"]
    db.execute("DELETE FROM direct_receipt")
    db.commit()
    with AGDReactionDatabase(path) as reader, pytest.raises(ValueError):
        reader.find_source_annotations("VMH", "HMR")


def test_rejections_are_auditable_but_have_no_equation(sample):
    path, db = sample
    db.executescript("""
        INSERT INTO direct_original VALUES('r',0,'Human-GEM','bad','key',NULL,'no_bigg_primary','{}');
        INSERT INTO direct_xml VALUES('lipid',NULL,'{}');
        INSERT INTO direct_parent_source VALUES('lipid','blocked','{}');
    """)
    with AGDReactionDatabase(path) as reader:
        for s, a, decision in (("Human-GEM", "bad", "no_bigg_primary"), ("BiGG", "lipid", "blocked")):
            out = reader.find_source_annotations(s, a)
            assert out["decision"] == decision and out["equation"] is None and not out["instances"]
            assert "original" not in out and "recovery" not in out
        with pytest.raises(KeyError):
            reader.find_source_annotations("Human-GEM", "unknown")
