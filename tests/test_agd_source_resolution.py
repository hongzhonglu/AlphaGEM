"""Accession resolution tests with no dependence on external catalogue files."""

import json
import sqlite3

import pytest

from src import agd_source_resolution as resolver
from src.agd_reaction_database import AGDReactionDatabase


@pytest.fixture
def catalog(tmp_path):
    path = tmp_path / "db.sqlite"
    con = sqlite3.connect(path)
    con.executescript("""
        PRAGMA user_version=2;
        CREATE TABLE source_reaction(source,source_id,reaction_id,legacy_id,relation);
        CREATE TABLE annotation_record(source,source_id,status);
        CREATE TABLE annotation_member(source,source_id,family_id);
        CREATE TABLE family_target(family_id,reaction_id);
        CREATE TABLE reaction(id,partition,role_count,lower_bound,upper_bound,annotations);
        CREATE TABLE reaction_term(reaction_id,slot,metabolite_id,role,coefficient);
        CREATE TABLE metabolite(id,formula,charge,annotations);
        CREATE TABLE id_transition(previous_id,reaction_id);
        CREATE TABLE reaction_alias(legacy_id,reaction_id);
        INSERT INTO annotation_record VALUES ('rhea','1','family_member'),('rhea','2','family_member');
        INSERT INTO annotation_member VALUES ('rhea','1','specific'),('rhea','2','generic');
        INSERT INTO family_target VALUES ('specific','r'),('generic','g');
        INSERT INTO source_reaction VALUES
            ('rhea','3','r','prior','named_catalogue_xref'),
            ('rhea','4','x','closed','named_catalogue_xref'),
            ('rhea','5','r','prior','named_catalogue_xref'),
            ('rhea','5','x','closed','named_catalogue_xref');
        INSERT INTO reaction VALUES ('r','metabolic',1,-10,10,'{}'),
            ('g','metabolic',1,0,0,'{"annotation_only":true}'),('x','metabolic',1,0,0,'{}');
        INSERT INTO reaction_alias VALUES ('prior','r');
        INSERT INTO reaction_term VALUES ('r',0,'a',0,'1/2'), ('r',1,'b',0,'-1/2');
    """)
    # Same composition, different connectivity: CCO vs COC.
    for identifier, smile in (("a", "CCO"), ("b", "COC")):
        metadata = {"representative_legacy_id": "x",
                    "source_members": {"x": {"cross_references": {"smiles": smile}}}}
        con.execute("INSERT INTO metabolite VALUES (?, 'C2H6O', 0, ?)",
                    (identifier, json.dumps(metadata)))
    con.commit()
    con.close()
    with AGDReactionDatabase(path) as database:
        yield database


@pytest.mark.parametrize("accession,reason", [
    ("1", "family_not_equation"), ("2", "annotation_only"),
    ("4", "closed_reaction"), ("5", "ambiguous_source_link"),
    ("6", "unknown_source"), ("", "invalid_accession"),
])
def test_weak_links_never_become_model_equations(catalog, accession, reason):
    result = resolver.resolve_rhea(catalog, accession)
    assert result["status"] == "rejected" and result["reason"] == reason
    assert "reaction_id" not in result


def test_direct_catalogue_without_audit_only_confirms_lookup(catalog):
    result = resolver.resolve_rhea(catalog, "3")
    assert result["reaction_id"] == "r"
    assert result["equation_check"] == "not_checked"
    assert "source_terms" not in result


def test_signed_reversed_source_alias_and_unlinked_legacy(catalog, monkeypatch):
    record = dict(master_id="3", rhea_status="Approved", complete_structure=True,
                  recommended_disposition="existing_equivalent", b0_structural_matches=["prior"],
                  known_source_locations=[], source_transport=False, chemistry_issues=[],
                  source_parse_issues=[], balance_state="balanced", source_balance=True,
                  participants=[
                      dict(accession="CHEBI:1", signed_coefficient="-1", formula="C2H6O",
                           charge=0, inchikey="LFQSCWFLJHTTHZ-UHFFFAOYSA-N"),
                      dict(accession="CHEBI:2", signed_coefficient="1", formula="C2H6O",
                           charge=0, inchikey="LCGLNKUTAGEVQW-UHFFFAOYSA-N"),
                  ])
    monkeypatch.setattr(resolver, "_source", lambda *_: record)
    result = resolver.resolve_rhea(catalog, "7")
    assert result["master_id"] == "3"
    assert result["scale_agd_vs_source"] == "-1/2"
    assert result["source_terms"] == [
        dict(chebi="1", coefficient="-1", metabolite_id="a"),
        dict(chebi="2", coefficient="1", metabolite_id="b"),
    ]
    record["master_id"] = "7"
    assert resolver.resolve_rhea(catalog, "7")["reason"] == "verified_legacy_equation"
    record["participants"][0]["signed_coefficient"] = "-2"
    assert resolver.resolve_rhea(catalog, "7")["equation_check"] == "stoichiometry_mismatch"
    record["participants"][0]["inchikey"] = "LFQSCWFLJHTTHZ-NONMATCHXX-N"
    assert resolver.resolve_rhea(catalog, "7")["equation_check"] == "participant_mismatch"


def test_changed_evidence_is_not_a_lookup_only_installation(catalog, tmp_path):
    evidence = tmp_path / resolver._AUDIT_FILE
    evidence.parent.mkdir(parents=True)
    evidence.write_text("{}\n")
    with pytest.raises(ValueError, match="SHA-256"):
        resolver.resolve_rhea(catalog, "3", resource_root=tmp_path)
