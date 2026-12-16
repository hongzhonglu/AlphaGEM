"""Release-independent checks of the EC handoff and evidence exclusions."""

from contextlib import closing
import sqlite3

import pytest

from src import agd_ec_coverage as coverage
from src import agd_ec_index, agd_ez_index, agd_specificity
from src.agd_ec_sources import _fixed_h, _seed_equation


@pytest.fixture
def db():
    with closing(sqlite3.connect(":memory:")) as db:
        db.executescript(agd_ez_index._SCHEMA + agd_ec_index._SCHEMA + coverage._SCHEMA)
        definitions = coverage._definitions(
            "ID   1.1.1.1\nDE   Active.\n//\nID   1.1.1.2\nDE   Transferred entry: 1.1.1.1.\n//\n"
            "ID   1.1.1.3\nDE   Transferred entry: 1.1.1.2.\n//\n"
            "ID   1.1.1.4\nDE   Deleted entry.\n//\n"
            "ID   1.1.1.5\nDE   Transferred entry: 1.1.1.1, 1.1.1.2\nDE   and 1.1.1.3.\n//\n"
            "ID   1.1.1.6\nDE   Transferred entry: 1.1.1.4.\n//\n"
            "ID   1.1.1.7\nDE   Transferred entry: 1.1.1.8.\n//\n")
        db.executemany("INSERT INTO ec_alias VALUES(?,?,?,?)", (
            (ec, *coverage._resolve(definitions, ec), text) for ec, text in definitions.items()))
        yield db


def test_ambiguous_or_invalid_code_never_resurrected(db):
    for raw in ("1.1.1.-", "1.1.1.n3", "1.1.1.0", "EC:1.1.1.1.3", "1.1.1.1;1.1.1.2"):
        assert coverage.normalize_ec_reason(db, raw) == (None, "invalid")
    assert coverage.normalize_ec_reason(db, "EC:1.1.1.3") == ("1.1.1.1", "transferred")
    assert coverage.normalize_ec_reason(db, "1.1.1.5") == (None, "split")
    assert coverage.normalize_ec_reason(db, "1.1.1.6") == (None, "deleted")
    assert coverage.normalize_ec_reason(db, "1.1.1.7") == (None, "missing_transfer_target")
    assert coverage.normalize_ec_reason(db, "1.1.1.8") == ("1.1.1.8", "unverified")
    with pytest.raises(ValueError, match="Cycle"):
        coverage._resolve({"1.1.1.1": "Transferred entry: 1.1.1.1."}, "1.1.1.1")


def test_collapsed_aliases_preserve_provenance_and_unknown_exact_matches(db):
    db.executemany("INSERT INTO ec_specific_baseline VALUES (?,?,?)", [
        ("1.1.1.1", "r", "agd"), ("1.1.1.2", "r", "agd"), ("1.1.1.3", "s", "agd"),
        ("1.1.1.4", "s", "agd"), ("1.1.1.5", "t", "agd"), ("1.1.1.8", "u", "agd")])
    pairs, origins = coverage._canonical_pairs(db)
    assert pairs == {("1.1.1.1", "r"): "agd", ("1.1.1.1", "s"): "enzyme_transfer",
                     ("1.1.1.8", "u"): "agd"}
    assert {ec for _, rid, _, ec in origins if rid == "r"} == {"1.1.1.1", "1.1.1.2"}


def test_two_conflicting_witnesses_are_not_order_dependent():
    rows = [("a", "seed", "1", "verified", ["r"]), ("b", "rh", "2", "verified", ["r"]),
            ("a", "kegg", "3", "xref_only", ["s"]), ("a", "rh", "4", "verified", ["t"]),
            ("a", "rh", "5", "verified", ["u"]), ("c", "seed", "6", "verified", ["v"])]
    for evidence in (rows, rows[::-1]):
        result = coverage._adjudicate(evidence, {"r", "s", "u", "v"}, {"u": {"b"}}, {"a", "b"})
        assert {name: status for _, _, name, status, _ in result} == {
            "1": "conflicting_ec", "2": "conflicting_ec", "3": "xref_only",
            "4": "no_unique_eligible_equation", "5": "conflicting_ec", "6": "not_current_ec"}


def test_stored_whole_equation_must_match_signed_terms(db):
    db.executescript("""
        INSERT INTO compound VALUES('a','a','CCO','CCO','ok','C2H6O',0),
                                   ('b','b','COC','COC','ok','C2H6O',0);
        INSERT INTO term VALUES ('r',1,'a',0,'-1/2'),('r',2,'b',0,'1/2');
    """)
    record = dict(relation="agd_exact_signed_equation_and_clear_ec",
                  whole_equation_proof={"signed_scale": "-1/2", "role_map": {"0": 0}},
                  source_slots=[dict(role=0, coefficient="1", fixed_h_key=_fixed_h("CCO")),
                                dict(role=0, coefficient="-1", fixed_h_key=_fixed_h("COC"))])
    assert _seed_equation(db, "r", record)
    db.execute("UPDATE term SET coefficient='1' WHERE slot=2")
    assert not _seed_equation(db, "r", record)


def test_open_coverage_checks_derived_data_not_just_master_version(db, tmp_path, monkeypatch):
    db.executemany("INSERT INTO meta VALUES(?,?)", [
        ("agd_sha256", agd_specificity._AGD_27),
        ("rdkit_version", agd_specificity.rdBase.rdkitVersion)])
    db.commit()
    path = tmp_path / "copy.sqlite"
    with closing(sqlite3.connect(path)) as copy:
        db.backup(copy)
    monkeypatch.setattr(agd_specificity, "_INDEX", agd_specificity._digest(db))
    monkeypatch.setattr(coverage, "_COVERAGE_RELEASE", coverage._digest(db))
    with coverage.open_coverage(path) as checked:
        assert coverage.normalize_ec(checked, "1.1.1.2") == "1.1.1.1"
        with pytest.raises(sqlite3.OperationalError):
            checked.execute("DELETE FROM ec_alias")
    with closing(sqlite3.connect(path)) as writer, writer:
        writer.execute("UPDATE ec_alias SET canonical_ec='1.1.1.9' WHERE ec='1.1.1.2'")
    with pytest.raises(ValueError, match="verified AGD"):
        with coverage.open_coverage(path):
            pytest.fail("Altered release opened")
