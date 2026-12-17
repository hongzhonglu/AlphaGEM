"""Negative controls for stoichiometric provenance and explicit withdrawals."""

from contextlib import closing
import sqlite3

import pytest

from src.agd_formula_lineage import _replay, _retention


def test_proton_changes_cannot_move_to_the_other_site():
    parent = [(0, "g", 0, "-1"), (1, "fixed", 1, "1"), (2, "h", 0, "-1")]
    child = [(0, "x", 1, "2"), (1, "equivalent", 0, "-2"), (2, "h", 0, "-1")]
    proof = {
        "substitutions": {"0": {"generic": "g", "specific": "x", "compound": "R"}},
        "local_protons": {"0": "1", "1": "1/2"},
        "alignment": [{"signed_scale": "-2", "parent_to_child_role": [1, 0]}],
    }
    graphs = dict(fixed="CCC", equivalent="CCC", x="CC", h="[H+]")
    _replay(parent, child, proof, graphs.__getitem__, "h", {"R": "g"})
    bad = dict(proof, local_protons={"0": "1/2", "1": "1"})
    with pytest.raises(ValueError, match="Whole equation"):
        _replay(parent, child, bad, graphs.__getitem__, "h", {"R": "g"})
    with pytest.raises(ValueError, match="Whole equation"):
        _replay(parent, child[:-1], proof, graphs.__getitem__, "h", {"R": "g"})


def test_explicit_retraction_removes_only_last_derived_link_and_never_the_native_equation():
    with closing(sqlite3.connect(":memory:")) as old, closing(sqlite3.connect(":memory:")) as db:
        for conn in (old, db):
            conn.executescript("""
                CREATE TABLE generic_instance(parent_id,child_id,origin);
                CREATE TABLE reaction(id);
                INSERT INTO reaction VALUES ('shared'), ('native'), ('gone');
                INSERT INTO generic_instance VALUES
                    ('a','shared','derived_closed'), ('b','shared','derived_closed'),
                    ('a','native','existing_equation'), ('a','gone','derived_closed');
            """)
        db.execute("DELETE FROM generic_instance WHERE parent_id='a'")
        with pytest.raises(ValueError, match="Lost or altered"):
            _retention(old, db)
        db.executescript("""
            CREATE TABLE generic_retraction(parent_id,child_id,reason);
            INSERT INTO generic_retraction VALUES
                ('a','shared','scope'), ('a','gone','scope'), ('a','native','scope');
        """)
        with pytest.raises(ValueError, match="retained or reused"):
            _retention(old, db)
        db.execute("DELETE FROM reaction WHERE id='gone'")
        counts, kept, retired = _retention(old, db)
        assert kept == {"native", "shared"} and retired == {"gone"}
        assert counts["retained_pairs"] == 1 and counts["retracted_pairs"] == 3
        db.execute("INSERT INTO generic_retraction VALUES ('b','shared','scope')")
        with pytest.raises(ValueError, match="overlapping"):
            _retention(old, db)
