"""Distinct structural alternatives must not become registered reactions."""
import sqlite3

import pytest

from src.agd_boundary_outcomes import _status, overlay


def test_no_silent_or_speculative_success():
    with pytest.raises(ValueError, match="No structural decision"):
        _status(False, 0, {})
    for n, status in ((0, "all_explicit_rejected"), (3, "hypotheses_only")):
        assert _status(False, 0, dict(mode="explicit", hypotheses=n)) == status
    assert _status(False, 0, dict(mode="indexed")) == "indexed_not_enumerated"
    assert _status(False, 0, dict(identity="chemical_only")) == "verified_nonstandard_chemistry"
    assert _status(False, 1, dict(mode="blocked")) == "registered_instances"


def test_pair_isolation_and_prior_view():
    with sqlite3.connect(":memory:") as db:
        db.executescript("""
            CREATE TABLE annotation_equation(id,name,partition,kind,terms,strict_structure,ez_ready,
                                             flux_id,chemical_key);
            INSERT INTO annotation_equation VALUES('x','test','metabolic','open','[]',0,0,'x','old');
            CREATE VIEW replay_equation AS SELECT * FROM annotation_equation;
            CREATE TABLE labels(ec,equation_id);
            INSERT INTO labels VALUES ('a','x'),('b','x'),('c','x');
            CREATE VIEW annotation_history AS SELECT ec,equation_id,name,partition,kind,strict_structure,
                ez_ready,flux_id,terms,'own' AS evidence,0 AS inherited_only,0 AS unverified_only,
                0 AS scope_conflict FROM labels JOIN replay_equation ON id=equation_id;
            CREATE VIEW annotation_lookup AS SELECT * FROM annotation_history;
            CREATE VIEW replay_active_instance AS SELECT 1,2,3,4,5;
            CREATE TABLE boundary_coordination(parent,decision,detail);
            INSERT INTO boundary_coordination VALUES('x','symmetric','{"graph_key":"new"}');
            CREATE TABLE boundary_pair(equation_id,ec,decision,ready);
            INSERT INTO boundary_pair VALUES('x','a','primary',1),('x','b','no_confirmed_scope',0);
        """)
        overlay(db)
        assert db.execute("SELECT strict_structure,ez_ready,chemical_key FROM replay_equation").fetchone() == (
            1, 1, "new")
        assert db.execute("SELECT sum(ez_ready),sum(strict_structure) FROM boundary_prior_annotation_lookup"
                          ).fetchone() == (0, 0)
        assert dict(db.execute("SELECT ec,ez_ready FROM annotation_lookup")) == {"a": 1, "b": 0, "c": 0}
