"""A shared term never bypasses a discrepancy or resolves multiple orientations."""
from src import agd_ontology_members as member


def _row():
    slot = dict(mid="x", smiles="O", inchikey="water", q="-1")
    return dict(parent_slots=[slot], source_slots=[slot], prior_vetoes=[], go_authorizes_ec=False,
                go_terms=["a term"], prior_reviews=[], note_review=[], parent="m")


def test_different_fixed_reactants_cannot_be_accepted_on_class_similarity():
    row = _row()
    row["source_slots"] = [dict(row["parent_slots"][0], mid="y")]
    assert member._evaluate(None, "needs_chemistry", row) == "different_fixed_participants"
    assert member._evaluate(None, "prior_counterevidence", row) == "prior_counterevidence"


def test_ambiguous_alignment_and_unresolved_notes(monkeypatch):
    def evidence(db, info, sign):
        yield dict(direction_sign=sign, method="independent")
    monkeypatch.setattr(member, "_graphs", evidence)
    row = dict(_row(), parent_slots=[])
    assert member._evaluate(None, "needs_chemistry", row) == "nonunique_structural_alignment"
    row = dict(_row(), note_review=None)
    assert member._evaluate(None, "unresolved_negative_clause", row) == "unresolved_negative_clause"
    row = dict(_row(), prior_reviews=[dict(parent="m", stages=[dict(sign=-1)])])
    assert member._evaluate(None, "needs_chemistry", row) == "inconsistent_prior_orientation"
