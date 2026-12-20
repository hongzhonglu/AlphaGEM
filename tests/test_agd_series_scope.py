"""Do not extend an exclusion beyond, or short of, the named chemical scope."""
from src.agd_series_scope import _notes


def test_alternate_quinone_veto_requires_the_other_pair():
    note = "Does not accept menaquinone."
    assert _notes(note, "a ubiquinone + A = a ubiquinol + B")
    assert _notes(note, "a menaquinone + A = a menaquinol + B") is None
    assert _notes(note, "a ubiquinone + A = B") is None


def test_secondary_veto_is_not_swallowed_by_activation_note():
    note = "It does not require amines for activation."
    assert _notes(note, "A = B")
    assert _notes(note + " -!- The enzyme does not accept B.", "A = B") is None


def test_excluding_hydroquinol_does_not_identify_an_unspecified_state():
    note = "The vertebrate enzyme has no activity with methoxy-benzoquinol (cf. EC 1.1.1.1)."
    assert _notes(note, "a methoxy-benzoquinone + C = D")
    assert _notes(note, "a methoxy-benzoquinol + C = D") is None
    assert _notes(note, "a quinol + C = D") is None
