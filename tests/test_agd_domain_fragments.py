"""Independent receipts and exact per-site accounting for split source drawings."""

from fractions import Fraction
import json
import sqlite3

from src.agd_domain_fragments import _alternatives, _parent
from src.agd_formula_join import signature
from src.agd_union_catalogue import _encode_key
from src.agd_variant_fragments import _inspect


def _case(raw, formula, terms, compounds, native, *, circular=False, publisher=None):
    db = sqlite3.connect(":memory:")
    db.execute("CREATE TABLE annotation_origin(source,accession,prior_id)")
    db.execute("CREATE TABLE annotation_source(source,accession,packet,equation_id)")
    if circular:
        db.execute("INSERT INTO annotation_origin VALUES('ModelSEED','same','parent')")
    record = dict(source="ModelSEED", status="OK", id="same", issue="",
                  terms=native if publisher is None else publisher)
    db.execute("INSERT INTO annotation_source VALUES('ModelSEED','same',?,'target')",
               (json.dumps(record),))
    part = "metabolic" if len({k for m, k, q in terms}) == 1 else "transport"
    strict = {g: [m] for m, (g, f, z) in compounds.items()}
    sites = {"salt": _inspect("disconnected", raw, formula, 0, strict)[1]}
    options = _alternatives(sites, strict, compounds)
    key = signature([(compounds[m][0], k, Fraction(q)) for m, k, q in native])
    lookup = {_encode_key(key): ("target", part, json.dumps(native))}
    result = _parent(db, "parent", part, terms, sites, options,
                     dict(compounds, salt=("", formula, 0)), {}, lookup, lambda s, m: compounds[m])
    db.close()
    return result


def test_hydrate_cannot_lose_ions_or_water_and_cannot_cite_its_parent():
    compounds = dict(na=("[Na+]", "Na", 1), cl=("[Cl-]", "Cl", -1), w=("O", "H2O", 0))
    terms = [["salt", 0, "-1/2"], ["salt", 1, "1/2"]]
    native = [[m, k, str(sign * (2 if m == "w" else 1))]
              for m in compounds for k, sign in [(0, 1), (1, -1)]]
    args = ("[Na+].[Cl-].O.O", "H4NaClO2", terms, compounds)
    status, child, changes, proof = _case(*args, native)
    assert (status, child) == ("registered", "target")
    assert changes == {"salt": ["[Na+]", "[Cl-]", "O", "O"]}
    selected = proof["trials"][proof["selected"]]
    assert not proof["annotation_transfer"] and len(selected["contributions"]) == 8
    assert {r["target_over_projection"] for r in selected["alignments"]} == {"2", "-2"}
    assert _case(*args, native[:-2])[0] == "no_strict_equation"
    assert _case(*args, native, circular=True)[0] == "no_independent_original"
    assert _case(*args, native, publisher=native[:-2])[0] == "no_independent_original"


def test_zero_column_cannot_be_redefined_as_an_ammonia_protonation():
    compounds = dict(h=("[H+]", "H", 1), w=("O", "H2O", 0),
                     ammonia=("N", "H3N", 0), ion=("[NH4+]", "H4N", 1))
    terms = [["salt", 0, "-1"], ["h", 0, "-1"], ["ion", 0, "1"], ["w", 0, "1"]]
    native = [["ammonia", 0, "-1"], ["h", 0, "-1"], ["ion", 0, "1"]]
    status, child, changes, proof = _case("[NH4+].[OH-]", "H5NO", terms, compounds, native)
    assert (status, child, changes) == ("collapsed_column", None, {})
    assert {t["decision"] for t in proof["trials"]} == {"collapsed_column", "supported_column"}
    zero = next(t for t in proof["trials"] if not t["projection"])
    assert zero["compensations"] == {0: "1"}
    assert zero["identities"]["[OH-]"]["edit"]["reverse"] == [[0, 0, "O", -1]]


def test_acid_form_must_not_imply_a_membrane_proton_coupling():
    compounds = dict(h=("[H+]", "H", 1), na=("[Na+]", "Na", 1),
                     acid=("CC(=O)O", "C2H4O2", 0))
    terms = [["salt", 0, "-1"], ["salt", 1, "1"]]
    native = [[m, k, str(sign * (-1 if m == "h" else 1))]
              for m in compounds for k, sign in [(0, 1), (1, -1)]]
    result = _case("CC(=O)[O-].[Na+]", "C2H3NaO2", terms, compounds, native)
    assert result[:3] == ("membrane_proton_shift", None, {})
    trial, = result[-1]["trials"]
    assert trial["compensations"] == {0: "1", 1: "-1"}
    assert not trial["residual"] and trial["originals"]
