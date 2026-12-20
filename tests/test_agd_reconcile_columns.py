"""R9 keeps stoichiometry, topology, provenance and molecular identity coupled."""
from fractions import Fraction
import json
import sqlite3

import pytest
from rdkit import Chem

from src.agd_formula_join import signature
from src.agd_reconcile_columns import (
    _SCHEMA as RECONCILE, _match, _pmf_projection, _publisher, SourceColumns,
)
from src.agd_union_catalogue import _SCHEMA as CATALOGUE, _encode_key, encode


LEFT, RIGHT = "C[C@H](O)C(=O)O", "C[C@@H](O)C(=O)O"
COMPOUNDS = {
    "pmf": ("PMF", "H", 1, "[H+]"),
    "h": ("proton", "H", 1, "[H+]"),
    "x": ("ethanol", "C2H6O", 0, "CCO"),
    "y": ("dimethyl ether", "C2H6O", 0, "COC"),
    "u": ("lactic acid", "C3H6O3", 0, "CC(O)C(=O)O"),
    "s": ("isomer 1", "C3H6O3", 0, LEFT),
    "r": ("isomer 2", "C3H6O3", 0, RIGHT),
}
PMF = {"pmf": "abstract_pmf"}
STEREO = {"u": "stereo"}


def _transport(*substances):
    return [(m, k, Fraction(q)) for k, q in [(0, -1), (1, 1)] for m in substances]


def _bigg(*substances):
    terms = [[m + "_" + role, role, str(q)] for m, k, q in _transport(*substances)
             for role in ["ce"[k]]]
    return dict(issue="", xml_confirmed=True, terms=terms)


@pytest.fixture
def db():
    con = sqlite3.connect(":memory:")
    con.executescript("""
        PRAGMA foreign_keys=ON;
        CREATE TABLE reaction(id TEXT PRIMARY KEY);
        CREATE TABLE metabolite(id TEXT PRIMARY KEY,annotations TEXT);
        CREATE TABLE annotation_origin(prior_id,source,accession);
        CREATE TABLE expansion_instance(parent,child,relation,substitutions,proof);
    """ + CATALOGUE + RECONCILE)
    for mid, row in COMPOUNDS.items():
        con.execute("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", (mid, *row))
        _, f, z, g = row
        packet = dict(formula=f, charge=z, smiles=g, xml_formula=f, xml_charge=z)
        for role in "ce":
            con.execute("INSERT INTO annotation_molecule VALUES('BiGG',?,?,?,'')",
                        (mid + "_" + role, json.dumps(packet), g))
    try:
        yield con
    finally:
        con.close()


def test_raw_proton_accession_required_even_if_graph_and_charge_match(db):
    key = _encode_key(signature([(COMPOUNDS[m][-1], k, q) for m, k, q in _transport("h", "x")]))
    original = _bigg("h", "x")

    def verify(record):
        return _publisher(db, "BiGG", record, key, True)

    status, proof = verify(original)
    assert status == "exact_original"
    assert proof["hydrogens"] == [["h_c", 0, "-1"], ["h_e", 1, "1"]]
    assert verify(dict(original, xml_confirmed=False))[0] == "no_independent_record"
    assert verify(dict(original, projection=True))[0] == "no_independent_record"
    assert verify(_bigg("pmf", "x"))[0] == "abstract_original"
    assert verify(_bigg("h"))[0] == "not_explicit_proton_transfer"
    assert verify(_bigg("h", "y"))[0] == "original_not_exact_target"


def _project(db, record, terms=None):
    terms = _transport("pmf", "x") if terms is None else terms
    return _pmf_projection(db, terms, PMF, COMPOUNDS, "BiGG", record, "h")


def test_pmf_projection_requires_explicit_coupling_across_distinct_sites(db):
    original = _bigg("h", "x")
    terms, proof = _project(db, original)
    assert terms == _transport("h", "x")
    assert proof["original"] == original["terms"]
    assert _project(db, _bigg("pmf", "x")) is None
    assert _project(db, dict(original, xml_confirmed=False)) is None
    assert _project(db, _bigg("h"), _transport("pmf")) is None
    assert _project(db, original, _transport("pmf", "h")) is None
    for factor in (-1, 2):
        altered = [(m, k, factor * q if m == "x" else q) for m, k, q in _transport("pmf", "x")]
        assert _project(db, original, altered) is None


def test_missing_bigg_graph_needs_reciprocal_mnx_identity(db):
    original = _bigg("h", "x")
    db.execute("""UPDATE annotation_molecule SET graph='',issue='missing_or_generic_structure',
                  packet=json_remove(packet,'$.smiles') WHERE source='BiGG' AND accession='x_e'""")
    refs = {"bigg.metabolite": ["x"], "metanetx.chemical": ["MNXM-test"]}
    db.execute("INSERT INTO metabolite VALUES('x',?)", (json.dumps(dict(cross_references=refs)),))
    key = Chem.MolToInchiKey(Chem.MolFromSmiles("CCO"))
    packet = dict(smiles="CCO", formula="C2H6O", charge=0, inchikey=key, preferred="biggM:y")
    db.execute("INSERT INTO annotation_molecule VALUES('MNX','MNXM-test',?,'CCO','')",
               (json.dumps(packet),))
    assert _project(db, original) is None
    db.execute("UPDATE annotation_molecule SET packet=json_set(packet,'$.preferred','biggM:x') WHERE source='MNX'")
    projected, proof = _project(db, original)
    assert projected == _transport("h", "x")
    assert proof["witnesses"]["x_e"]["key"] == key
    db.execute("UPDATE annotation_molecule SET packet=json_set(packet,'$.inchikey','wrong') WHERE source='MNX'")
    assert _project(db, original) is None


def test_signed_alignment_preserves_relative_slots_and_ratios():
    base = [("x", 0, Fraction(-1, 2)), ("y", 1, Fraction(1, 2)),
            ("pmf", 0, Fraction(-1)), ("pmf", 1, Fraction(1))]
    target = [("h", 7, -2), ("y", 7, -1), ("h", 8, 2), ("x", 8, 1)]

    def match(entries):
        return _match(base, entries, COMPOUNDS, PMF, {})

    status, proof = match(target)
    assert status == "matched"
    assert proof["scale"] == "-2" and proof["roles"] == {0: 8, 1: 7}
    assert proof["changes"] == {"pmf": "[H+]"}
    assert match(target[:-1] + [("x", 7, 1)])[0] == "no_exact_signed_alignment"
    assert match(target[:-1] + [("x", 9, 1)])[0] == "different_slots"
    assert match([("h", 7, -3), target[1], ("h", 8, 3), target[-1]])[0] == "no_exact_signed_alignment"


def test_stereo_refinement_cannot_switch_isomers_across_membrane():
    def match(first, second, options=()):
        target = [(first, 0, Fraction(-1)), (second, 1, Fraction(1))]
        return _match(_transport("u"), target, COMPOUNDS, STEREO, {"u": set(options)})[0]

    assert match("s", "s") == "matched"
    assert match("s", "r") == "no_exact_signed_alignment"
    assert match("r", "r", [LEFT]) == "no_exact_signed_alignment"
    assert _match(_transport("s"), _transport("r"), COMPOUNDS, {}, {})[0] == "no_exact_signed_alignment"


def _runner(db, baseline):
    seed = SourceColumns(db, STEREO)
    seed._put("parent", "unassigned", "closed", _transport("u"), False, False)
    if baseline:
        seed._put("old", "specified", "closed", _transport("s"), True, True)
    return SourceColumns(db, STEREO)


def _compare(runner, graphs, reuse=()):
    return runner.compare("parent", "transport", json.dumps(encode(_transport("u"))),
                          "structure", STEREO, {"u": set(graphs)}, set(reuse), True)


def test_ambiguous_members_only_reuse_independent_equations(db):
    runner = _runner(db, True)
    status, _ = _compare(runner, [LEFT, RIGHT])
    assert status == "linked"
    rows = db.execute("""SELECT child,decision,detail FROM reconcile_trial
                         WHERE method='structure'""").fetchall()
    assert {(rid, status) for rid, status, _ in rows} == {
        ("old", "identical"), (None, "requires_joint_evidence")}
    proofs = [json.loads(raw) for _, _, raw in rows]
    assert len({p["assignment_id"] for p in proofs}) == len(proofs) == 2
    assert all(p["multiple"] and p["reuse_only"] for p in proofs)
    assert all(p["terms"] == [[LEFT if rid else RIGHT, 0, "-1"], [LEFT if rid else RIGHT, 1, "1"]]
               for (rid, _, _), p in zip(rows, proofs, strict=True))
    assert db.execute("SELECT child FROM expansion_instance").fetchall() == [("old",)]
    assert db.execute("SELECT count(*) FROM annotation_equation").fetchone() == (2,)


def test_member_only_evidence_never_fabricates_a_new_equation(db):
    runner = _runner(db, False)
    status, _ = _compare(runner, [LEFT], [("u", LEFT)])
    assert status == "no_joint_identity"
    assert db.execute("SELECT child,decision FROM reconcile_trial").fetchall() == [
        (None, "requires_joint_evidence")]


def test_new_equation_has_no_flux_and_is_not_independent_evidence(db):
    runner = _runner(db, False)
    status, _ = _compare(runner, [LEFT])
    assert status == "linked"
    assert db.execute("SELECT kind,flux_id,ez_ready FROM annotation_equation WHERE id!='parent'").fetchall() == [
        ("derived", None, 0)]
    decision, target, _ = runner._resolve(_transport("s"), True, "duplicate")
    assert (decision, target) == ("requires_joint_evidence", None)


def test_unresolved_stereo_reuses_both_compatible_columns_without_inventing_one(db):
    runner = _runner(db, True)
    runner._put("other", "other isomer", "closed", _transport("r"), True, True)
    status, detail = _compare(SourceColumns(db, STEREO), [])
    assert status == "linked" and detail["joint"] == 2
    assert set(db.execute("SELECT method,child FROM reconcile_trial")) == {
        ("registered_stereo", "old"), ("registered_stereo", "other")}
    assert db.execute("SELECT count(*) FROM annotation_equation").fetchone() == (3,)


def test_acid_forms_with_two_isomers_require_unique_graph_and_local_proton_count(db):
    for mid, graph in [("a", "C[C@H](O)C(=O)[O-]"), ("b", "C[C@@H](O)C(=O)[O-]")]:
        db.execute("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", (mid, mid, "C3H5O3", -1, graph))
    seed = SourceColumns(db, STEREO)
    seed._put("old", "isomers", "closed", [("a", 0, Fraction(-1)), ("b", 0, Fraction(1))], True, True)
    runner = SourceColumns(db, STEREO)
    acid = [("s", 0, Fraction(1)), ("r", 0, Fraction(-1))]
    assert runner._resolve(acid, True, "acid")[:2] == ("proton_form", "old")
    assert runner._resolve(acid + [("h", 0, Fraction(1))], True, "bad coupling")[1] is None
