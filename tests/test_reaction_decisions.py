"""The EC gate, a cited activity, and a model assignment are separate claims."""
import gzip
from hashlib import sha256
from types import SimpleNamespace

import pytest

from src import ezs650_stage, reaction_decisions as rxn

EC, OTHER = "1.1.1.1", "1.1.1.2"
SEQ = "MGAY"
DIGEST = rxn._seq(SEQ)


def catalogue(*, kind="open", inherited=False, basis="activity_ec", owners=("ref",)):
    ref = dict(accession="ref", sequence_sha256=DIGEST, reaction_id="r", ec=EC,
               master="10001", pmids="123;234", basis=basis)
    cat = rxn.Catalogue.__new__(rxn.Catalogue)
    cat.accessions = {DIGEST: set(owners)}
    cat.prefix = {DIGEST: "input"}
    cat.by_id = {"ref": [ref]}
    cat.registered = {*owners, "other_ref"}
    cat.by_sequence = {DIGEST: [ref]}
    cat.ec_alias = {EC: EC, OTHER: OTHER}
    cat.open_leaves = {"r"} if kind == "open" else set()
    cat.pairs = {(ec, "r"): (inherited, kind, "retrieved") for ec in (EC, OTHER)}
    cat.leaf = SimpleNamespace(reason=lambda rid: "generic" if rid == "parent" else "")
    return cat


def decision(cat, gene="ref", seq=SEQ, ecs=(EC,), proofs=None):
    key = gene, "r"
    rows, scope = rxn.decide(cat, {gene: seq}, {key: set(ecs)}, set(), proofs or {},
                             {}, {key: (0.99, 0.98, "")})
    return dict(zip(rxn._FIELDS, rows[0], strict=True)), [
        dict(zip(rxn._SCOPE_FIELDS, row, strict=True)) for row in scope]


def test_multi_ec_exact_proof_does_not_cross_ec_or_authorize_insertion():
    row, scope = decision(catalogue(), ecs=(EC, OTHER))
    assert row["annotation"] == "accept" and row["accepted_ec"] == EC
    assert row["pmids"] == "123;234" and row["model_action"] == "no_write"
    assert [r["reason"] for r in scope] == ["direct_activity", "no_matching_explicit_ec"]
    assert decision(catalogue(), ecs=(OTHER,))[0]["annotation"] == "reject"


def test_lookup_citation_keeps_inherited_record_visible_without_claiming_an_ec():
    cat = catalogue(inherited=True, basis="single_protein_ec")
    cat.pairs[EC, "other"] = False, "open", "retrieved"
    keys = {("ref", r): {EC} for r in ("r", "other")}
    rows, scope = rxn.decide(cat, {"ref": SEQ}, keys, set(), {}, {},
                             {key: (0.9, "", "") for key in keys})
    assert all(row[5] == "reject" and row[9] for row in rows)
    detail = next(dict(zip(rxn._SCOPE_FIELDS, v, strict=True)) for v in scope if v[1] == "r")
    assert detail["reason"] == "inherited_lookup_only" and detail["citations"] == "{}"
    assert "123" in detail["lookup_citations"]


def test_cited_reaction_does_not_assert_a_missing_ec_or_authorize_model_use():
    cat = catalogue(basis="single_protein_ec")
    row, scope = decision(cat, gene="locus", ecs=(EC, OTHER))
    assert (row["annotation"], row["reason"], row["master"], row["pmids"]) == (
        "accept", "cited_reaction_only", "10001", "123;234")
    assert row["accepted_ec"] == "" and row["model_action"] == "no_write"
    assert scope[0]["citations"] == "{}" and scope[0]["reviewed_accession"] == "ref"
    assert scope[1]["reason"] == "no_matching_explicit_ec"
    assert decision(cat, ecs=(OTHER,))[0]["annotation"] == "reject"
    cat.by_id["ref"].append(dict(cat.by_id["ref"][0], ec=OTHER, basis="activity_ec"))
    assert decision(cat)[0]["reason"] == "conflicting_activity_ec"
    assert decision(cat, ecs=(EC, OTHER))[0]["accepted_ec"] == OTHER


def test_unique_owner_includes_partial_ec_aliases(tmp_path, monkeypatch):
    cat = catalogue(basis="single_protein_ec")
    raw = f"Entry\tEC number\tSequence\nref\t{EC}\t{SEQ}\npartial\t1.1.1.-\t{SEQ}\n".encode()
    path = tmp_path / "source.tsv.gz"
    path.write_bytes(gzip.compress(raw))
    monkeypatch.setattr(rxn, "SOURCE_SHA", sha256(raw).hexdigest())
    monkeypatch.setattr(rxn, "SOURCE_ROWS", 2)
    cat.prefix, cat.registered, cat.accessions = rxn._identities(path, cat.by_sequence)
    assert decision(cat, "locus")[0]["annotation"] == "reject"
    assert decision(cat, "partial")[0]["annotation"] == "reject"
    assert decision(cat, "ref")[0]["annotation"] == "accept"
    path.write_bytes(gzip.compress(raw.replace(b"partial", b"alias")))
    with pytest.raises(ValueError, match="ownership"):
        rxn._identities(path, cat.by_sequence)


def test_full_sequence_required_and_unknown_locus_needs_unique_accession():
    assert decision(catalogue(), seq=SEQ + "E")[0]["annotation"] == "reject"
    assert decision(catalogue(), gene="other_ref")[0]["annotation"] == "reject"
    row, scope = decision(catalogue(), gene="locus")
    assert row["reason"] == "unique_sequence_activity" and scope[0]["reviewed_accession"] == "ref"
    ambiguous = catalogue(owners=("ref", "second"))
    assert decision(ambiguous, gene="locus")[0]["annotation"] == "reject"
    assert decision(ambiguous, gene="ref")[0]["annotation"] == "accept"


def test_supplement_must_prove_the_same_source_and_strict_open_leaf(tmp_path):
    cat = catalogue(basis="single_protein_ec")
    cat.pairs.clear()
    path = tmp_path / "activity_evidence.tsv"
    header = "gene_id\tec\treaction_id\tmode\treference_id\trhea_master\tpubmed\tlookup_basis\tresult\n"
    line = f"ref\t{EC}\tr\tsequence_match\tref\t10001\t123;234\tsingle_protein_ec\tretrieved\n"

    def check(record):
        path.write_text(header + record)
        rows, _ = rxn.decide(cat, {"ref": SEQ}, {("ref", "r"): {EC}}, rxn.read_activity(path),
                             {}, {}, {("ref", "r"): ("", "", "")})
        return dict(zip(rxn._FIELDS, rows[0], strict=True))

    assert check(line)["reason"] == "cited_reaction_only"
    for old, new in [("sequence_match", "reference_transfer"), ("123;234", "123"),
                     ("10001", "10002"), ("retrieved", "non_strict_structure")]:
        assert check(line.replace(old, new))["annotation"] == "reject"
    with pytest.raises(ValueError, match="Repeated supplemental"):
        check(line + line)
    cat.open_leaves.clear()
    assert check(line)["reason"] == "not_open_verified_equation"


@pytest.mark.parametrize("params", [{"kind": "transport"}, {"kind": "closed"}, {"inherited": True}])
def test_nonopen_or_inherited_link_never_qualifies(params):
    row, _ = decision(catalogue(**params))
    assert row["reason"] == "not_open_verified_equation" and row["annotation"] == "reject"


def test_transfer_support_has_no_double_count_and_respects_exclusions(tmp_path):
    cat = catalogue()
    plm = tmp_path / "hits.tsv"
    plm.write_text(f"gene_id\treference_id\tec\tscore\ng\tref\t{EC}\t0.95\ng\tref\t{OTHER}\t1\n")
    args = ({"g": "MG"}, plm, {"g": {DIGEST: 52}})
    votes = cat.supports(*args, set(), set(), set())
    row, trace = decision(cat, "g", "MG", (EC, OTHER), votes)
    assert row["annotation"] == "reject" and trace[0]["reason"] == "transfer_only"
    assert trace[0]["plm"] == trace[0]["diamond"] == trace[0]["distinct_sequences"] == 1
    assert trace[1]["distinct_sequences"] == 0
    assert not cat.supports(*args, {"ref"}, set(), set())
    assert not cat.supports(*args, set(), {"input"}, set())
    assert not cat.supports(*args, set(), set(), {"234"})


def test_transfer_uses_canonical_ec_and_blocks_all_sequence_aliases(tmp_path):
    cat = catalogue(owners=("ref", "alias"))
    cat.ec_alias["1.1.1.9"] = EC
    plm = tmp_path / "hits.tsv"
    plm.write_text("gene_id\treference_id\tec\tscore\ng\tref\t1.1.1.9\t0.95\n")
    args = ({"g": "MG"}, plm, {"g": {DIGEST: 52}})
    votes = cat.supports(*args, set(), set(), set())
    assert votes["g", EC, "r"]["plm"] == {DIGEST}
    assert not cat.supports(*args, {"alias"}, set(), set())


def test_unresolved_scope_stays_visible_and_non_leaf_is_invalid():
    cat = catalogue(inherited=True)
    row, _ = decision(cat, seq="MG")
    assert row["priority"] and row["reason"] == "inherited_only" and row["annotation"] == "reject"
    with pytest.raises(ValueError, match="Non-leaf"):
        rxn.decide(cat, {"g": "MG"}, {("g", "parent"): {EC}}, set(), {}, {}, {})
    with pytest.raises(ValueError, match="Unbound supplemental"):
        rxn.classify(cat, "g", "MG", "extra", {EC}, set(), {}, {})


def test_gate_checks_raw_sources_even_if_a_forged_route_has_the_right_score(tmp_path):
    raw = tmp_path / "protein_ec_evidence.tsv"
    vote = f"g\t{EC}\tplmsearch\tcounted\t0.1\n"
    raw.write_text("gene_id\tec\tsource\tstatus\tweight\n"
                   f"g\t{EC}\teggnog\tcounted\t0.3\n" + vote)
    (tmp_path / "function_scores.tsv").write_text(
        "gene_id\tec\tclean\tdeepec\teggnog\tplmsearch\tscore\tpassed\tsources\n"
        f"g\t{EC}\t0\t0\t0.3\t0.1\t0.4\tTrue\teggnog;plmsearch\n")
    route = dict(gene_id="g", ec=EC, score="0.4", sources="eggnog;plmsearch")
    assert rxn._verify_gate(tmp_path, {"g"}, [route]) == {("g", EC)}
    with pytest.raises(ValueError, match="conflicting"):
        rxn._verify_gate(tmp_path, {"g"}, [dict(route, sources="clean;deepec")])
    raw.write_text(raw.read_text() + vote)
    with pytest.raises(ValueError, match="duplicate tool"):
        rxn._verify_gate(tmp_path, {"g"}, [route])


def test_digest_consistent_files_cannot_hide_a_missing_scored_reaction(tmp_path):
    names = ["nc650_reactions.tsv", "nc650_pairs.tsv", "nc650_sides.tsv"]
    for name in names:
        (tmp_path / name).write_text("gene_id\n")
    info = {"sha256": {name: rxn.file_digest(tmp_path / name) for name in names}}
    with pytest.raises(ValueError, match="Missing NC650"):
        rxn._roles(tmp_path, {"g": SEQ}, {("g", "r"): {EC}}, info, {}, {})


@pytest.mark.parametrize("model,extra", [
    ("nc650", ["--fasta", "input"]),
    ("nc650-research", ["--prepared-dir", "no_target"]),
    ("nc650-research", ["--research-targets", "explicit"]),
    ("nc650-research", ["--exclude-self", "--work-dir", "work"]),
])
def test_cli_rejects_incompatible_controls_before_loading_weights(tmp_path, model, extra, capsys):
    out = tmp_path / "results"
    with pytest.raises(SystemExit) as exc:
        ezs650_stage.main(["--annotation-backend", "agd", "--ez-stage", "--ez-model", model,
                          "--verify-activities", "--output-dir", str(out), *extra])
    assert exc.value.code == 2 and "--verify-activities" in capsys.readouterr().err
    assert not out.exists()


def test_retired_integrated_verification_never_loads_weights(tmp_path, monkeypatch, capsys):
    from src import ezs650_ensemble

    monkeypatch.setattr(ezs650_ensemble, "load_ensemble", lambda *_: pytest.fail("loaded weights"))
    out = tmp_path / "batch"
    (tmp_path / "prepared/target").mkdir(parents=True)
    with pytest.raises(SystemExit) as exc:
        ezs650_stage.main(["--annotation-backend", "agd", "--ez-stage", "--ez-model",
                          "nc650-research", "--verify-activities", "--output-dir", str(out),
                          "--prepared-dir", str(tmp_path / "prepared")])
    assert exc.value.code == 2 and not out.exists()
    assert "python -m src.reaction_decisions" in capsys.readouterr().err


@pytest.mark.parametrize("destination", ["prepared", "scored", "work"])
def test_offline_audit_cannot_publish_under_inputs(tmp_path, destination):
    paths = [tmp_path / name for name in ("prepared", "scored", "work")]
    prepared, scored, work = paths
    for folder in paths:
        folder.mkdir()
    alias = tmp_path / "alias"
    alias.symlink_to(tmp_path / destination)
    with pytest.raises(ValueError, match="outside"):
        rxn.run(tmp_path, prepared, scored, alias / "annotations", work)
