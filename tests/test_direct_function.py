"""B2b separates evidence assignment from catalyst composition and location."""

import json
import pickle

import pandas as pd
import pytest

from src.direct_function import Catalogue, Evidence, decide, run_direct_function


@pytest.fixture
def index():
    return Catalogue(
        ec={"1.1.1.1": {"10", "20"}, "1.1.1.2": {"10"}, "1.1.1.3": {"30"}},
        kegg={"R00001": {"10"}, "R00002": {"20"}},
        external={"P1": {"10"}, "P2": {"10", "20"}},
        approved={"10", "20", "30"}, generic={"30": {"10", "20"}}, hashes={},
    )


def votes(ec):
    return [Evidence(tool, "ec", ec) for tool in ("clean", "deepec")]


def test_broad_or_generic_votes_do_not_independently_identify_a_reaction(index):
    for ec in ("1.1.1.1", "1.1.1.3"):
        rows, unused = decide("g", votes(ec), index)
        assert rows == []
        assert all(u["competing_rhea"] == ["10", "20"] for u in unused)
        exact = Evidence("eggnog", "kegg", "R00001")
        rows, unused = decide("g", votes(ec) + [exact], index)
        assert [(r["rhea"], r["decision"]) for r in rows] == [("10", "accept")]
        assert unused == []


def test_tied_anchors_do_not_each_receive_the_ec_vote(index):
    claims = votes("1.1.1.1") + [Evidence("eggnog", "kegg", k) for k in index.kegg]
    rows, unused = decide("g", claims, index)
    assert len(unused) == 2
    assert len(rows) == 2 and all(r["decision"] == "reject" for r in rows)
    assert decide("g", claims, index) == decide("g", reversed(claims), index)


def test_ambiguous_external_hit_and_repeated_accession_do_not_multiply_votes(index):
    hit = Evidence("plmsearch", "external", "P2", "20")
    rows, unused = decide("g", [hit, hit], index)
    assert rows == [] and unused[0]["competing_rhea"] == ["10", "20"]
    rows, unused = decide("g", [hit, hit, Evidence("plmsearch", "external", "P1")], index)
    assert rows[0]["weight"] == 0.1 and rows[0]["decision"] == "reject"
    assert rows[0]["external_ids"] == ["P1", "P2"]


def test_missing_competitor_cannot_force_winner(index):
    index.approved.remove("20")
    assert not decide("g", votes("1.1.1.1"), index)[0]
    index.approved.remove("10")
    assert decide("g", votes("1.1.1.2"), index)[0][0]["decision"] == "reject"


@pytest.fixture
def run(tmp_path, index):
    (tmp_path / "sample.fasta").write_text(">sp|g1|g1\nMMM\n>g2\nHAG\n>g3\nCCK\n")
    (tmp_path / "sample_homoleft.fasta").write_text(">g1\nMMM\n>g2\nHAG\n")
    (tmp_path / "sample_homoleft_maxsep.csv").write_text("g1,EC:1.1.1.2/0.8\ng2,EC:1.1.1.2/0.7\n")
    deep = tmp_path / "sample_deepec_result"
    deep.mkdir()
    (deep / "DeepECv2_result.txt").write_text("sequence_ID\tEC\ng1\tEC:1.1.1.2\ng2\tNone\n")
    return dict(name="sample", work_dir=tmp_path, resource_root=tmp_path, output_dir=tmp_path / "new",
                disabled=["eggnog", "plmsearch"], catalogue=index)


def test_staging_preserves_protein_and_source_states_no_or_rule(run):
    out = run["output_dir"]
    report = run_direct_function(**run)
    assert report["accepted"] == 1
    proteins = [json.loads(l) for l in (out / "protein_status.jsonl").read_text().splitlines()]
    assert proteins[1]["tools"] == dict(clean="filtered", deepec="no_hit", eggnog="not_run",
                                         plmsearch="not_run")
    assert proteins[2]["tools"] == dict(clean="not_submitted", deepec="not_submitted",
                                         eggnog="not_run", plmsearch="not_run")
    row = json.loads((out / "decisions.jsonl").read_text())
    assert row["gene_id"] == "g1" and row["rhea"] == "10" and row["decision"] == "accept"
    assert "gpr" not in row
    with pytest.raises(FileExistsError):
        run_direct_function(**run)


def test_eggnog_export_scope_is_distinct_from_submission_and_no_hit(run):
    run["disabled"] = []
    pd.DataFrame({"protein": ["g1"], "Rec": ["R00001"]}).to_excel(
        run["work_dir"] / "eggec2sample.xlsx", index=False)
    pd.DataFrame({"Query": ["g3"], "ID": ["P1"], "Rhea_id": ["10"]}).to_excel(
        run["work_dir"] / "sample_rheaid_plmsearch.xlsx", index=False)
    report = run_direct_function(**run)
    assert report["tools"]["eggnog"] == {"evidence": 1, "no_hit": 1, "outside_export_subset": 1}
    proteins = [json.loads(line) for line in (run["output_dir"] / "protein_status.jsonl").read_text().splitlines()]
    assert proteins[1]["tools"]["eggnog"] == "no_hit"
    assert proteins[2]["tools"] == dict(clean="not_submitted", deepec="not_submitted",
                                         eggnog="outside_export_subset", plmsearch="evidence")
    assert proteins[2]["decision"] == "reject"


def test_missing_or_truncated_tools_fail_without_publication(run):
    run["disabled"] = ["plmsearch"]
    with pytest.raises(ValueError, match="eggnog failed"):
        run_direct_function(**run)
    run["disabled"].append("eggnog")
    (run["work_dir"] / "sample_homoleft_maxsep.csv").write_text("g1,EC:1.1.1.2/0.8\n")
    with pytest.raises(ValueError, match="clean failed"):
        run_direct_function(**run)
    assert not run["output_dir"].exists()


def test_unrelated_target_fails(run):
    (run["work_dir"] / "sample_homoleft.fasta").write_text(">g1\nQQQ\n>g2\nHAG\n")
    with pytest.raises(ValueError, match="target FASTA"):
        run_direct_function(**run)


def test_complete_multimapping_retains_master_not_last_directional(tmp_path):
    rdf = tmp_path / "rhea"
    data = tmp_path / "data_available"
    rdf.mkdir()
    data.mkdir()
    (rdf / "rhea.rdf").write_text("""<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#" xmlns:rh="http://rdf.rhea-db.org/">
        <rdf:Description rdf:about="http://rdf.rhea-db.org/10">
        <rdfs:subClassOf rdf:resource="http://rdf.rhea-db.org/Reaction"/>
        <rh:status rdf:resource="http://rdf.rhea-db.org/Approved"/></rdf:Description>
        <rdf:Description rdf:about="http://rdf.rhea-db.org/10">
        <rh:ec rdf:resource="http://purl.uniprot.org/enzyme/1.1.1.1"/>
        </rdf:Description></rdf:RDF>""")
    (rdf / "rhea2uniprot_sprot.tsv").write_text("ID\tRHEA_ID\tMASTER_ID\nP\t11\t10\nP\t22\t20\n")
    (data / "rhea2kegg_reaction.tsv").write_text("ID\tMASTER_ID\nR00001\t10\nR00001\t20\n")
    (data / "general2specific.pkl").write_bytes(pickle.dumps({}))
    cat = Catalogue.load(tmp_path)
    assert cat.external["P"] == cat.kegg["R00001"] == {"10", "20"}
    assert cat.ec["1.1.1.1"] == {"10"} and cat.approved == {"10"}
