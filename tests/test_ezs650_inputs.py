"""R36 prepared and legacy route bundles must agree with their provenance."""

import csv
import json

import pytest

from src.agd_routes import _FIELDS
from src.ec_specificity import content_digest, file_digest
from src.ezs650_inputs import read_audit_inputs, read_inputs


def _bundle(directory, *, empty=False, route_changes=None, orphan=False, duplicate=False,
            member="R", direction=None, prepare=False, request_gene="g"):
    strict = dict(gene_id="g", ec="1.1.1.1", score="0.4", sources="eggnog;plmsearch",
                  route="retrieved", result="retrieved", reaction_id="R", member_id="R",
                  negative="materials_ready", positive="materials_ready", direction_source="none")
    parent = dict(strict, route="same_ec_child", result="non_strict_structure", reaction_id="P",
                  member_id=member, positive="missing_structure")
    strict.update(route_changes or {})
    rows = [] if empty else [strict, parent]
    if duplicate:
        rows.append(strict)
    genes = {} if empty else {"g": "MGT"}
    if orphan:
        genes["n"] = "ABC"
    table = directory / "reaction_routes.tsv"
    with table.open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    seqfile = directory / "route_sequences.json"
    seqfile.write_text(json.dumps(genes))
    ready = dict(status="materials_ready", detail=dict(assay_direction=direction,
                 graphs={"m": "CC"}, ligands=["m"], missing={}))
    missing = dict(status="missing_structure", detail=dict(assay_direction=None,
                   graphs={}, ligands=[], missing={"x": "unknown"}))
    materials = directory / "reaction_materials.jsonl"
    with materials.open("w") as fp:
        for row in rows[:2]:
            record = dict(reaction_id=row["reaction_id"],
                          sides=dict(negative=ready, positive=ready if row is strict else missing))
            fp.write(json.dumps(record) + "\n")
    audit = dict(schema="agd-routes-v1", genes=len(genes), rows=len(rows),
                 materials=0 if empty else 2, passed_gene_ec=int(not empty),
                 by_gene_ec_origin={} if empty else {"retrieved": 1, "same_ec_child": 1},
                 sha256={p.name: file_digest(p) for p in (table, seqfile, materials)})
    if not prepare:
        (directory / "routes_audit.json").write_text(json.dumps(audit))
        return
    mapping = directory / "ec_reaction_mapping.tsv"
    mapping.write_text("g\t1.1.1.1\tR\n")
    inputs = dict(mapping_sha256=file_digest(mapping))
    request = dict(schema="agd-ec-handoff-v1", sequences={request_gene: "MGT"},
                   inputs=inputs, reactions={"R": []},
                   assignments=[dict(gene_id=request_gene, reaction_id="R", ecs=["1.1.1.1"])])
    request["request_sha256"] = content_digest(request)
    report = dict(schema="agd-ec-coverage-report-v1", routes=audit, threshold=0.4, inputs=inputs,
                  gene_reactions=1, request_sha256=request["request_sha256"])
    (directory / "ezs_request.json").write_text(json.dumps(request))
    (directory / "coverage_report.json").write_text(json.dumps(report))


@pytest.mark.parametrize("prepare", [False, True])
def test_verified_input_retains_partial_routes_without_duplicating_member(tmp_path, prepare):
    _bundle(tmp_path, prepare=prepare)
    rows, targets, materials, audit = read_inputs(tmp_path)
    assert [r["route"] for r in rows] == ["retrieved", "same_ec_child"]
    assert targets == {"g": "MGT"}
    assert materials["P"]["positive"]["status"] == "missing_structure"
    assert audit["passed_gene_ec"] == 1
    if prepare:
        assert audit["handoff_inputs"]["mapping_sha256"] == file_digest(tmp_path / "ec_reaction_mapping.tsv")
        assert audit["request_sha256"] == json.loads((tmp_path / "ezs_request.json").read_text())["request_sha256"]
    else:
        assert "request_sha256" not in audit
    (tmp_path / "route_sequences.json").write_text('{"g":"XXX"}')
    with pytest.raises(ValueError, match="digest mismatch"):
        read_inputs(tmp_path)


def test_nothing_to_score_is_not_a_broken_bundle(tmp_path):
    _bundle(tmp_path, empty=True)
    assert read_inputs(tmp_path)[:3] == ([], {}, {})
    (tmp_path / "reaction_materials.jsonl").unlink()
    with pytest.raises(FileNotFoundError):
        read_inputs(tmp_path)


def test_standalone_scoped_route_requires_activity_ledger(tmp_path):
    _bundle(tmp_path, route_changes={"basis": "sequence_match:single_protein_ec"})
    with pytest.raises(ValueError, match="activity evidence"):
        read_inputs(tmp_path)
    with pytest.raises(ValueError, match="activity evidence"):
        read_audit_inputs(tmp_path)


@pytest.mark.parametrize("mode", ["sequence_match", "reference_transfer"])
def test_archived_routes_are_readable_only_by_explicit_audit(tmp_path, mode):
    _bundle(tmp_path, route_changes={"basis": mode + ":activity_ec"})
    ledger = tmp_path / "activity_evidence.tsv"
    ledger.write_text("gene_id\tec\treaction_id\tmode\tlookup_basis\tresult\n"
                      f"g\t1.1.1.1\tR\t{mode}\tactivity_ec\tretrieved\n")
    path = tmp_path / "routes_audit.json"
    audit = json.loads(path.read_text())
    audit["sha256"][ledger.name] = file_digest(ledger)
    path.write_text(json.dumps(audit))
    with pytest.raises(ValueError, match="offline audit"):
        read_inputs(tmp_path)
    assert read_audit_inputs(tmp_path)[-1] == audit
    ledger.write_text("changed")
    with pytest.raises(ValueError, match="digest mismatch"):
        read_audit_inputs(tmp_path)
    ledger.unlink()
    with pytest.raises(ValueError, match="offline audit"):
        read_inputs(tmp_path)


def test_even_zero_legacy_additions_require_repreparation(tmp_path):
    _bundle(tmp_path, prepare=True)
    ledger = tmp_path / "activity_evidence.tsv"
    ledger.write_text("gene_id\tec\treaction_id\n")
    request_path = tmp_path / "ezs_request.json"
    coverage_path = tmp_path / "coverage_report.json"
    request = json.loads(request_path.read_text())
    coverage = json.loads(coverage_path.read_text())
    del request["request_sha256"]
    request["inputs"]["activity"] = {"evidence_sha256": file_digest(ledger)}
    coverage["inputs"] = request["inputs"]
    coverage["request_sha256"] = request["request_sha256"] = content_digest(request)
    request_path.write_text(json.dumps(request))
    coverage_path.write_text(json.dumps(coverage))
    assert read_audit_inputs(tmp_path)[-1]["handoff_inputs"] == request["inputs"]
    with pytest.raises(ValueError, match="offline audit"):
        read_inputs(tmp_path)
    ledger.unlink()
    with pytest.raises(ValueError, match="offline audit"):
        read_inputs(tmp_path)
    with pytest.raises(FileNotFoundError):
        read_audit_inputs(tmp_path)


@pytest.mark.parametrize("bad", [
    {"route_changes": {"score": "nan"}}, {"route_changes": {"score": "0.3"}},
    {"route_changes": {"sources": "clean;clean"}}, {"route_changes": {"sources": "clean"}},
    {"route_changes": {"sources": "unknown;plmsearch"}},
    {"route_changes": {"direction_source": "guessed"}}, {"direction": "negative"},
    {"route_changes": {"negative": "missing_structure"}}, {"orphan": True},
    {"member": "unrelated"}, {"duplicate": True}, {"route_changes": {"ec": "1.2.3.4"}},
    {"prepare": True, "request_gene": "different"},
])
def test_rehashed_but_inconsistent_input_is_rejected(tmp_path, bad):
    _bundle(tmp_path, **bad)
    with pytest.raises(ValueError):
        read_inputs(tmp_path)


def test_changed_strict_request_is_not_ignored(tmp_path):
    _bundle(tmp_path, prepare=True)
    p = tmp_path / "ezs_request.json"
    request = json.loads(p.read_text())
    request["sequences"]["g"] = "MGA"
    p.write_text(json.dumps(request))
    with pytest.raises(ValueError, match="digest mismatch"):
        read_inputs(tmp_path)


def test_broken_coverage_must_not_fall_back_to_standalone(tmp_path):
    _bundle(tmp_path)
    (tmp_path / "coverage_report.json").write_text("null")
    with pytest.raises(ValueError, match="Malformed R36"):
        read_inputs(tmp_path)
