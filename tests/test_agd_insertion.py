"""AGD writer regression tests using a small private, synthetic SQLite snapshot."""

import json
import sqlite3
import sys

import cobra
from cobra.io import model_to_dict
import pytest

from src.agd_insertion import apply_batch, _verify_migration_draft
from src.agd_reaction_database import AGDReactionDatabase, _metabolite_prototype, _possible_overlap


RID = "AGDr_001"
DECISION = dict(reaction_id=RID, role_to_site={"0": "c"}, complete=True, gpr="g1 and g2",
                bounds=[0, 3], evidence_id="test/verified-catalyst")
GENES = {"g1", "g2", "g3"}


def _annotations(mid):
    return dict(canonical_id=mid, original_ids=[mid], original_names=[mid],
                cross_references={}, source_databases=[], merged_source_databases=[],
                representative_legacy_id=mid, source_members={mid: dict(cross_references={})})


@pytest.fixture
def db(tmp_path):
    path = tmp_path / "db.sqlite"
    sql = sqlite3.connect(path)
    sql.executescript("""
        PRAGMA user_version=2;
        CREATE TABLE reaction(id TEXT, name TEXT, role_count INT, lower_bound REAL,
                              upper_bound REAL, annotations TEXT);
        CREATE TABLE metabolite(id TEXT, name TEXT, formula TEXT, charge REAL, annotations TEXT);
        CREATE TABLE reaction_term(reaction_id TEXT, slot INT, metabolite_id TEXT, role INT, coefficient TEXT);
        CREATE TABLE reference_metabolite(model,source_id,metabolite_id,level);
        CREATE TABLE reference_reaction(model,source_id,reaction_id,level);
        INSERT INTO reference_reaction VALUES ('test','prior','other','previous_accepted_reference_link');
    """)
    for index, mid in enumerate(("AGDm_001", "AGDm_002")):
        sql.execute("INSERT INTO metabolite VALUES (?, ?, 'C2H6O', 0, ?)",
                    (mid, mid, json.dumps(_annotations(mid))))
        sql.execute("INSERT INTO reaction_term VALUES (?, ?, ?, 0, ?)",
                    (RID, index, mid, str(2 * index - 1)))
    sql.execute("INSERT INTO reaction VALUES (?, 'isomer', 1, -5, 5, ?)",
                (RID, json.dumps(_annotations(RID))))
    sql.execute("INSERT INTO reaction VALUES ('AGDr_002', 'generic', 1, -5, 5, ?)",
                (json.dumps(dict(_annotations("AGDr_002"), annotation_only=True)),))
    sql.commit()
    sql.close()
    with AGDReactionDatabase(path) as opened:
        yield opened


@pytest.fixture
def model(monkeypatch):
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    model = cobra.Model("test")
    a = cobra.Metabolite("AGDm_001_c", formula="C2H6O", charge=0, compartment="c")
    rxn = cobra.Reaction("prior", lower_bound=-1, upper_bound=1)
    rxn.add_metabolites({a: -1})
    model.add_reactions([rxn])
    model.objective = rxn
    return model


def test_insert_roundtrip_repeat_and_protect(model, db, tmp_path):
    original = model_to_dict(model)
    first, report = apply_batch(model, db, [DECISION], target_genes=GENES)
    assert model_to_dict(model) == original
    assert report[0]["status"] == "add"
    path = str(tmp_path / "model.json")
    cobra.io.save_json_model(first, path)
    loaded = cobra.io.load_json_model(path)
    inserted = loaded.reactions.get_by_id("AGDr_001_c")
    assert inserted.bounds == (0, 3) and inserted.gene_reaction_rule == "g1 and g2"
    assert loaded.reactions.prior.objective_coefficient == 1
    second, repeat = apply_batch(loaded, db, [DECISION], target_genes=GENES)
    assert repeat[0]["status"] == "reuse"
    assert model_to_dict(second) == model_to_dict(first)
    third, reject = apply_batch(second, db, [dict(DECISION, gpr="g1")], target_genes=GENES)
    assert reject[0]["reason"] == "existing_gpr_protected"
    assert model_to_dict(third) == model_to_dict(first)


@pytest.mark.parametrize("fields,reason", [
    ({"reaction_id": "AGDr_002"}, "reaction_is_for_annotation_only"),
    ({"role_to_site": {"0": "x"}}, "invalid_model_site_or_role"),
    ({"bounds": [0, 6]}, "incompatible_model_bounds"),
    ({"gpr": "template_gene"}, "non_target_or_missing_gene"),
    ({"complete": False}, "incomplete_catalytic_evidence"),
    ({"bounds": None}, "missing_model_bounds"),
    ({"evidence_id": ""}, "missing_evidence_id"),
])
def test_no_unjustified_additions(model, db, fields, reason):
    same, audit = apply_batch(model, db, [dict(DECISION, **fields)], target_genes=GENES)
    assert audit[0]["status"] == "conflict" and audit[0]["reason"] == reason
    assert model_to_dict(same) == model_to_dict(model)


def test_rollback_on_conflict(model, db):
    result, report = apply_batch(model, db, [DECISION, dict(DECISION, gpr="g3")], target_genes=GENES)
    assert [r["status"] for r in report] == ["rolled_back", "conflict"]
    assert model_to_dict(result) == model_to_dict(model)


@pytest.mark.parametrize("other", [("g3", RID), ("g2", "AGDr_002")])
def test_ez_support_requires_exact_gene_reaction_pairs(model, db, other):
    same, audit = apply_batch(model, db, [DECISION], target_genes=GENES, ez_support={("g1", RID), other})
    assert audit[0]["status"] == "conflict" and audit[0]["reason"] == "missing_ezspecificity_support"
    assert model_to_dict(same) == model_to_dict(model)


def test_ez_subset_must_cover_each_alternative_without_rewriting_the_rule(model, db):
    decision = dict(DECISION, gpr="(g1 and g2) or g3", ez_genes=["g1"])
    support = {("g1", RID), ("g3", RID)}
    same, audit = apply_batch(model, db, [decision], target_genes=GENES, ez_support=support)
    assert audit[0]["reason"] == "uncovered_gpr_alternative"
    assert model_to_dict(same) == model_to_dict(model)

    covered = dict(decision, ez_genes=["g1", "g3"])
    inserted, audit = apply_batch(model, db, [covered], target_genes=GENES, ez_support=support)
    assert audit[0]["status"] == "add" and audit[0]["ez_genes"] == ["g1", "g3"]
    assert inserted.reactions.get_by_id("AGDr_001_c").gene_reaction_rule == decision["gpr"]


def test_ez_support_neither_removes_nor_extends_existing_gpr(model, db):
    existing, _ = apply_batch(model, db, [DECISION], target_genes=GENES)
    before = model_to_dict(existing)
    same, audit = apply_batch(existing, db, [DECISION], target_genes=GENES, ez_support=set())
    assert audit[0]["status"] == "reuse" and model_to_dict(same) == before
    extended = dict(DECISION, gpr="(g1 and g2) or g3")
    same, audit = apply_batch(existing, db, [extended], target_genes=GENES,
                              ez_support={(gene, RID) for gene in GENES})
    assert audit[0]["reason"] == "existing_gpr_protected" and model_to_dict(same) == before


def test_ez_cli_uses_final_votes_not_raw_scores(model, db, tmp_path, monkeypatch):
    """Exercise CLI routing, new approvals, rejected votes and atomic export."""
    import AlphaGEM
    from src import agd_ez_stage as stage, agd_insertion as writer
    from src.agd_references import AGDReference

    work = tmp_path / "test"
    work.mkdir()
    fasta = work / "test.fasta"
    fasta.write_text(">sp|g1|g1\nMNA\n")
    decisions = tmp_path / "resolved.json"
    decisions.write_text(json.dumps([dict(DECISION, gpr="g1")]))
    target, template = tmp_path / "draft.json", tmp_path / "ref.xml"
    cobra.io.save_json_model(model, str(target))
    cobra.io.write_sbml_model(model, str(template))
    database = tmp_path / "db.sqlite"
    ref = AGDReference("test", "test", template, writer._digest(template), database, writer._digest(database))
    (tmp_path / "audit.json").write_text(json.dumps(dict(
        status="committed", model_sha256=writer._digest(target), reference_model=ref.namespace,
        input_sha256=dict(template=ref.sha256, db=ref.db_sha256, target_fasta=writer._digest(fasta)))))
    monkeypatch.setattr(writer, "load_reference", lambda *args: ref)
    monkeypatch.setattr(writer, "select_solver", lambda *args: None)

    def score(args, directory, master, output, *, target_digest):
        assert directory == work and master == database and target_digest == writer._digest(fasta)
        assert args.specificity_threshold == 0.44
        output.mkdir()
        if args.ez_features:
            return {"status": "blocked", "error": "no features"}
        vote = "support" if 0.4 >= args.ensemble_threshold else "reject"
        (output / "evidence.json").write_text(json.dumps([
            dict(gene_id="g1", reaction_id=RID, score=0.4, status=vote)]))
        return {"status": "scored", "threshold": args.specificity_threshold}

    monkeypatch.setattr(stage, "score_workdir", score)
    base = ["AlphaGEM.py", "--annotation-backend", "agd", "--ez-stage", "--db", str(database),
            "--decisions", str(decisions), "--model", str(target), "--reference-model", "test",
            "--index", "ec.sqlite", "--work-dir", str(work)]
    for code, extra in [(0, []), (1, ["--ensemble-threshold", "0.5"]), (2, ["--ez-features", "absent"])]:
        out = tmp_path / str(code)
        monkeypatch.setattr(sys, "argv", base + ["--output-dir", str(out)] + extra)
        with pytest.raises(SystemExit) as result:
            AlphaGEM.main()
        assert result.value.code == code
        assert (out / "model.json").exists() == (code == 0)
        assert (out / "audit.json").exists() == (code != 2)
    accepted = json.loads((tmp_path / "0/audit.json").read_text())
    assert accepted["rows"][0]["ez_genes"] == ["g1"]
    rejected = json.loads((tmp_path / "1/audit.json").read_text())
    assert rejected["rows"][0]["reason"] == "missing_ezspecificity_support"


def test_unresolved_duplicate_is_not_added(model, db):
    unknown = cobra.Reaction("unknown")
    unknown.add_metabolites({model.metabolites[0]: -1,
                             cobra.Metabolite("other", formula="C2H6O", charge=0, compartment="c"): 1})
    model.add_reactions([unknown])
    result, report = apply_batch(model, db, [DECISION], target_genes=GENES)
    assert report[0]["reason"] == "unresolved_equation_overlap:unknown"
    assert len(result.reactions) == len(model.reactions)


def test_preflight_and_writer_agree_for_disconnected_aliases(model, db):
    # Matching formulae at this site, but no verified links to the AGD nodes.
    model.metabolites[0].id = "old_a"
    original = model_to_dict(model)
    lonely = db.prepare_for_model(RID, model, {0: "c"})
    assert lonely.status == "conflict" and lonely.reason == "no_existing_model_connection"
    assert model_to_dict(model) == original
    old = cobra.Reaction("rhea_12345_c")
    old.add_metabolites({model.metabolites[0]: -1,
                         cobra.Metabolite("old_b", formula="C2H6O", charge=0, compartment="c"): 1})
    model.add_reactions([old])
    original = model_to_dict(model)
    preflight = db.prepare_for_model(RID, model, {0: "c"})
    checked, report = apply_batch(model, db, [DECISION], target_genes=GENES)
    assert preflight.status == report[0]["status"] == "conflict"
    assert preflight.reason == report[0]["reason"] == "unresolved_equation_overlap:rhea_12345_c"
    assert preflight.existing_ids == (old.id,)
    assert model_to_dict(model) == model_to_dict(checked) == original


def test_scaled_and_reverse_bounds_remain_protected(model, db):
    existing, _ = apply_batch(model, db, [DECISION], target_genes=GENES)
    col = existing.reactions.get_by_id("AGDr_001_c")
    col *= -2
    col.bounds = (-1, 0)
    # The existing negative unit flux transports two units of the AGD equation.
    _, audit = apply_batch(existing, db, [dict(DECISION, bounds=[0, 2])], target_genes=GENES)
    assert audit[0]["status"] == "reuse" and audit[0]["retained_bounds"] == [-1, 0]
    unchanged, audit = apply_batch(existing, db, [DECISION], target_genes=GENES)
    assert audit[0]["reason"] == "requested_bounds_widen_existing"
    assert model_to_dict(unchanged) == model_to_dict(existing)


def test_target_genes_do_not_default_to_inherited_model_ids(model, db):
    model.reactions.prior.gene_reaction_rule = "g1 and g2"
    _, report = apply_batch(model, db, [DECISION])
    assert report[0]["reason"] == "target_gene_index_required"


@pytest.mark.parametrize("orientation", [1, -1])
def test_presence_query_protects_native_irreversibility(model, db, monkeypatch, orientation):
    existing, _ = apply_batch(model, db, [DECISION], target_genes=GENES)
    rid = "AGDr_001_c"
    current = existing.reactions.get_by_id(rid)
    current *= orientation
    current.bounds = (0, 3)
    template = existing.copy()
    monkeypatch.setattr(db, "_linked_reactions",
                        lambda name, key, model: [model.reactions.get_by_id(rid)])
    before = model_to_dict(existing)
    def check(**kw):
        return db.prepare_for_model(RID, existing, {0: "c"}, reference_template=template, **kw)

    assert check().status == "reuse"
    assert check(bounds=[-1, 1]).status == "conflict"
    assert model_to_dict(existing) == before
    current.bounds = (0, 1)
    assert check().status == "conflict"
    current.bounds = template.reactions.get_by_id(rid).bounds = (0, 0)
    assert check().status == "conflict"


def test_sqlite_charge_survives_sbml_export(model, db, tmp_path):
    data = dict(db.get_metabolite("AGDm_002"), charge=-1.0, formula="C2H5O")
    node = _metabolite_prototype(data, "c")
    model.reactions.prior.add_metabolites({node: 1})
    path = str(tmp_path / "model.xml")
    cobra.io.write_sbml_model(model, path)
    restored = cobra.io.read_sbml_model(path)
    assert restored.metabolites.get_by_id(node.id).charge == -1
    with pytest.raises(ValueError, match="Nonintegral"):
        _metabolite_prototype(dict(data, charge=0.5), "c")


@pytest.mark.parametrize("other_formula,other_smiles,expected", [
    ("C2H6O", "COC", None),
    ("C2H6O", None, "alternative"),
    ("H2O", "O", None),
    ("C2H6O", "CCO", "alternative"),
])
def test_overlap_requires_more_than_a_shared_ion(model, other_formula, other_smiles, expected):
    shared = cobra.Metabolite("ion", formula="H", charge=1, compartment="c")
    left = model.metabolites[0]
    left.annotation["smiles"] = "CCO"
    right = cobra.Metabolite("other", formula=other_formula, charge=0, compartment="c")
    if other_smiles:
        right.annotation["smiles"] = other_smiles
    existing, probe = cobra.Reaction("alternative"), cobra.Reaction("probe")
    existing.add_metabolites({right: -1, shared: 1})
    model.add_reactions([existing])
    probe.add_metabolites({left: -1, shared: 1})
    assert _possible_overlap(probe, model) == expected


def test_migration_draft_must_be_bound_to_target_and_original_objective(model):
    model.reactions.prior.gene_reaction_rule = "g1"
    draft = dict(name=model.id, reactions=1, metabolites=1, genes=1,
                 objective={"prior": 1}, objective_direction="max")
    _verify_migration_draft(model, draft, GENES)
    with pytest.raises(ValueError, match="unmodified native draft"):
        _verify_migration_draft(model, draft, {"foreign"})
    model.objective_direction = "min"
    with pytest.raises(ValueError, match="unmodified native draft"):
        _verify_migration_draft(model, draft, GENES)
