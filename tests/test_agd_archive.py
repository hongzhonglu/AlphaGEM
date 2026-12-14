"""Exercise the archive bridge with a renamed and reversed synthetic equation."""

from contextlib import closing
import json
import sqlite3
from types import SimpleNamespace

import cobra
from cobra.io import model_to_dict
import pytest

from src import agd_archive
from src.agd_reaction_database import AGDReactionDatabase
from src.plmsearch_pipeline import file_sha256


def _annotation(key, **refs):
    return json.dumps(dict(canonical_id=key, original_ids=[key], original_names=[key],
                           cross_references=refs, source_databases=[], merged_source_databases=[],
                           representative_legacy_id=key, source_members={key: dict(cross_references=refs)}))


@pytest.fixture
def case(tmp_path, monkeypatch):
    monkeypatch.setattr(cobra.Configuration(), "solver", "glpk")
    path = tmp_path / "archive.sqlite"
    with closing(sqlite3.connect(path)) as db:
        db.executescript("""
            PRAGMA user_version=2;
            CREATE TABLE reaction(id, name, role_count, lower_bound, upper_bound, annotations);
            CREATE TABLE metabolite(id, name, formula, charge, annotations);
            CREATE TABLE reaction_term(reaction_id, slot, metabolite_id, role, coefficient);
            CREATE TABLE reference_metabolite(model, source_id, metabolite_id, level);
            CREATE TABLE reference_reaction(model, source_id, reaction_id, level);
            INSERT INTO reference_reaction VALUES ('fixture','native','AGDr_1','signed_current_graph_and_site');
            INSERT INTO reaction_term VALUES ('AGDr_1',0,'AGDm_1',0,'2'),('AGDr_1',1,'AGDm_2',0,'-2');
        """)
        db.execute("INSERT INTO reaction VALUES ('AGDr_1','test',1,-5,5,?)", (_annotation("AGDr_1"),))
        template = cobra.Model("fixture")
        native = cobra.Reaction("native", lower_bound=0, upper_bound=6)
        native.annotation["rhea"] = "11111"
        for i, smiles in enumerate(("CCO", "COC"), 1):
            mid = f"AGDm_{i}"
            alias = f"CHEBI:{i}"
            db.execute("INSERT INTO metabolite VALUES (?,?,'C2H6O',0,?)",
                       (mid, mid, _annotation(mid, chebi=alias, smiles=smiles)))
            node = cobra.Metabolite(f"n{i}", formula="C2H6O", compartment="c", charge=0)
            node.annotation["chebi"] = alias
            native.add_metabolites({node: -1 if i == 1 else 1})
        db.commit()
    template.add_reactions([native])
    target = template.copy()
    target.remove_reactions(["native"], remove_orphans=False)
    legacy = template.copy()
    for i, node in enumerate(legacy.metabolites, 1):
        node.id = f"chebi{i}_c"
    old = legacy.reactions.native
    old.id = "rhea_11111_c"
    old.annotation["from"] = "NonHomo"
    old.gene_reaction_rule = "a and b"
    data = model_to_dict(legacy)
    archive = {key: {row["id"]: row for row in data[key]} for key in ("metabolites", "reactions")}
    archive["rows"] = [dict(index=0, rhea="11111", original_id=old.id, legacy="added",
                            legacy_source="reference", proposed_rule="a and b")]
    source = dict(status="resolved", equation_check="verified", reaction_id="AGDr_1",
                  scale_agd_vs_source="-2",
                  source_terms=[dict(chebi=str(i), coefficient=str(2 * i - 3), metabolite_id=f"AGDm_{i}")
                                for i in (1, 2)])
    monkeypatch.setattr(agd_archive, "resolve_rhea", lambda *args, **kwargs: source)
    with AGDReactionDatabase(path) as database:
        yield SimpleNamespace(model=target, template=template, archive=archive, db=database, path=path,
                              old=archive["reactions"][old.id], source=source, targets={"a", "b"})


def _bridge(case):
    return agd_archive._template_interval(case.db, case.old, case.archive["metabolites"], case.source,
                                          case.template, "fixture")


def _run(case):
    return agd_archive.migrate_archive(
        case.model, case.db, case.archive, reference=SimpleNamespace(namespace="fixture"),
        template=case.template, target_genes=case.targets, root=case.path.parent,
    )


def test_transfer_signed_column_with_original_target_rule(case):
    before = model_to_dict(case.model), model_to_dict(case.template)
    changed, (row,) = _run(case)
    assert row["status"] == "migrated"
    assert row["scoped_aliases"] == {"native_equation": "native",
                                     "participants": {"chebi1_c": "n1", "chebi2_c": "n2"}}
    added = changed.reactions.get_by_id(row["model_id"])
    assert {m.id: n for m, n in added.metabolites.items()} == {"n1": 2, "n2": -2}
    assert added.bounds == (-3, 0) and added.gene_reaction_rule == "a and b"
    assert before == (model_to_dict(case.model), model_to_dict(case.template))


@pytest.mark.parametrize("change", ["weak_link", "duplicate"])
def test_bridge_requires_one_signed_native_link(case, change):
    with closing(sqlite3.connect(case.path)) as db:
        if change == "weak_link":
            db.execute("UPDATE reference_reaction SET level='previous_accepted_reference_link'")
        else:
            duplicate = case.template.reactions.native.copy()
            duplicate.id = "second"
            case.template.add_reactions([duplicate])
            db.execute("INSERT INTO reference_reaction VALUES "
                       "('fixture','second','AGDr_1','signed_current_graph_and_site')")
        db.commit()
    assert _bridge(case) is None


@pytest.mark.parametrize("change", ["participant", "site", "graph", "coefficient", "bounds", "source", "objective"])
def test_archive_conflicts_cannot_be_overridden_by_signed_link(case, change):
    node = case.archive["metabolites"]["chebi1_c"]
    if change == "participant":
        node["annotation"]["chebi"] = "CHEBI:2"
    elif change == "site":
        node["compartment"] = "m"
    elif change == "graph":
        node["annotation"]["smiles"] = "COC"
    elif change == "coefficient":
        case.old["metabolites"]["chebi1_c"] = -2
    elif change == "bounds":
        case.old["upper_bound"] = 7
    elif change == "source":
        case.old["annotation"].pop("from")
    else:
        case.old["objective_coefficient"] = 1
    before = model_to_dict(case.model)
    unchanged, (row,) = _run(case)
    assert row["status"] == "rejected" and row["reason"]
    assert model_to_dict(unchanged) == model_to_dict(case.model) == before


@pytest.mark.parametrize("change, error", [
    ("rule", "Archived rule mismatch"),
    ("target", "non_target_or_missing_gene"),
    ("unverified", "Missing verified Rhea equation"),
])
def test_reject_changed_proposal_foreign_target_or_unchecked_source(case, change, error):
    if change == "rule":
        case.archive["rows"][0]["proposed_rule"] = "a or b"
    elif change == "target":
        case.targets.remove("b")
    else:
        case.source["equation_check"] = "not_checked"
    before = model_to_dict(case.model)
    with pytest.raises(ValueError, match=error):
        _run(case)
    assert model_to_dict(case.model) == before


@pytest.mark.parametrize("archived, native, limit, status, reason", [
    ("a and b", "b and a", 6, "reuse", "preserved_native_instance"),
    ("", "", 6, "reuse", "preserved_native_instance"),
    ("a or b", "a and b", 6, "rejected", "existing_gpr_protected"),
    ("a and b", "a and b", 4, "rejected", "existing_interval_differs"),
])
def test_existing_rule_and_limits_come_from_model_not_proposal(case, archived, native, limit, status, reason):
    case.model = case.template.copy()
    case.model.reactions.native.gene_reaction_rule = native
    case.archive["rows"][0].update(legacy="already_present", legacy_source=None, proposed_rule="a")
    case.old["annotation"].pop("from")
    case.old.update(gene_reaction_rule=archived, upper_bound=limit)
    before = model_to_dict(case.model)
    changed, (row,) = _run(case)
    assert (row["status"], row["reason"]) == (status, reason)
    assert row["retained_rule"] == native and row["retained_bounds"] == [0, 6]
    assert model_to_dict(changed) == model_to_dict(case.model) == before


def test_archive_must_belong_to_same_target(tmp_path):
    path = tmp_path / "example"
    path.mkdir()
    manifest = path / "plmsearch_parameters.json"
    manifest.write_text("{}")
    target = path / "example.fasta"
    target.write_text(">a\nAA\n")
    draft = dict(name=path.name, targets_requiring_reannotation=[], manifest_sha256=file_sha256(manifest),
                 target_sha256=file_sha256(target))
    target.write_text(">a\nAB\n")
    with pytest.raises(ValueError, match="does not belong"):
        agd_archive.load_archive(path, "unused", draft)
