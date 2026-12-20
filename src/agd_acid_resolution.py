"""R22: register independently checked phosphate ions with separate EC scope."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_evidence_replay import _statistics
from .agd_formula_trace import _check
from .agd_position_regression import regression
from .agd_union_interface import _ACID, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


_BASE = "outputs/agd-broad-audit-20261221/AGD-v2.7-R21"
_PIN = "81120e52282f3830a679d08715be0ba6ce74d1a05960abd338f701c9656e74f8"


def _validate(db, base, *, extend=False, clauses=False):
    extra = {}
    if clauses:
        extra = dict(append=("acid_scope", "acid_label"),
                     archives={"acid_gap": "clause_prior_gap", "acid_outcome": "clause_prior_outcome"})
    elif extend:
        extra = dict(append=("acid_compound", "acid_term", "acid_equation", "acid_side",
                             "acid_added", "acid_gap", "acid_scope", "acid_label"),
                     archives={"acid_original": "primary_prior_original", "acid_outcome": "primary_prior_outcome"})
    n = check_previous_tables(db, base, **extra)
    for view in ("replay_active_instance", "replay_equation", "annotation_lookup"):
        exception = (" WHERE id NOT IN (SELECT equation_id FROM clause_grant)"
                     if clauses and view == "replay_equation" else "")
        if extend and db.execute(f"SELECT * FROM previous.{view}{exception} EXCEPT "
                                 f"SELECT * FROM main.{view} LIMIT 1").fetchone():
            raise ValueError("Lost previous projection: " + view)
        old, saved = ("previous.acid_prior_" if extend else "previous.") + view, "main.acid_prior_" + view
        for left, right in ((old, saved), (saved, old)):
            if db.execute(f"SELECT * FROM {left} EXCEPT SELECT * FROM {right} LIMIT 1").fetchone():
                raise ValueError("R21 projection not preserved: " + view)
    for query in (
        """SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM previous.annotation_lookup
           EXCEPT SELECT ec,equation_id,name,partition,kind,ez_ready,flux_id,terms,evidence,
                   inherited_only,unverified_only,scope_conflict FROM main.annotation_lookup""",
        """SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           EXCEPT SELECT equation_id,ec,ez_ready FROM previous.annotation_lookup
           EXCEPT SELECT equation_id,ec,ready FROM acid_label""",
        """SELECT equation_id,ec,ready FROM acid_label
           EXCEPT SELECT equation_id,ec,ez_ready FROM main.annotation_lookup
           WHERE strict_structure AND NOT scope_conflict AND NOT unverified_only""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id,chemical_key FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT id,chemical_key FROM main.replay_equation WHERE strict_structure""",
        """SELECT id FROM main.replay_equation WHERE strict_structure
           EXCEPT SELECT id FROM previous.replay_equation WHERE strict_structure
           EXCEPT SELECT id FROM acid_equation""",
        """SELECT id,name,kind,partition,terms,flux_id FROM previous.replay_equation
           EXCEPT SELECT id,name,kind,partition,terms,flux_id FROM main.replay_equation""",
        """SELECT id FROM acid_outcome LEFT JOIN
           (SELECT parent,count(DISTINCT child) AS n FROM main.replay_active_instance GROUP BY parent)
           ON id=parent WHERE children!=coalesce(n,0)""",
        """SELECT a.parent FROM acid_added a JOIN acid_outcome p ON p.id=a.parent
           JOIN acid_outcome c ON c.id=a.child
           WHERE p.partition!=c.partition OR p.strict_structure OR NOT c.strict_structure""",
        """SELECT id FROM acid_equation INTERSECT SELECT id FROM main.acid_prior_replay_equation""",
        """SELECT id FROM acid_compound INTERSECT SELECT id FROM previous.finite_compound""",
        """SELECT id FROM acid_equation EXCEPT SELECT equation_id FROM acid_gap""",
        """SELECT id FROM acid_equation EXCEPT SELECT child FROM acid_added""",
        """SELECT parent FROM acid_original WHERE decision IN ('registered','verified_normalization')
           EXCEPT SELECT parent FROM acid_added""",
        """SELECT parent FROM acid_added EXCEPT SELECT parent FROM acid_original
           WHERE decision IN ('registered','verified_normalization')""",
        """SELECT parent,child FROM acid_added EXCEPT SELECT parent,child FROM acid_origin""",
        """SELECT a.parent FROM acid_added a JOIN main.replay_equation e ON a.child=e.id
           WHERE e.chemical_key!=json_extract(a.proof,'$.chemical_key') OR e.flux_id IS NOT NULL""",
        """SELECT mid FROM acid_term EXCEPT SELECT id FROM acid_active_compound""",
        """SELECT equation_id,ec FROM acid_label EXCEPT SELECT equation_id,ec FROM acid_scope
           WHERE decision='registered'""",
        """SELECT equation_id FROM acid_active_side GROUP BY 1
           HAVING count(*)!=2 OR count(DISTINCT side)!=2""",
        """SELECT id FROM acid_outcome EXCEPT SELECT equation_id FROM acid_active_side""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure GROUP BY 1 HAVING count(*)!=1""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R22 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage, *, current_scope=False):
    stats = _statistics(db, stage, position=True, expected_parents=(16708, 5299 if current_scope else 5301),
                        current_scope=current_scope)
    _table(db, stage / "structure_variants.csv", "SELECT * FROM acid_drawing ORDER BY id")
    _table(db, stage / "structure_addresses.csv", """
        SELECT 'R11:'||o.parent||'@'||o.ordinal AS address,o.*,b.ec AS parent_ec_only
        FROM acid_origin o JOIN acid_outcome b ON b.id=o.parent
        ORDER BY o.parent,length(o.ordinal),o.ordinal""")
    for name in ("added", "gap", "scope", "label", "outcome", "original", "equation",
                 "term", "compound", "side", "active_side"):
        order = "1,2,3" if name == "scope" else "1,2"
        _table(db, stage / (name + ".csv"), f"SELECT * FROM acid_{name} ORDER BY {order}")
    _table(db, stage / "without_ec.csv", "SELECT * FROM acid_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM acid_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,p.name,p.ec AS parent_ec,a.child,c.ec AS child_ec,c.handoff,
               json_extract(a.proof,'$.evidence_basis') AS basis,a.substitutions,a.proof
        FROM acid_added a JOIN acid_outcome p ON p.id=a.parent JOIN acid_outcome c ON c.id=a.child
        ORDER BY 1,4""")
    return stats


def copy_archives(base, stage, hashes):
    for name, sha in hashes.items():
        if name.startswith(("open_pool/", "routing/")) or name in (
                "drawing.csv", "record.csv", "factor.csv", "space.csv", "address.csv",
                "origin.csv", "form.csv", "locant.csv", "withheld.csv",
                "digits.jsonl", "digit.csv", "domain.csv", "inverse.csv", "inverse_match.csv",
                "broad_domain.csv", "broad_inverse.csv", "broad_digit.csv", "match.csv"):
            (stage / name).parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(_check(base / name, sha), stage / name)
            _check(stage / name, sha)


def publish(root, output, *, base_dir, pin, release, previous, version, supplement=None, clauses=None):
    from . import agd_acid_originals, agd_acid_register, agd_acid_scope, agd_acid_overlay
    from .agd_union_export import export

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / base_dir
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(exist_ok=True, parents=True)
    prior = json.loads(_check(base / "summary.json", pin).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=release, previous_master=hashes[_MASTER], previous_manifest=pin,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            extend = supplement is not None or clauses is not None
            if clauses:
                report["scope"] = clauses.audit(root, db)
            elif supplement:
                report["primary"] = supplement.audit(root, db)
            else:
                report["originals"] = agd_acid_originals.audit(root, db)
            if not clauses:
                report["registered"] = agd_acid_register.register(db, extend=extend)
                report["scope"] = agd_acid_scope.audit(root, db, extend=extend)
            report["outcomes"] = agd_acid_overlay.overlay(db, extend=extend)
            n, origins, verified = db.execute("""SELECT count(*),sum(origins),sum(verified>0)
                FROM acid_drawing""").fetchone()
            report["catalogue"] = dict(prior["catalogue"], distinct_drawings=n, verified_drawings=verified)
            if origins != report["catalogue"]["addresses"] - report["catalogue"]["unassigned"]:
                raise ValueError("Lost structure addresses")
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base, extend=extend, clauses=bool(clauses))
            if clauses:
                report["delta"] = clauses.validate_export(db, stage)
                if (report["delta"]["grants"] != report["outcomes"]["added_pairs"]
                        or report["delta"]["handoffs"] != report["outcomes"]["new_handoffs"]):
                    raise ValueError("Inconsistent EC gains")
            elif supplement:
                report["delta"] = supplement.validate_export(db, stage)
                if (report["delta"]["added"] != report["outcomes"]["recovered_parents"]
                        or report["delta"]["added"] != report["primary"]["reviews"].get("complete", 0)
                        or report["delta"]["equation"] != report["registered"]["new_equations"]
                        or report["delta"]["compound"] != report["registered"]["new_compounds"]
                        or report["delta"]["label"] != report["outcomes"]["added_pairs"]):
                    raise ValueError("Incremental counts do not match the previous release")
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        copy_archives(base, stage, hashes)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=release)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=pin, previous=previous, version=version)
        _check(src, hashes[_MASTER])
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(output)
    return report


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_ACID, previous="r21", version="r22")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
