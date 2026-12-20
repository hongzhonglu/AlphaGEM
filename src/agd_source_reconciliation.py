"""Publish AGD R9, retaining the R8 evidence and separating contradicted EC links."""
import argparse
from contextlib import closing
import csv
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_evidence_expansion import _R5_DIR
from .agd_expand_sides import build_sides
from .agd_formula_trace import _check
from .agd_reconcile_activity import apply_scope, recover
from .agd_reconcile_aliases import PINS, audit as aliases
from .agd_reconcile_columns import _MANIFEST, _R8, build_instances, inventory, priorities
from .agd_reconcile_ec import audit as ec_audit
from .agd_reconcile_inorganic import audit as inorganic
from .agd_reconcile_registry import audit as registry
from .agd_reconcile_regression import compare
from .agd_reconcile_stereo import audit as stereo
from .agd_union_export import export
from .agd_union_interface import build_index, _RECONCILED
from .agd_union_regression import regression
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256


def _validate(db, baseline):
    count = check_previous_tables(db, baseline)
    for sql in [
        """SELECT id FROM previous.annotation_equation EXCEPT SELECT equation_id FROM reconcile_decision""",
        """SELECT equation_id,ec FROM previous.annotation_lookup EXCEPT SELECT equation_id,ec FROM reconcile_ec""",
        """SELECT equation_id,ec FROM reconcile_ec WHERE decision='contradicted' AND (
            json_extract(detail,'$.excluded.statement') IS NULL OR
            json_array_length(detail,'$.confirmed')>0 OR json_array_length(detail,'$.pending')>0)""",
        """SELECT mid FROM previous.variant_gap EXCEPT SELECT mid FROM reconcile_alias""",
        """SELECT mid FROM reconcile_stereo WHERE decision NOT IN ('verified','requires_equation')
           EXCEPT SELECT mid FROM reconcile_registry""",
        """SELECT mid FROM previous.variant_axis WHERE mode='isotope_map_or_radical'
           EXCEPT SELECT mid FROM reconcile_inorganic""",
        """SELECT DISTINCT equation_id FROM previous.annotation_term JOIN reconcile_inorganic USING(mid)
           EXCEPT SELECT parent FROM reconcile_inorganic_equation""",
        """SELECT equation_id FROM r8_ec_decision WHERE reason='unresolved_prior_split'
           EXCEPT SELECT equation_id FROM reconcile_split""",
        """SELECT equation_id,ec FROM main.annotation_ec WHERE basis='r9_split_family'
           EXCEPT SELECT equation_id,successor FROM reconcile_split WHERE decision='class_match'""",
        """SELECT mid FROM previous.variant_axis WHERE mode IN ('stereo','unsupported_centres')
           EXCEPT SELECT mid FROM reconcile_stereo""",
        """SELECT equation_id,ec FROM previous.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only
           EXCEPT SELECT equation_id,ec FROM main.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only
           EXCEPT SELECT equation_id,ec FROM reconcile_ec WHERE decision='contradicted'""",
        """SELECT equation_id,ec FROM main.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only
           EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only
           EXCEPT SELECT equation_id,ec FROM reconcile_activity""",
        """SELECT id FROM main.annotation_equation WHERE id NOT IN (SELECT id FROM previous.annotation_equation)
           AND (flux_id IS NOT NULL OR kind!='derived' OR NOT strict_structure OR
             NOT EXISTS(SELECT 1 FROM reconcile_trial WHERE child=id AND decision='new_instance'))""",
        """SELECT parent,child FROM reconcile_trial WHERE child IS NOT NULL
           EXCEPT SELECT parent,child FROM main.expansion_instance""",
        """SELECT parent FROM reconcile_trial WHERE method='structure' AND decision='new_instance'
            AND json_extract(detail,'$.reuse_only')""",
        """SELECT parent FROM reconcile_trial WHERE decision='new_instance' AND method='proton_source'
            AND (SELECT partition FROM main.annotation_equation WHERE id=child)!='transport'"""
    ]:
        if bad := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("R9 integrity failure for " + str(bad))
    return count

def _stats(db, stage):
    for name in ("activity", "trial", "origin", "member", "ec", "alias", "stereo", "decision",
                 "registry", "inorganic", "inorganic_equation", "split"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM reconcile_{name} ORDER BY 1,2")
    for name in ("annotation_inventory", "expansion_instance", "expansion_side"):
        _table(db, stage / (name + ".csv"), "SELECT * FROM main." + name + " ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", """
        SELECT i.id,i.name,i.partition,i.kind,i.strict_structure,i.lookup_ec,
            coalesce(d.reason, 'r9_without_independent_activity') AS previous_review,
            CASE WHEN c.equation_id IS NOT NULL THEN 'catalytic_scope_conflict'
                 WHEN i.partition='transport' THEN 'no_verified_transport_ec'
                 WHEN NOT i.strict_structure THEN 'incomplete_structure'
                 ELSE 'no_independent_activity' END AS decision,i.terms
        FROM main.annotation_inventory i LEFT JOIN r8_ec_decision d ON i.id=d.equation_id
        LEFT JOIN (SELECT DISTINCT equation_id FROM reconcile_ec WHERE decision='contradicted') c
            ON i.id=c.equation_id WHERE i.verified_scope_ec='' ORDER BY 1""")
    _table(db, stage / "weak.csv", """
        WITH shown AS (SELECT DISTINCT x.parent,x.child,
            max(e.ez_ready AND NOT e.scope_conflict AND NOT e.unverified_only AND p.ec=e.ec) AS compatible
            FROM main.expansion_instance x LEFT JOIN main.annotation_lookup e ON e.equation_id=x.child
            LEFT JOIN previous.annotation_lookup p ON p.equation_id=x.parent AND p.ec=e.ec
                AND NOT p.scope_conflict AND NOT p.unverified_only GROUP BY 1,2)
        SELECT a.id,a.name,a.partition,a.verified_scope_ec AS prior_ec,
            d.status AS r8,v.decision AS r9,count(t.child) AS children,
            coalesce(sum(t.compatible),0) AS same_ec_strict,v.detail
            FROM previous.annotation_inventory a LEFT JOIN variant_decision d ON d.equation_id=a.id
            JOIN reconcile_decision v ON v.equation_id=a.id
            LEFT JOIN shown t ON t.parent=a.id WHERE NOT a.strict_structure GROUP BY a.id ORDER BY 1""")
    stats = {}
    for selector in ("'all'", "partition", "CASE WHEN id GLOB 'V9r_*' THEN 'new' ELSE 'original' END"):
        for label, n, scoped, strict, eligible in db.execute(f"""SELECT {selector},count(*),
                sum(verified_scope_ec!=''),sum(strict_structure),sum(eligible)
                FROM main.annotation_inventory GROUP BY 1"""):
            stats[label] = dict(equations=n, scope_valid=scoped, strict=strict, handoff=eligible)
    stats["distinct_ec"], stats["pairs"] = db.execute("""SELECT count(DISTINCT ec),count(*)
        FROM main.annotation_lookup WHERE NOT scope_conflict AND NOT unverified_only""").fetchone()
    with (stage / "weak.csv").open(encoding="utf-8-sig") as stream:
        weak = list(csv.DictReader(stream))
    old = [r for r in weak if r["partition"] == "metabolic" and r["prior_ec"]]
    if len(old) != 5322 or len(weak) != 16762:
        raise ValueError("Incomplete R7 structure audit")
    stats["weak"] = dict(parents=len(weak), with_child=sum(int(r["children"]) > 0 for r in weak),
                         metabolic_labelled=len(old),
                         compatible=sum(int(r["same_ec_strict"]) > 0 for r in old))
    stats["no_ec"] = stats["all"]["equations"] - stats["all"]["scope_valid"]
    return stats


def _regression(root, master, r5, base, stage):
    def rename(d):
        return {k.replace("r6", "r9"): rename(v) if isinstance(v, dict) else v for k, v in d.items()}

    folder = stage / "regression"
    report = regression(root, r5, master, folder)
    for path in folder.glob("*.csv"):
        head, rest = path.read_bytes().split(b"\n", 1)
        path.write_bytes(head.replace(b"r6", b"r9") + b"\n" + rest)
        report["output_sha256"][path.name] = file_sha256(path)
    result = rename(report)
    result["previous"] = base["regression"]["totals"]
    result["r8_delta"] = compare(root, stage, base, result)
    return result

def build(root, work, destination):
    root, work, destination = [Path(p).resolve() for p in (root, work, destination)]
    r8, r5 = root / _R8, root / _R5_DIR
    base = json.loads(_check(r8 / "summary.json", _MANIFEST).read_bytes())
    master_sha = base["output_sha256"][_MASTER]
    source = _check(r8 / _MASTER, master_sha)
    frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                    base["regression"]["inputs"]["coverage/ec.sqlite"])
    if destination.exists():
        raise FileExistsError(destination)
    destination.parent.mkdir(exist_ok=True, parents=True)
    work.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(source, master)
        _check(master, master_sha)
        report = dict(release=_RECONCILED, r8_manifest=_MANIFEST, inputs=PINS, previous_master=master_sha)
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            modes, groups = inventory(db)
            receipts, routes, report["routing"] = priorities(root, work, groups)
            (stage / "routing").mkdir()
            for file in receipts.glob("*.json"):
                shutil.copyfile(file, stage / "routing" / file.name)
            report["ec_audit"] = ec_audit(root, db)
            report["aliases"], first = aliases(root, db)
            report["stereo"], second = stereo(root, db)
            report["registry"], third = registry(root, db)
            report["inorganic"] = inorganic(root, db)
            if len(first | second | third) != len(first) + len(second) + len(third):
                raise ValueError("Overlapping molecular cohorts")
            report["expansion"] = build_instances(db, modes, groups, routes, first | second | third)
            print("R9 structures", report["expansion"], flush=True)
            with closing(sqlite3.connect(frozen.as_uri() + "?mode=ro", uri=True)) as index:
                report["activity"] = recover(root, db, index)
            apply_scope(db)
            print("R9 activity", report["activity"], flush=True)
            db.execute("DROP TABLE expansion_side")
            report["sides"] = build_sides(db)
            db.commit()
            report["verified_tables"] = _validate(db, r8)
            report["coverage"] = _stats(db, stage)
            print("coverage", report["coverage"], flush=True)
        for name, sha in base["output_sha256"].items():
            if name.startswith("open_pool/"):
                (stage / name).parent.mkdir(exist_ok=True)
                shutil.copyfile(_check(r8 / name, sha), stage / name)
                _check(stage / name, sha)
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_RECONCILED)
        report["regression"] = _regression(root, master, r5, base, stage)
        print("index", report["index"], flush=True)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        if (report["index"]["eligible_equations"] != report["coverage"]["all"]["handoff"]
                or report["regression"]["indexes"]["r9_ez"]["pairs"] != report["index"]["eligible_pairs"]
                or report["coverage"]["all"]["equations"] != 36518 +
                sum(row["reaction"] for row in report["closed_exports"].values())):
            raise ValueError("Annotation coverage does not reconcile")
        _check(source, master_sha)
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(destination)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.work, args.output)
