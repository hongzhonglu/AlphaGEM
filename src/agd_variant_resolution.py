"""Publish R8: signed structural alternatives and full missing-EC dispositions."""
import argparse
from contextlib import closing
import csv
from itertools import zip_longest
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_ec_coverage import open_coverage
from .agd_evidence_expansion import _R5_DIR
from .agd_expand_instances import inherit
from .agd_expand_sides import build_sides
from .agd_formula_trace import _check
from .agd_union_export import export
from .agd_union_interface import build_index, _VARIANTS
from .agd_union_regression import regression
from .agd_variant_ec import build_ec
from .agd_variant_cofactors import audit as audit_cofactors
from .agd_variant_fragments import audit as audit_fragments
from .agd_variant_gaps import audit as audit_gaps, extra_verified
from .agd_variant_instances import _MANIFEST, _R7, build_instances, initialize, inventory, priorities
from .agd_variant_phosphate import proposals
from .agd_variant_sources import PINS, witnesses
from .agd_variant_wildcards import audit as audit_wildcards
from .plmsearch_pipeline import file_sha256


def check_previous_tables(db, baseline, *, append=(), archives=None):
    if (list(db.execute("PRAGMA integrity_check")) != [("ok",)]
            or db.execute("PRAGMA foreign_key_check").fetchone()):
        raise ValueError("Failed database integrity checks")
    db.execute("ATTACH DATABASE ? AS previous", ((baseline / _MASTER).as_uri() + "?mode=ro",))
    tables = list(db.execute("SELECT name,sql FROM previous.sqlite_master WHERE type='table'"))
    extend = {"annotation_equation", "annotation_compound", "annotation_term", "annotation_ec",
              "expansion_side", "expansion_instance", *append}
    for table, sql in tables:
        if db.execute("SELECT sql FROM main.sqlite_master WHERE name=?", (table,)).fetchone()[0] != sql:
            raise ValueError("Prior schema changed: " + table)
        if archives and table in archives:
            archive = archives[table]
            if db.execute(f'SELECT * FROM previous."{table}" EXCEPT SELECT * FROM main."{table}" '
                          f'EXCEPT SELECT * FROM main."{archive}" LIMIT 1').fetchone():
                raise ValueError("Missing archived evidence: " + table)
        elif table in extend:
            if db.execute(f'SELECT * FROM previous."{table}" EXCEPT SELECT * FROM main."{table}" LIMIT 1').fetchone():
                raise ValueError("Missing or modified prior rows: " + table)
        else:
            query = 'SELECT * FROM {}."' + table + '" NOT INDEXED'
            if any(a != b for a, b in zip_longest(db.execute(query.format("previous")),
                                                  db.execute(query.format("main")))):
                raise ValueError("Changed prior evidence: " + table)
    return len(tables)


def _validate(db, r7):
    count = check_previous_tables(db, r7)
    for test in [
        """SELECT ec,equation_id,ez_ready FROM previous.annotation_lookup
            WHERE NOT scope_conflict AND NOT unverified_only
            EXCEPT SELECT ec,equation_id,ez_ready FROM main.annotation_lookup
            WHERE NOT scope_conflict AND NOT unverified_only""",
        """SELECT id FROM previous.annotation_equation EXCEPT SELECT equation_id FROM variant_decision""",
        """SELECT id FROM previous.annotation_inventory WHERE verified_scope_ec=''
            EXCEPT SELECT equation_id FROM r8_ec_decision""",
        """SELECT id FROM previous.annotation_equation WHERE NOT strict_structure
            EXCEPT SELECT parent FROM variant_space""",
        """SELECT id FROM main.annotation_equation WHERE id NOT IN
            (SELECT id FROM previous.annotation_equation) AND
            (flux_id IS NOT NULL OR kind!='derived' OR NOT strict_structure OR
             NOT EXISTS(SELECT 1 FROM variant_trial t WHERE t.child=id))""",
        """SELECT e.equation_id FROM main.annotation_ec e WHERE basis='r8_structure'
            AND NOT EXISTS(SELECT 1 FROM variant_trial v WHERE v.parent=e.source_id
                AND v.child=e.equation_id AND v.transfer=1)""",
        """SELECT source_id,equation_id,ec FROM main.annotation_ec WHERE basis='r8_structure'
            EXCEPT SELECT parent,child,ec FROM variant_transfer_check WHERE decision='allow'""",
        """SELECT parent,child,substitutions FROM variant_trial WHERE child IS NOT NULL
            EXCEPT SELECT parent,child,substitutions FROM expansion_instance""",
        """SELECT e.equation_id FROM main.annotation_ec e WHERE basis='r8_source'
            AND e.source_id LIKE 'KEGG:%' AND NOT EXISTS(
                SELECT 1 FROM variant_kegg k WHERE 'KEGG:'||k.accession=e.source_id
                AND k.decision='confirmed')""",
        """SELECT parent FROM variant_space s WHERE mode='explicit'
            AND (SELECT count(*) FROM variant_assignment a WHERE a.parent=s.parent)!=CAST(size AS INT)"""
    ]:
        bad = db.execute(test + " LIMIT 1").fetchone()
        if bad:
            raise ValueError("Incomplete audit: " + str(bad))
    return count

def _stats(db, stage):
    queries = {
        "equations": "SELECT * FROM main.annotation_inventory ORDER BY id",
        "instances": "SELECT * FROM main.expansion_instance ORDER BY 1,2,4",
        "fragments": "SELECT * FROM variant_fragment_molecule ORDER BY 1",
        "fragment_equations": "SELECT * FROM variant_fragment_equation ORDER BY 1",
        "missing_structures": "SELECT * FROM variant_gap ORDER BY 1",
        "wildcards": "SELECT * FROM variant_wildcard ORDER BY 1",
        "kegg_versions": "SELECT * FROM variant_kegg ORDER BY 1",
        "wildcard_equations": "SELECT * FROM variant_wildcard_equation ORDER BY 1",
        "new_structures": "SELECT * FROM variant_witness ORDER BY 1,2",
        "decisions": "SELECT * FROM variant_decision ORDER BY 1",
        "ec_evidence": "SELECT * FROM r8_ec_proof ORDER BY 1,2,3,4,5",
        "inheritance": "SELECT * FROM variant_ec_link ORDER BY 1,2,3",
        "catalytic_checks": "SELECT * FROM variant_transfer_check ORDER BY 1,2,3",
        "trials": "SELECT * FROM variant_trial ORDER BY 1,2,3",
        "assignments": "SELECT * FROM variant_assignment ORDER BY 1,2",
        "axes": "SELECT * FROM variant_axis ORDER BY 1",
        "sides": "SELECT * FROM main.expansion_side ORDER BY 1,2",
        "ec_gaps": """SELECT d.equation_id,i.name,i.partition,d.reason,d.added_ec,i.verified_scope_ec,d.detail
            FROM r8_ec_decision d JOIN main.annotation_inventory i ON i.id=d.equation_id
            WHERE d.equation_id NOT GLOB 'V8r_*' ORDER BY 1""",
        "new_equations": """SELECT i.id,i.name,i.partition,i.verified_scope_ec,i.eligible,d.reason,
            d.added_ec AS independent_ec,d.detail,i.terms FROM main.annotation_inventory i
            JOIN r8_ec_decision d ON i.id=d.equation_id WHERE i.id GLOB 'V8r_*' ORDER BY 1""",
        "without_ec": """SELECT i.id,i.name,i.partition,i.kind,i.strict_structure,
            coalesce(d.reason,'new_instance_without_independent_ec') AS reason,
            coalesce((SELECT group_concat(s.source||':'||s.accession,';')
            FROM annotation_source s WHERE s.equation_id=i.id),'') AS verified_sources,i.terms
            FROM main.annotation_inventory i LEFT JOIN r8_ec_decision d ON d.equation_id=i.id
            WHERE i.verified_scope_ec='' ORDER BY 1""",
        "weak": """WITH targets AS (SELECT x.parent,count(DISTINCT x.child) AS n,
            count(DISTINCT x.child) FILTER(WHERE e.ez_ready AND NOT e.scope_conflict
                AND NOT e.unverified_only AND p.ec=e.ec) AS compatible
            FROM main.expansion_instance x LEFT JOIN main.annotation_lookup e ON e.equation_id=x.child
            LEFT JOIN previous.annotation_lookup p ON p.equation_id=x.parent AND p.ec=e.ec
                AND NOT p.scope_conflict AND NOT p.unverified_only GROUP BY 1)
            SELECT a.parent,r.name,r.partition,r.verified_scope_ec AS prior_ec,
            d.status AS r7,v.status AS r8,coalesce(t.n,0) AS children,
            coalesce(t.compatible,0) AS same_ec_strict,a.mode,a.size,a.blockers,v.detail
            FROM variant_space a JOIN previous.annotation_inventory r ON r.id=a.parent
            JOIN expansion_decision d ON d.equation_id=a.parent JOIN variant_decision v ON v.equation_id=a.parent
            LEFT JOIN targets t USING(parent) ORDER BY 1"""
    }
    for name, query in queries.items():
        _table(db, stage / (name + ".csv"), query)
    stats = {}
    for selector in ("'all'", "partition", "CASE WHEN id GLOB 'V8r_*' THEN 'new' ELSE 'original' END"):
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
    stats["r7_ec_gaps"] = db.execute("""SELECT count(*) FROM r8_ec_decision
        WHERE equation_id NOT GLOB 'V8r_*' AND added_ec!=''""").fetchone()[0]
    stats["no_ec"] = stats["all"]["equations"] - stats["all"]["scope_valid"]
    return stats


def _regression(root, master, r5, base, stage):
    def rename(d):
        return {k.replace("r6", "r8"): rename(v) if isinstance(v, dict) else v for k, v in d.items()}

    folder = stage / "regression"
    report = regression(root, r5, master, folder)
    for path in folder.glob("*.csv"):
        head, rest = path.read_bytes().split(b"\n", 1)
        path.write_bytes(head.replace(b"r6", b"r8") + b"\n" + rest)
        report["output_sha256"][path.name] = file_sha256(path)
    for metric in ("r6_gene_ec", "r6_gene_equations", "r6_ez_gene_ec", "r6_ez_gene_equations"):
        if report["totals"][metric] < base["regression"]["totals"][metric.replace("r6", "r7")]:
            raise ValueError("Lost annotation scope: " + metric)
    result = rename(report)
    result["previous"] = base["regression"]["totals"]
    return result

def build(root, work, destination):
    root, work, destination = [Path(p).resolve() for p in (root, work, destination)]
    r7, r5 = root / _R7, root / _R5_DIR
    base = json.loads(_check(r7 / "summary.json", _MANIFEST).read_bytes())
    master_sha = base["output_sha256"][_MASTER]
    source = _check(r7 / _MASTER, master_sha)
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
        report = dict(release=_VARIANTS, r7_manifest=_MANIFEST, inputs=PINS, previous_master=master_sha)
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, open_coverage(frozen) as ix, db:
            db.execute("PRAGMA foreign_keys=ON")
            states, groups = inventory(root, db)
            receipts, routes, report["routing"] = priorities(root, work, groups)
            (stage / "routing").mkdir()
            for file in receipts.glob("*.json"):
                shutil.copyfile(file, stage / "routing" / file.name)
            initialize(db)
            report["fragments"] = audit_fragments(db)
            for filename, sha in PINS.items():
                _check(root / filename, sha)
            extra = witnesses(root, db)
            family = extra_verified(root, db)
            if extra.keys() & family.keys():
                raise ValueError("Competing sources for the same molecule")
            extra.update(family)
            report["missing_structures"] = audit_gaps(root, db, extra)
            ions = proposals(root, db, extra)
            report["wildcards"], wildcards = audit_wildcards(root, db)
            print("Structures", len(extra), "ionic projections", len(ions), flush=True)
            report["expansion"] = build_instances(db, states, groups, routes, extra, ions, wildcards)
            report["ec_audit"] = build_ec(root, db, ix)
            report["catalytic_checks"] = audit_cofactors(root, db)
            report["expansion"]["ec"] = inherit(db, variants=True)
            print("EC audit", report["ec_audit"], flush=True)
            db.execute("DROP TABLE expansion_side")
            report["sides"] = build_sides(db)
            db.commit()
            report["verified_tables"] = _validate(db, r7)
            report["coverage"] = _stats(db, stage)
            print("coverage", report["coverage"], flush=True)
        for name, sha in base["output_sha256"].items():
            if name.startswith("open_pool/"):
                (stage / name).parent.mkdir(exist_ok=True)
                shutil.copyfile(_check(r7 / name, sha), stage / name)
                _check(stage / name, sha)
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_VARIANTS)
        report["regression"] = _regression(root, master, r5, base, stage)
        print("index", report["index"], flush=True)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        if (report["index"]["eligible_equations"] != report["coverage"]["all"]["handoff"]
                or report["regression"]["indexes"]["r8_ez"]["pairs"] != report["index"]["eligible_pairs"]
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
