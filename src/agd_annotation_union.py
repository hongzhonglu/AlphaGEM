"""Publish a non-destructive annotation superset of the R5 solver pool."""
import argparse
from collections import Counter
from contextlib import closing
import csv
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_ec_coverage import open_coverage
from .agd_family_retention import _unchanged
from .agd_formula_trace import _check
from .agd_union_catalogue import Catalogue
from .agd_union_export import export
from .agd_union_interface import build_index
from .agd_union_prepare import PACKS, prepare
from .agd_union_regression import _R5, regression
from .plmsearch_pipeline import file_sha256


_MASTER = "alphagem_master.sqlite"
_R3 = "33d4112e017259fbfdca953a3aad79903e62c50c3150ab74200898761add0804"
_COUNTS = {"MNX": 83796, "Rhea": 19302, "BiGG": 28302, "ModelSEED": 56279,
           "KEGG": 12799, "MetaCyc": 20989, "VMH": 14397, "SABIO-RK": 8953}
# Freeze the actual ordered records; upstream originals have separate manifests.
_PINS = {
    "mnx": ("3d7c933dbef737f5af445689f0f134783ca13e1359aeac91b175bee0147616b4",
            "aa274c08414bd0d91d302701c837d23ae5b9c4e3732f64c3416b69e90f9e46f5"),
    "models": ("bf272dc17866e5878bd7133ecd0c1a2d3de0eaf1a6e6dec29f6afe5f8eff3107",
               "d0d145f857be37c708383c19582c58ea408cd43cd04dc5c357b1a78d8ce9879c"),
    "projection": ("fb0fbc34891e574669cf6a7265ee8493b5b529a3f59a0b0babebdc17d14d46f0",
                   "5ae25ad1fa0bde5a576c6f7d7d8c6a18b199bbb9b3f2f64fcfa1e0e2af03aaeb"),
    "external": ("24d83f74dc06253d6a305e375518b04f12febbcfe9534a950b21fb2c4fbfccda",
                 "c8c5bea12befc7de4622b493ba825ceca2c05227e95f01b64f52ec1eba4cdbaa"),
}


def _table(db, path, sql):
    rows = db.execute(sql)
    with path.open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow([col[0] for col in rows.description])
        writer.writerows(rows)


def _check_bundle(path):
    for module in PACKS:
        for name, sha in zip(("sources", "compounds"), _PINS[module], strict=True):
            _check(path / module / (name + ".jsonl"), sha)


def extract_missing(root, r5, work):
    """Replay from pinned local upstream files, never from a live replacement."""
    from . import agd_union_external, agd_union_mnx, agd_union_models, agd_union_projection

    inputs = work / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    for name, adapter in zip(PACKS, (agd_union_mnx, agd_union_models, agd_union_external,
                                     agd_union_projection), strict=True):
        folder = inputs / name
        if not folder.exists():
            with TemporaryDirectory(dir=inputs) as tmp:
                stage = Path(tmp) / name
                options = {"inventory": inputs} if name == "projection" else {}
                manifest = adapter.build(root, r5, stage, **options)
                if name == "projection":
                    (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
                for key, sha in zip(("sources", "compounds"), _PINS[name], strict=True):
                    _check(stage / (key + ".jsonl"), sha)
                stage.rename(folder)
    _check_bundle(inputs)


def _ingest(db, ix, root, work, r3, stage):
    inputs = work / "inputs"
    _check_bundle(inputs)
    cat = Catalogue(db, r3, ix)
    results, counts, versions = {}, Counter(), {}
    for name in PACKS:
        folder = inputs / name
        manifest = folder / ("manifest.json" if name == "projection" else "summary.json")
        versions[name] = json.loads(manifest.read_bytes())
        proofs, receipts, routes, stats = prepare(root, inputs, work / "cache", name)
        dest = stage / "routing" / name
        dest.mkdir(parents=True)
        for receipt in sorted(receipts.glob("*.json")):
            shutil.copyfile(receipt, dest / receipt.name)
        decisions = cat.ingest(folder, proofs, routes)
        count = sum(sum(row.values()) for row in decisions.values())
        if count != stats["routing"]["records"]:
            raise ValueError("Incomplete model routing")
        counts.update({k: sum(v.values()) for k, v in decisions.items()})
        results[name] = dict(stats, decisions=decisions)
        print(name, decisions, flush=True)
    if counts != _COUNTS or counts != dict(db.execute(
            "SELECT source,count(*) FROM annotation_source GROUP BY source")):
        raise ValueError("Source scope changed")
    _check_bundle(inputs)
    return dict(records=sum(counts.values()), sources=dict(counts), versions=versions, processing=results)

def _record(db, stage):
    """One outcome per source ID and one row per unique annotation equation."""
    from .agd_union_origin import build_origins

    origin = build_origins(db)
    if origin["registered"] != 156783:
        raise ValueError("Missing historical source IDs from the R5 registration ledger")
    db.execute("""CREATE VIEW annotation_inventory AS
        WITH ec AS (
          SELECT equation_id,group_concat(ec,';') AS labels,
          group_concat(ec,';') FILTER (WHERE NOT scope_conflict AND NOT unverified_only) AS valid,
          min(inherited_only) AS inherited_only,
          max(ez_ready AND NOT scope_conflict AND NOT unverified_only) AS eligible
          FROM (SELECT * FROM annotation_lookup ORDER BY equation_id,ec) GROUP BY equation_id
        ), direct AS (
          SELECT DISTINCT equation_id FROM annotation_ec WHERE basis='own' OR basis GLOB 'source_*'
        )
        SELECT r.id,r.name,r.kind,r.partition,r.flux_id,r.strict_structure,
           coalesce(labels,'') AS lookup_ec,coalesce(valid,'') AS verified_scope_ec,
           direct.equation_id IS NOT NULL AS original_ec,
           coalesce(inherited_only,0) AS only_inherited,coalesce(eligible,0) AS eligible,r.terms
        FROM annotation_equation r LEFT JOIN ec ON ec.equation_id=r.id
        LEFT JOIN direct ON direct.equation_id=r.id""")
    db.execute("""CREATE VIEW annotation_outcome AS
        SELECT a.source,a.accession,a.decision,a.equation_id,
          coalesce((SELECT group_concat(prior_id,';') FROM annotation_origin o
            WHERE o.source=a.source AND o.accession=a.accession),'') AS historical_ids,
          json_extract(a.packet,'$.name') AS name,json_extract(a.packet,'$.equation') AS equation,
          json_extract(a.packet,'$.ec') AS labels,a.profile,a.priority,a.prompt_sha256,a.detail
        FROM annotation_source a""")
    _table(db, stage / "sources.csv", "SELECT * FROM annotation_outcome ORDER BY 1,2")
    _table(db, stage / "equations.csv", "SELECT * FROM annotation_inventory ORDER BY 1")
    _table(db, stage / "ec_links.csv", """SELECT ec,equation_id,kind,partition,evidence,
        inherited_only,unverified_only,scope_conflict,strict_structure,
        ez_ready AND NOT scope_conflict AND NOT unverified_only AS eligible
        FROM annotation_lookup ORDER BY 1,2""")
    _table(db, stage / "evidence.csv", "SELECT * FROM annotation_ec ORDER BY 1,2,3,4,5")
    _table(db, stage / "aliases.csv", "SELECT * FROM annotation_alias ORDER BY 1")
    _table(db, stage / "source_counts.csv", """SELECT source,count(*) AS records,
        sum(historical_ids!='') registered,sum(decision='exact') AS exact,
        sum(decision='verified_form') AS alternate,sum(decision='new_closed') AS new_closed,
        count(equation_id) AS verified,count(DISTINCT equation_id) AS distinct_verified,
        sum(equation_id IS NULL) AS source_only,
        sum(historical_ids='' AND equation_id IS NOT NULL) AS verified_new_ids
        FROM annotation_outcome GROUP BY source""")
    _table(db, stage / "decisions.csv", """SELECT source,decision,count(*) AS records
        FROM annotation_source GROUP BY 1,2 ORDER BY 1,3 DESC""")
    return origin

def _counts(db):
    counts = """count(*) AS equations, sum(lookup_ec!='') AS with_ec,
         sum(verified_scope_ec!='') AS verified_scope,sum(original_ec) AS original_ec,
         sum(only_inherited) AS only_inherited,sum(strict_structure) AS strict,
         sum(eligible) AS eligible FROM annotation_inventory"""
    result = {}
    for col in ("kind", "partition", "'total'"):
        rows = db.execute(f"SELECT {col}, {counts} GROUP BY 1")
        names = [c[0] for c in rows.description[1:]]
        for name, *values in rows:
            result[name] = dict(zip(names, values, strict=True))
    result["links"], result["ecs"], result["verified_ecs"] = db.execute("""
        SELECT count(*),count(DISTINCT ec), count(DISTINCT CASE
         WHEN NOT scope_conflict AND NOT unverified_only THEN ec END) FROM annotation_lookup""").fetchone()
    result["decisions"] = dict(db.execute(
        "SELECT decision,count(*) FROM annotation_source GROUP BY 1"))
    result["aliases"] = dict(db.execute("SELECT basis,count(*) FROM annotation_alias GROUP BY 1"))
    if (result["open"]["equations"] != 36518
            or result["imported"]["equations"] != result["decisions"]["new_closed"]
            or db.execute("""SELECT old_id FROM (
                SELECT reaction_id AS old_id FROM retention WHERE decision IN ('annotation','closed','open')
                UNION SELECT id FROM fatty_equation WHERE kind='structural_only')
                EXCEPT SELECT old_id FROM annotation_alias""").fetchone()
            or db.execute("""SELECT accession FROM annotation_source
                WHERE (decision IN ('exact','verified_form','new_closed')) != (equation_id IS NOT NULL)
                OR length(prompt_sha256)!=64 OR NOT length(decision) LIMIT 1""").fetchone()):
        raise ValueError("Incomplete source or legacy coverage")
    return result


def build(root, r3, r5, work, destination):
    root, r3, r5, work, destination = [Path(p).resolve() for p in (root, r3, r5, work, destination)]
    if destination.exists():
        raise FileExistsError(destination)
    base = json.loads(_check(r5 / "summary.json", _R5).read_bytes())
    previous = base["output_sha256"][_MASTER]
    frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                    base["regression"]["inputs"]["coverage/ec.sqlite"])
    _check(r3 / "molecules.tsv", _R3)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        result = dict(release="AGD v2.7-R6", previous_master=previous, molecules=_R3, r5_manifest=_R5)
        master = stage / _MASTER
        shutil.copyfile(_check(r5 / _MASTER, previous), master)
        _check(master, previous)
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, open_coverage(frozen) as ix, db:
            db.execute("PRAGMA foreign_keys=ON")
            result["inputs"] = _ingest(db, ix, root, work, r3, stage)
            result["origin"] = _record(db, stage)
            result["coverage"] = _counts(db)
            print("coverage", result["coverage"], flush=True)
            db.commit()
            result["verified_tables"] = _unchanged(db, r5)
        for name, sha in base["output_sha256"].items():
            if name.startswith("open_pool/"):
                (stage / name).parent.mkdir(exist_ok=True)
                shutil.copyfile(_check(r5 / name, sha), stage / name)
                _check(stage / name, sha)
        result["index"] = build_index(master, frozen, stage / "ec.sqlite")
        result["regression"] = regression(root, r5, master, stage / "regression")
        print("index", result["index"], flush=True)
        result["closed_exports"] = export(master, stage / "annotation_pool")
        if (result["index"]["eligible_equations"] != result["coverage"]["total"]["eligible"]
                or result["regression"]["indexes"]["r6_ez"]["pairs"] != result["index"]["eligible_pairs"]
                or result["regression"]["totals"]["lost_gene_equations"]
                or result["regression"]["r5_coverage"]["lost_ec"]):
            raise ValueError("Inconsistent index or lost legacy annotation")
        _check(r5 / _MASTER, previous)
        _check(r3 / "molecules.tsv", _R3)
        result["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
        stage.rename(destination)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--extract-missing", action="store_true",
                        help="Build missing source packages from the pinned local archives first")
    for param in ("r3", "r5", "work", "output"):
        parser.add_argument("--" + param, type=Path, required=True)
    args = parser.parse_args()
    if args.extract_missing:
        extract_missing(args.resource_root.resolve(), args.r5.resolve(), args.work.resolve())
    build(args.resource_root, args.r3, args.r5, args.work, args.output)
