"""Release an auditable AGD family supplement and an explicit model-pool filter."""
import argparse
from collections import Counter
from contextlib import closing
import csv
from fractions import Fraction
from itertools import groupby, zip_longest
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_direct_original import audit_direct
from .agd_evidence_rescue import _base, _MASTER
from .agd_fatty_collisions import collision_audit
from .agd_fatty_instances import build_fatty
from .agd_fatty_inventory import build_inventory
from .agd_formula_trace import _check, _rows
from .agd_protein_pool import _balanced, _R4, build_protein
from .agd_retention_export import export
from .agd_retention_regression import regression
from .agd_retention_report import report
from .plmsearch_pipeline import file_sha256


_SCHEMA = """
CREATE TABLE retention(
    reaction_id TEXT PRIMARY KEY REFERENCES reaction, decision TEXT NOT NULL,
    reason TEXT NOT NULL, strict_structure INTEGER NOT NULL, own_ec TEXT NOT NULL,
    indexed_ec TEXT NOT NULL, issue TEXT NOT NULL, delta TEXT NOT NULL,
    CHECK (decision IN ('open','blocked','closed','annotation','incomplete','invalid'))
) WITHOUT ROWID;
CREATE INDEX by_decision ON retention(decision);
CREATE TABLE protein_mean(id INTEGER PRIMARY KEY CHECK(id=1), evidence TEXT NOT NULL);
CREATE TABLE protein_decision(
    parent_id TEXT PRIMARY KEY REFERENCES formula_decision, outcome TEXT NOT NULL, detail TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE protein_equation(
    parent_id TEXT PRIMARY KEY REFERENCES protein_decision, source_id TEXT NOT NULL,
    equation TEXT NOT NULL, proof TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE direct_decision(
    parent_id TEXT PRIMARY KEY REFERENCES rescue_decision, outcome TEXT NOT NULL, detail TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE direct_link(
    parent_id TEXT PRIMARY KEY REFERENCES direct_decision, child_id TEXT NOT NULL REFERENCES reaction,
    proof TEXT NOT NULL
) WITHOUT ROWID;
CREATE VIEW retention_pool AS SELECT r.*,t.strict_structure,t.own_ec,t.indexed_ec
    FROM retention t JOIN reaction r ON r.id=t.reaction_id WHERE t.decision='open';
"""


def _audit(r3):
    with (r3 / "usability/反应可用性逐条审计.csv").open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def _gate(row):
    gate = row["建模入口判定"]
    if gate in {"开放代谢", "开放转运"}:
        if row["化学核验"] != "守恒" or row["仅注释"] != "0":
            raise ValueError("Inconsistent open column")
        if row["同位点重复图"] == "1":
            return "blocked", "同位点结构图重复"
        return "open", gate
    return {
        "关闭：原式": "closed", "仅注释：衍生式": "annotation",
        "缺组成": "incomplete", "同位点净零": "invalid", "电荷未知": "invalid",
        "电荷不平": "invalid", "元素不平": "invalid", "元素与电荷不平": "invalid",
    }[gate], gate


def _ledger(db, r3):
    records = db.execute("""
        SELECT id,partition,lower_bound,upper_bound,coalesce(json_extract(annotations,'$.annotation_only'),0)
        FROM reaction ORDER BY id""")
    terms = db.execute("SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term ORDER BY 1,slot")
    for r, (mid, part, lo, hi, only), (rid, entries) in zip_longest(
            _audit(r3), records, groupby(terms, key=lambda t: t[0])):
        actual = ";".join(f"{Fraction(q)} {m}[{k}]" for _, m, k, q in entries)
        if (mid != rid or rid != r["AGD反应编号"] or actual != r["AGD计量式（相对区室）"]
                or (part, lo, hi, only) != ({"代谢": "metabolic", "转运": "transport"}[r["类别"]],
                                             float(r["通量下界"]), float(r["通量上界"]), int(r["仅注释"]))):
            raise ValueError("R3/R4 disagreement: " + rid)
        decision, reason = _gate(r)
        strict = r["严格立体结构检查"] == "通过" and r["同位点重复图"] == "0"
        yield (rid, decision, reason, strict, r["本式EC"], r["冻结索引EC"],
               r["结构问题"], r["元素与电荷差额（产物减反应物）"])


def _aliases(db):
    """One matrix column per exact ID, role, signed coefficient and bound tuple."""
    db.execute("""CREATE TABLE pool_alias(
        alias_id TEXT PRIMARY KEY REFERENCES retention, representative_id TEXT NOT NULL REFERENCES retention,
        CHECK(alias_id<>representative_id)) WITHOUT ROWID""")
    rows = db.execute("""
        SELECT r.id,r.partition,r.lower_bound,r.upper_bound,
               r.indexed_ec!='',r.own_ec!='',t.metabolite_id,t.role,t.coefficient
        FROM retention_pool r JOIN reaction_term t ON r.id=t.reaction_id
        ORDER BY r.id,t.metabolite_id,t.role,t.slot""")
    groups = {}
    for info, group in groupby(rows, lambda r: r[:6]):
        rid, part, lo, hi, indexed, ec = info
        key = part, lo, hi, tuple((m, k, Fraction(n)) for *_, m, k, n in group)
        groups.setdefault(key, []).append((-indexed, -ec, rid))
    links = []
    for group in groups.values():
        group.sort()
        links.extend((alias, group[0][2]) for _, _, alias in group[1:])
    db.executemany("INSERT INTO pool_alias VALUES(?,?)", links)
    db.execute("""CREATE VIEW pool_matrix AS SELECT r.* FROM retention_pool r
                  WHERE NOT EXISTS (SELECT 1 FROM pool_alias WHERE alias_id=r.id)""")
    return len(links)


def _import_evidence(db, stage):
    mean = json.loads((stage / "protein/mean.json").read_bytes())
    db.execute("INSERT INTO protein_mean VALUES(1,?)", (json.dumps(mean, sort_keys=True),))
    work = dict(db.execute("""SELECT reaction_id,source_id FROM formula_decision
                              JOIN retention USING(reaction_id) WHERE decision='incomplete'"""))
    for name, ok, table, columns in [
        ("protein", "conditional_protein_balance", "protein_equation", "parent_id,source_id,equation,proof"),
        ("direct", "verified_direct_original", "direct_link", "parent_id,child_id,proof"),
    ]:
        rows = list(_rows(stage / name / "decisions.tsv"))
        keys = {r["parent_id"] for r in rows}
        if not keys <= work.keys() or (name == "protein" and keys != work.keys()):
            raise ValueError("Unexpected evidence cohort")
        db.executemany(f"INSERT INTO {name}_decision VALUES(:parent_id,:outcome,:detail)", rows)
        path = "equations.tsv" if name == "protein" else "links.tsv"
        params = ",".join(":" + s for s in columns.split(","))
        db.executemany(f"INSERT INTO {table} VALUES({params})", _rows(stage / name / path))
        if {p for p, in db.execute(f"SELECT parent_id FROM {table}")} != {
                r["parent_id"] for r in rows if r["outcome"] == ok}:
            raise ValueError("Lost successful annotations")
    for p, sid, eq in db.execute("SELECT parent_id,source_id,equation FROM protein_equation"):
        if work[p] != sid or not _balanced(json.loads(eq), mean["neutral_chain_mean"]):
            raise ValueError("Invalid state equation " + p)
    if db.execute("""SELECT 1 FROM direct_link d JOIN retention t ON t.reaction_id=d.child_id
                     WHERE t.decision!='open' OR NOT t.strict_structure""").fetchone():
        raise ValueError("Cannot reuse unverified target")


def _unchanged(db, r4):
    """Compare every cell of all inherited tables on the immutable input and output."""
    db.execute("ATTACH DATABASE ? AS frozen", ((r4 / _MASTER).as_uri() + "?mode=ro",))
    tables = list(db.execute("SELECT name,sql FROM frozen.sqlite_master WHERE type='table'"))
    for table, sql in tables:
        if sql != db.execute("SELECT sql FROM main.sqlite_master WHERE type='table' AND name=?",
                             (table,)).fetchone()[0]:
            raise ValueError("Changed schema: " + table)
        # The release starts as a byte copy: identical PK scans compare all
        # columns, including repeats and NULLs, without giant set operations.
        query = 'SELECT * FROM {}."' + table.replace('"', '""') + '" NOT INDEXED'
        if any(a != b for a, b in zip_longest(db.execute(query.format("main")),
                                              db.execute(query.format("frozen")))):
            raise ValueError("Changed inherited table " + table)
    if (db.execute("PRAGMA main.integrity_check").fetchall() != [("ok",)]
            or db.execute("PRAGMA main.foreign_key_check").fetchone()):
        raise ValueError("R5 SQLite integrity failure")
    return len(tables)


def build(root, r3, r4, destination):
    root, r3, r4, destination = (Path(p).resolve() for p in (root, r3, r4, destination))
    if destination.exists():
        raise FileExistsError(destination)
    previous = _base(r3)
    base = json.loads(_check(r4 / "summary.json", _R4).read_bytes())
    if base["previous_master"] != previous["output_sha256"][_MASTER]:
        raise ValueError("R4 release not derived from R3")
    digest = base["output_sha256"][_MASTER]
    _check(r4 / _MASTER, digest)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        result = dict(release="AGD v2.7-R5", previous_master=digest, r4_manifest=_R4)
        for name, task in (("inventory", build_inventory), ("protein", build_protein), ("direct", audit_direct)):
            result[name] = task(root, r3, r4, stage / name)
            print(name, "complete", flush=True)
        master = stage / _MASTER
        shutil.copyfile(r4 / _MASTER, master)
        _check(master, digest)
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            db.executescript(_SCHEMA)
            db.executemany("INSERT INTO retention VALUES(?,?,?,?,?,?,?,?)", _ledger(db, r3))
            result["same_column_aliases"] = _aliases(db)
            _import_evidence(db, stage)
            result["fatty"] = build_fatty(db, root, r3, stage / "inventory")
            print("fatty", result["fatty"], flush=True)
            result["collisions"] = collision_audit(db, r3)
            db.execute("""CREATE VIEW fatty_lookup AS
                SELECT i.parent_id,i.source_ec,i.equation_id,i.acid_id,a.label,e.kind,e.partition,
                       e.terms,e.native_id,coalesce(t.own_ec,'') AS own_ec,c.native_id AS alternative_id,
                       alt.decision AS alternative_decision,i.proof
                FROM fatty_instance i JOIN fatty_equation e ON i.equation_id=e.id
                JOIN fatty_compound a ON a.id=i.acid_id
                LEFT JOIN retention t ON t.reaction_id=e.native_id
                LEFT JOIN fatty_collision c ON c.equation_id=e.id
                LEFT JOIN retention alt ON alt.reaction_id=c.native_id""")
            result["retention"] = report(db, _audit(r3), stage)
            result["verified_tables"] = _unchanged(db, r4)
        result["cobra"] = export(master, stage / "open_pool")
        result["regression"] = regression(root, master, stage / "regression")
        count = result["retention"]["matrix"]
        if (sum(row["reaction"] for row in result["cobra"].values()) != count
                or result["regression"]["columns"]["proportional_signatures"] != count):
            raise ValueError("Non-unique matrix or incomplete export")
        _check(r4 / _MASTER, digest)
        result["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
        stage.rename(destination)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    for param in ("r3", "r4", "output"):
        parser.add_argument("--" + param, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.resource_root, args.r3, args.r4, args.output)["retention"], ensure_ascii=False))
