"""Reconcile the frozen R3 backlog with independently usable whole equations."""
import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import rdBase

from .agd_formula_trace import _check, _rows
from .agd_formula_verify import verify
from .agd_reaction_database import AGDReactionDatabase
from .agd_rescue_acyl import audit_acyl
from .agd_rescue_authority import audit_authority
from .agd_rescue_carriers import audit_carriers
from .agd_rescue_equations import audit_equations
from .agd_rescue_export import export
from .agd_rescue_forms import audit_forms
from .plmsearch_pipeline import file_sha256


_MANIFEST = "6a04dddba447c592dd98ffb57b0ed21bd78c5de06e24143f2d712dea5915e25b"
_MASTER = "alphagem_master.sqlite"
_REASONS = {
    "non_R_gap": ("空白、X 或混合缺失", "缺少明确分子或聚合物单元与完整方程"),
    "invalid_generic_structure": ("泛结构不合格", "需原始结构、连接原子及明确的取代位点"),
    "no_concrete_match": ("无具体代谢物匹配", "需匹配原骨架且立体明确的具体参与物"),
    "generic_imbalance": ("元素、电荷或 R 不守恒", "需守恒的上游原式和计量证据"),
    "unverified_fixed_structure": ("固定参与物结构不可靠", "需确认固定参与物的分子结构与构型"),
    "no_consistent_fragments": ("两侧取代片段不一致", "需能同时解释两侧的侧链与位置"),
    "hidden_identity_conflict": ("隐藏 R 身份冲突", "需消解来源与采用结构的身份冲突"),
    "rejected_assignments": ("化学类别等检查失败", "需满足类别、位置及反应上下文"),
    "unverified_source_identity": ("固定来源无法互证", "需可回放的源分子与采用形式的对应关系"),
}
_LABELS = {
    "authority_instance": "权威父子关系：复用具体式",
    "independent_equation": "独立完整式替代",
    "carrier_alternative": "载体或供受体替代式",
    "unresolved": "未找到合格完整式",
}
_METHODS = {
    "authority": (audit_authority, "verified", {"rhea_subclass_chebi", "chebi_transport"}),
    "equations": (audit_equations, "independent_equation", {"independent_archive_alternative"}),
    "carriers": (audit_carriers, "independent_equation", {"independent_redox_alternative"}),
    "acyl": (audit_acyl, "independent_equation", {"acyl_carrier_alternative"}),
    "forms": (audit_forms, "verified_open_alternative", {
        "native_metabolic_exact_R_and_cosubstrates", "independent_EC_and_R_cut",
        "independent_EC_fixed_stereo_and_R_cut", "native_transport_same_cargo",
    }),
}
_SQL = """
CREATE TABLE rescue_decision(
    parent_id TEXT PRIMARY KEY REFERENCES reaction(id), source_id TEXT UNIQUE NOT NULL,
    original_reason TEXT NOT NULL, outcome TEXT NOT NULL, target_count INTEGER NOT NULL,
    source_route TEXT NOT NULL, CHECK ((outcome='unresolved')=(target_count=0))
) WITHOUT ROWID;
CREATE TABLE rescue_check(
    parent_id TEXT REFERENCES rescue_decision, method TEXT, reason TEXT NOT NULL,
    detail TEXT NOT NULL, PRIMARY KEY(parent_id,method)
) WITHOUT ROWID;
CREATE TABLE rescue_link(
    parent_id TEXT REFERENCES rescue_decision, child_id TEXT REFERENCES reaction(id),
    relation TEXT NOT NULL, methods TEXT NOT NULL,
    PRIMARY KEY(parent_id,child_id), CHECK(parent_id<>child_id)
) WITHOUT ROWID;
CREATE INDEX rescue_child ON rescue_link(child_id);
CREATE TABLE rescue_evidence(
    parent_id TEXT, child_id TEXT, method TEXT, basis TEXT, proof TEXT NOT NULL,
    PRIMARY KEY(parent_id,child_id,method,basis,proof),
    FOREIGN KEY(parent_id,child_id) REFERENCES rescue_link,
    FOREIGN KEY(parent_id,method) REFERENCES rescue_check
) WITHOUT ROWID;
"""


def _base(base):
    meta = json.loads(_check(base / "summary.json", _MANIFEST).read_bytes())
    if meta["rdkit"] != rdBase.rdkitVersion:
        raise ValueError("RDKit version differs from R3")
    for path, digest in meta["output_sha256"].items():
        _check(base / path, digest)
    return meta


def _cohort(base):
    with (base / "来源与处理逐条对照.csv").open(encoding="utf-8-sig", newline="") as f:
        ledger = {r["AGD编号"]: r for r in csv.DictReader(f)}
    routes = {r["reaction_id"]: r for r in _rows(base / "route/source_routes.tsv")}
    cohort = {}
    for original in _rows(base / "trace/missing_reactions.tsv"):
        p = original["reaction_id"]
        row = ledger[p]
        if int(row["本版子式数"]):
            continue
        if (p in cohort or row["ModelSEED编号"] != original["source_id"]
                or row["原始方程"] != original["source_equation"]
                or routes[p]["source_id"] != original["source_id"] or not routes[p]["prompt_sha256"]):
            raise ValueError(f"Source ledger mismatch: {p}")
        cohort[p] = (row, original, routes[p])
    if len(cohort) != 16186:
        raise ValueError("Unexpected R3 backlog")
    return cohort


def _relationship(bases):
    if "rhea_subclass_chebi" in bases:
        return "authority_instance"
    if {"independent_redox_alternative", "archived_redox_alternative", "acyl_carrier_alternative"} & set(bases):
        return "carrier_alternative"
    return "independent_equation"


def _read(stage, cohort, methods):
    checks, links, proofs = defaultdict(dict), defaultdict(lambda: defaultdict(set)), []
    for method in methods:
        found, successful, confirmed = set(), set(), set()
        _, accepted, allowed = _METHODS[method]
        for row in _rows(stage / method / "decisions.tsv"):
            p = row["parent_id"]
            if (p not in cohort or p in found or not row["reason"]
                    or not isinstance(json.loads(row["detail"]), dict)):
                raise ValueError(f"Invalid decision {method}: {p}")
            found.add(p)
            if row["reason"] == accepted:
                successful.add(p)
            checks[p][method] = (row["reason"], row["detail"])
        if found != cohort.keys():
            raise ValueError(f"Incomplete decisions: {method}")
        for row in _rows(stage / method / "links.tsv"):
            p, c, basis = row["parent_id"], row["child_id"], row["basis"]
            proof = json.loads(row["proof"])
            if p not in successful or c == p or basis not in allowed or not isinstance(proof, dict) or not proof:
                raise ValueError(f"Invalid link {method}: {p} -> {c}")
            if method == "equations" and any(
                    w["kind"] == "specified_two_electron_pair" for w in proof["witnesses"]):
                basis = "archived_redox_alternative"
            confirmed.add(p)
            links[p][c].add(basis)
            proofs.append((p, c, method, basis, row["proof"]))
        if successful != confirmed:
            raise ValueError(f"Successful decision without evidence: {method}")
    return checks, links, proofs

def _merge(master, stage, cohort, methods):
    checks, links, proofs = _read(stage, cohort, methods)
    statuses, counts = Counter(), defaultdict(Counter)
    with closing(sqlite3.connect(master)) as db, db:
        db.execute("PRAGMA foreign_keys=ON")
        db.executescript(_SQL)
        decisions = {rid: reason for rid, reason in db.execute(
            "SELECT reaction_id,outcome FROM formula_decision WHERE child_count=0")}
        for p, (ledger, source, route) in cohort.items():
            reason = decisions[p].split(":")[0]
            targets = links[p]
            relation = {c: _relationship(bases) for c, bases in targets.items()}
            outcome = next((k for k in _LABELS if k in relation.values()), "unresolved")
            statuses[outcome] += 1
            counts[reason][outcome] += 1
            db.execute("INSERT INTO rescue_decision VALUES(?,?,?,?,?,?)",
                       (p, source["source_id"], reason, outcome, len(targets), json.dumps(route)))
            db.executemany("INSERT INTO rescue_check VALUES(?,?,?,?)",
                           [(p, method, *entry) for method, entry in checks[p].items()])
            db.executemany("INSERT INTO rescue_link VALUES(?,?,?,?)",
                           [(p, c, relation[c], json.dumps(sorted(targets[c]))) for c in sorted(targets)])
        db.executemany("INSERT INTO rescue_evidence VALUES(?,?,?,?,?)", proofs)
        if db.execute("""
            SELECT l.parent_id FROM rescue_link l JOIN reaction p ON p.id=l.parent_id
            JOIN reaction c ON c.id=l.child_id WHERE p.partition<>c.partition
            OR coalesce(json_extract(p.annotations,'$.annotation_only'),0)<>1
            OR NOT EXISTS (SELECT 1 FROM rescue_evidence e WHERE e.parent_id=l.parent_id
                           AND e.child_id=l.child_id)
        """).fetchone():
            raise ValueError("Missing evidence, unexpected parent or mixed partition")
        if db.execute("PRAGMA foreign_key_check").fetchone():
            raise ValueError("Invalid rescue foreign key")
    return dict(parents=len(cohort), outcomes=dict(statuses),
                original_reasons={k: dict(v) for k, v in counts.items()},
                proofs=len(proofs), links=sum(len(entries) for entries in links.values()))


def _csv(path, rows):
    with path.open("x", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _report(master, stage, cohort):
    inventory, details, aliases = [], [], []
    with AGDReactionDatabase(master) as database:
        db = database.db
        ecs = defaultdict(set)
        for rid, ec in db.execute("SELECT reaction_id,accession FROM reaction_accession WHERE namespace='ec'"):
            ecs[rid].add(ec)
        for row in db.execute("SELECT * FROM rescue_decision ORDER BY parent_id"):
            p = row["parent_id"]
            old, source, route = cohort[p]
            default = {r["reaction_id"] for r in database.find_rescues(p)}
            targets = database.find_rescues(p, include_alternatives=True)
            if (len(targets) != row["target_count"] or default !=
                    {r["reaction_id"] for r in targets if r["relation"] == "authority_instance"}):
                raise ValueError(f"Lookup differs from decision: {p}")
            for t in targets:
                c = t["reaction_id"]
                if set(t["ec"]) != ecs[c]:
                    raise ValueError(f"Unexpected target EC: {p} -> {c}")
                details.append({"原AGD": p, "原ModelSEED": row["source_id"], "原名称": old["名称"],
                                "原EC": ";".join(sorted(ecs[p])), "结论": _LABELS[t["relation"]],
                                "具体AGD": c, "具体名称": t["name"], "类别": t["partition"],
                                "具体式自身EC": ";".join(sorted(ecs[c])),
                                "共同原始EC": ";".join(sorted(ecs[p] & ecs[c])),
                                "下界": t["lower_bound"], "上界": t["upper_bound"],
                                "依据": ";".join(t["methods"])})
            reasons = dict(db.execute("SELECT method,reason FROM rescue_check WHERE parent_id=?", (p,)))
            group, need = _REASONS[row["original_reason"]]
            inventory.append({
                "AGD编号": p, "ModelSEED编号": row["source_id"], "名称": old["名称"], "类别": old["类别"],
                "原EC": source["ec"], "原问题": group, "结论": _LABELS[row["outcome"]],
                "具体式数": len(targets), "权威子式": ";".join(sorted(default)),
                "独立替代式": ";".join(t["reaction_id"] for t in targets if t["reaction_id"] not in default),
                "原式未直接开放的原因": old["本版结论"], "直接恢复原式仍需要": need,
                "原始方程": source["source_equation"], "原始带名称计量": source["source_stoichiometry"],
                "来源组成和结构": old["参与物原式"], "固定参与物问题": old["固定参与物结构问题"],
                "判定细节": old["本版判定细节"], "原始差额": old["源式差额"],
                "冲突": old["隐藏槽拒绝原因"], "权威父子核查": reasons["authority"],
                "跨库原式核查": reasons["equations"], "结构核查": reasons["forms"],
                "供受体核查": reasons["carriers"], "酰基载体核查": reasons["acyl"], "历史来源路由": route["archive"] + ":" + route["channel"],
            })
        for p, sid, relation, rep, outcome in db.execute("""
            SELECT DISTINCT d.parent_id,s.source_id,s.relation,d.source_id,d.outcome
            FROM rescue_decision d JOIN source_reaction s ON s.reaction_id=d.parent_id
            WHERE s.source='modelseed' ORDER BY 1,2,3"""):
            aliases.append(dict(parent_id=p, source_id=sid, relation=relation, representative=rep,
                                representative_outcome=outcome))
        if {a["parent_id"] for a in aliases if a["source_id"] == a["representative"]} != cohort.keys():
            raise ValueError("Lost a source representative")
    _csv(stage / "原反应逐条核查.csv", inventory)
    _csv(stage / "未解决原反应.csv", [r for r in inventory if not r["具体式数"]])
    _csv(stage / "具体反应对应表.csv", details)
    _csv(stage / "来源编号对照.csv", aliases)
    return dict(source_mappings=len(aliases), unique_sources=len({r["source_id"] for r in aliases}),
                distinct_targets=len({r["具体AGD"] for r in details}),
                relations=dict(Counter(r["结论"] for r in details)),
                unresolved_by_partition=dict(Counter(r["类别"] for r in inventory if not r["具体式数"])))

def _archive_inputs(root):
    """Load the frozen EC projection and validate the archived passing calls."""
    from .agd_ec_coverage import open_coverage

    bench = root / "outputs/ec-v2-20261216"
    path = bench / "coverage/ec.sqlite"
    inputs = {}

    def read(file, sep=","):
        inputs[str(file.relative_to(bench))] = file_sha256(file)
        with file.open(encoding="utf-8-sig", newline="") as stream:
            yield from csv.DictReader(stream, delimiter=sep)

    index = defaultdict(set)
    with open_coverage(path) as ix:
        meta = dict(ix.execute("SELECT * FROM meta"))
        inputs["coverage/ec.sqlite"] = file_sha256(path)
        for ec, c in ix.execute("SELECT ec,reaction_id FROM ec_specific"):
            index[ec].add(c)
    archives = []
    for row in read(bench / "full/archives.csv"):
        folder = bench / "full/archives" / row["work"]
        report = folder / "coverage_report.json"
        inputs[str(report.relative_to(bench))] = file_sha256(report)
        used = json.loads(report.read_bytes())["inputs"]
        if used["index_sha256"] != inputs["coverage/ec.sqlite"] or used["agd_sha256"] != meta["agd_sha256"]:
            raise ValueError(f"Archive uses different index: {folder}")
        pairs = [(r["gene_id"], r["ec"]) for r in read(folder / "function_scores.tsv", "\t")
                 if r["passed"] == "True"]
        old = sum(bool(index[ec]) for g, ec in pairs)
        if len(pairs) != len(set(pairs)) or len(pairs) != int(row["passed"]) or old != int(row["mapped_gene_ec"]):
            raise ValueError(f"Archive count changed: {folder}")
        archives.append((row, pairs))
    cases = list(read(bench / "full/pilot100.csv"))
    if (len(archives) != 18 or len({row["archive"] for row, _ in archives}) != 18
            or len(cases) != 100 or len({r["case"] for r in cases}) != 100):
        raise ValueError("Missing archive or pilot records")
    return index, archives, cases, inputs


def _archive_check(root, master, stage):
    """Measure existing EC visibility, never count an alternative as a new enzyme label."""
    index, archives, cases, inputs = _archive_inputs(root)
    with AGDReactionDatabase(master) as database:
        targets = {c for c, in database.db.execute("SELECT DISTINCT child_id FROM rescue_link")}
        eligible = {r for r, in database.db.execute("""
            SELECT id FROM reaction WHERE partition='metabolic'
            AND NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
            AND (lower_bound<0 OR upper_bound>0)""")}
        indexed = set.union(*index.values())
        if not indexed <= eligible:
            raise ValueError("Lost active targets in R4")
    results = [dict(archive=row["archive"], passed=len(pairs), baseline=int(row["mapped_gene_ec"]),
                    retained=sum(bool(index[ec] & eligible) for g, ec in pairs),
                    already_retrieves_target=sum(bool(index[ec] & targets) for g, ec in pairs))
               for row, pairs in archives]
    pilot = [dict(case=r["case"], ec=r["target_ec"], passed=r["all_passed"],
                  exclude_passed=r["exclude_passed"], baseline=len(index[r["target_ec"]]),
                  existing_targets=len(index[r["target_ec"]] & targets))
             for r in cases]
    _csv(stage / "archives.csv", results)
    _csv(stage / "pilot100.csv", pilot)
    return dict(archives=len(results), pilot=len(pilot), indexed_targets=len(indexed & targets),
                passed_visible_cases=sum(bool(r["existing_targets"]) and r["passed"] == "True" for r in pilot),
                totals={k: sum(r[k] for r in results) for k in list(results[0])[1:]}, inputs=inputs)


def build(root, base, destination):
    root, base, destination = (Path(p).resolve() for p in (root, base, destination))
    if destination.exists():
        raise FileExistsError(destination)
    previous = _base(base)
    cohort = _cohort(base)
    original = root / "var/reaction-integration/full/alphagem-agd-id-v2.7" / _MASTER
    _check(original, previous["trace"]["input_sha256"][_MASTER])
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temp:
        stage = Path(temp) / "release"
        stage.mkdir()
        result = dict(release="AGD v2.7-R4", rdkit=rdBase.rdkitVersion, r3_manifest=_MANIFEST,
                      previous_master=previous["output_sha256"][_MASTER], methods={})
        for name, (audit, _, _) in _METHODS.items():
            result["methods"][name] = audit(root, base, stage / name)
            print(name, result["methods"][name]["links"], flush=True)
        master = stage / _MASTER
        shutil.copyfile(base / _MASTER, master)
        _check(master, result["previous_master"])
        result["decisions"] = _merge(master, stage, cohort, _METHODS)
        result["lookup"] = _report(master, stage, cohort)
        result["cobra"] = export(master, stage / "open_catalogue")
        if result["cobra"]["add_and_reuse"] != result["lookup"]["distinct_targets"]:
            raise ValueError("Target/COBRA count mismatch")
        result["regression"] = _archive_check(root, master, stage)
        result["r3_verification"] = verify(original, master)
        if result["r3_verification"] != previous["verification"]:
            raise ValueError("Original chemistry or generic links changed")
        _base(base)
        result["output_sha256"] = {str(f.relative_to(stage)): file_sha256(f)
                                   for f in sorted(stage.rglob("*")) if f.is_file()}
        (stage / "summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
        stage.rename(destination)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.resource_root, args.base, args.output)["decisions"], ensure_ascii=False))
