"""Read-only, per-equation audit of modelling gates and frozen EC coverage."""

from collections import Counter, defaultdict
from contextlib import closing
import csv
from fractions import Fraction
from itertools import groupby, zip_longest
import json
from math import isfinite
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
from typing import NamedTuple

from rdkit import Chem, rdBase

from .agd_ec_coverage import normalize_ec_reason, open_coverage
from .agd_ez_index import _composition, _compound
from .agd_formula_graph import _concrete
from .plmsearch_pipeline import file_sha256


_INDEX = "outputs/ec-v2-20261216/coverage/ec.sqlite"
_ATOMS = {Chem.GetPeriodicTable().GetElementSymbol(n) for n in range(1, 119)}
_HEADER = (
    "AGD反应编号", "名称", "层级", "类别", "代表来源", "来源数据库", "原始方程如有", "AGD计量式（相对区室）",
    "建模入口判定", "后续所需证据", "化学核验", "元素与电荷差额（产物减反应物）", "缺失组成", "异常电荷",
    "仅注释", "通量下界", "通量上界", "结构图检查", "结构问题", "同位点重复图", "严格立体结构检查",
    "本式EC", "本式EC规范化后", "EC规范问题", "继承EC（不作确认）", "冻结EC索引判定", "冻结索引EC", "索引依据",
    "派生来源反应", "派生或复用反应数", "源式Formula缺口", "源式展开结果", "EC检索后续建议",
)
_EC_ACTION = {
    "无本式EC且索引未补充": "回查完整反应与酶功能关联；无可靠EC时不补标签",
    "无可规范化EC": "核对原编号、删除或拆分记录及对应酶证据",
    "参与物结构不完整或不一致": "复核问题参与物的完整图、分子形式及电荷，不拆盐或擅自去除组分",
    "同位点结构图重复": "核对同位点代谢物是否为同一结构或未区分的异构体",
    "开放转运": "按独立转运流程核验；普通代谢索引不收录",
    "未收录在冻结索引": "复核EC证据和索引版本",
}
_GRAPH = {
    "missing_composition": "缺组成", "missing_smiles": "缺结构", "invalid_smiles": "无效结构",
    "wildcard": "结构含通配符", "disconnected": "多片段", "charge_mismatch": "图与电荷不符",
    "formula_mismatch": "图与式不符", "unspecified_stereo": "构型未定",
    "isotope_map_or_radical": "同位素、原子映射或自由基",
}
_ACTION = {
    "缺组成": "按缺失参与物回查原式及具体结构，不能用泛式直接建模",
    "电荷未知": "回查源记录中的电荷和质子化状态",
    "元素与电荷不平": "核对实际分子形式和独立完整方程；不按差额补项",
    "元素不平": "逐槽核对原件、缺失参与物与计量",
    "电荷不平": "核对氧化态、电子配对及质子区室",
    "同位点净零": "回查被合并的异构体、链长或区室身份",
    "异常计量或区室": "核对原始两侧、系数与区室的逐槽映射",
    "仅注释：衍生式": "需要独立具体方程、方向和功能证据；继承EC不证明活性",
    "仅注释：原式": "核对原注释限制及独立方程、方向证据",
    "关闭：原式": "保留零通量；核对原始约束和适用环境后再判断",
    "开放转运": "需单独核对实际膜侧、耦合物和物种证据",
    "开放代谢": "仍需核对目标模型的代谢物、区室、约束和基因证据",
}


class _Form(NamedTuple):
    name: str
    elements: dict | None
    charge: int | None
    graph: str | None
    status: str


def _forms(db):
    forms = {}
    with rdBase.BlockLogs():
        for mid, name, formula, q, raw in db.execute("SELECT id,name,formula,charge,annotations FROM metabolite"):
            elements = _composition(formula)
            if not elements or elements.keys() - _ATOMS or min(elements.values()) < 1:
                elements = None
            # ModelSEED's missing-charge sentinel is not a redox discrepancy.
            charge = int(q) if q is not None and isfinite(q) and q != 10000000 and float(q).is_integer() else None
            graph, status = None, "missing_composition"
            if elements and charge is not None:
                _, _, _, graph, status, _, _ = _compound(mid, formula, charge, raw)
                if graph:
                    status = _concrete(graph)
            forms[mid] = _Form(name, elements, charge, graph, status)
    return forms


def _chemistry(terms, forms, role_count):
    net, residual = Counter(), Counter()
    missing, uncertain = set(), set()
    for mid, role, q in terms:
        form = forms[mid]
        net[mid, role] += q
        if form.elements is None:
            missing.add(mid)
        else:
            for element, count in form.elements.items():
                residual[element] += q * count
        if form.charge is None:
            uncertain.add(mid)
        else:
            residual["charge"] += q * form.charge
    # A partial sum is not an imbalance. Keep the known axis when only
    # the other one is incomplete, e.g. reported formula but unknown charge.
    delta = {k: str(v) for k, v in sorted(residual.items())
             if v and not (uncertain if k == "charge" else missing)}
    if missing:
        reason = "缺组成"
    elif uncertain:
        reason = "电荷未知"
    elif not any(net.values()):
        reason = "同位点净零"
    elif (len(net) != len(terms) or not all(net.values())
          or {role for _, role in net} != set(range(role_count))
          or {q > 0 for q in net.values()} != {False, True}):
        reason = "异常计量或区室"
    elif "charge" in delta:
        reason = "元素与电荷不平" if len(delta) > 1 else "电荷不平"
    else:
        reason = "元素不平" if delta else "守恒"
    return reason, delta, missing, uncertain


def _gate(chemistry, derived, annotation_only, closed, partition):
    if chemistry != "守恒":
        return chemistry
    if annotation_only:
        return "仅注释：衍生式" if derived else "仅注释：原式"
    if closed:
        return "关闭：原式"
    return "开放转运" if partition == "transport" else "开放代谢"


def _lookup(gate, labels, normalized, found, graph_complete, repeated):
    if found:
        if gate != "开放代谢" or not graph_complete or repeated:
            raise ValueError("The frozen EC index hit no longer matches its source equation")
        return "可检索：主库有EC" if labels else "可检索：扩展补充EC"
    if gate != "开放代谢":
        return gate
    if not labels:
        return "无本式EC且索引未补充"
    if not normalized:
        return "无可规范化EC"
    if not graph_complete:
        return "参与物结构不完整或不一致"
    if repeated:
        return "同位点结构图重复"
    return "未收录在冻结索引"


def _join(values):
    return ";".join(sorted(values))


def _describe(ids, forms):
    return _join(f"{m}:{forms[m].name}" for m in ids)


def _source(ann):
    rep = ann.get("representative_legacy_id", "")
    source = next((r for r in ann.get("source_records", [])
                   if r.get("legacy_id") == rep and r.get("source_equation")), {})
    return rep, _join(ann.get("source_databases", [])), source.get("source_equation", "")


def _audit(db, ix, path):
    catalogue = {r[0]: r[1:] for r in ix.execute(
        "SELECT reaction_id,partition,lower_bound,upper_bound,annotation_only FROM catalogue")}
    labels, parents, derived_ec, lookup = (defaultdict(set) for _ in range(4))
    for rid, ec in db.execute("SELECT DISTINCT reaction_id,ec FROM reaction_ec_evidence"):
        labels[rid].add(ec)
    normalize = {ec: normalize_ec_reason(ix, ec) for ec in set().union(*labels.values())}
    for rid, ec, basis in ix.execute("SELECT reaction_id,ec,basis FROM ec_specific"):
        lookup[rid].add((ec, basis))
    children = Counter()
    for pid, child in db.execute("SELECT parent_id,child_id FROM generic_instance"):
        parents[child].add(pid)
        children[pid] += 1
    for child, ec in db.execute("SELECT DISTINCT child_id,ec FROM generic_ec"):
        derived_ec[child].add(ec)
    decisions = {rid: (cause, outcome) for rid, cause, outcome in db.execute(
        "SELECT reaction_id,causes,outcome FROM formula_decision")}
    forms = _forms(db)
    counters = defaultdict(Counter)
    reactions = db.execute("""
        SELECT id,name,partition,role_count,lower_bound,upper_bound,annotations
        FROM reaction ORDER BY id""")
    terms = db.execute("""
        SELECT reaction_id,metabolite_id,role,coefficient
        FROM reaction_term ORDER BY reaction_id,slot""")
    with path.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(_HEADER)
        for rxn, group in zip_longest(reactions, groupby(terms, key=lambda row: row[0])):
            if not rxn or not group or rxn[0] != group[0]:
                raise ValueError("Reaction and term coverage mismatch")
            rid, name, part, roles, lb, ub, raw = rxn
            ann = json.loads(raw)
            derived = bool(ann.get("generic_derived"))
            layer = "衍生注释" if derived else "原库"
            only, closed = bool(ann.get("annotation_only")), lb == ub == 0
            if derived:
                if not only or not closed or rid in catalogue:
                    raise ValueError(f"Derived annotation was promoted or overwrote a native ID: {rid}")
            elif catalogue.pop(rid, None) != (part, lb, ub, only):
                raise ValueError(f"Unexpected baseline constraint change: {rid}")
            column = [(m, role, Fraction(q)) for _, m, role, q in group[1]]
            chemistry, delta, missing, uncertain = _chemistry(column, forms, roles)
            gate = _gate(chemistry, derived, only, closed, part)
            ids = {m for m, _, _ in column}
            issues = {m for m in ids if forms[m].status != "ok"}
            complete = all(forms[m].graph for m in ids)
            sites = [(forms[m].graph, role) for m, role, _ in column if forms[m].graph]
            repeated = len(set(sites)) != len(sites)
            raw_ecn = labels[rid]
            canonical = {normalize[e][0] for e in raw_ecn if normalize[e][0]}
            ec_issues = {e + ":" + normalize[e][1] for e in raw_ecn if not normalize[e][0]}
            found = lookup.get(rid, set())
            reason = _lookup(gate, raw_ecn, canonical, found, complete, repeated)
            source_gap, outcome = decisions.get(rid, ("", ""))
            guidance = _ACTION[gate]
            if missing and children[rid]:
                guidance = "保留原式，查看已提取的具体子式；子式另行核验"
            advice = ("已可检索；不证明催化活性" if found else
                      _EC_ACTION.get(reason, "先处理建模入口限制；仅注释关系不直接进入索引"))
            writer.writerow([
                rid, name, layer, "代谢" if part == "metabolic" else "转运", *_source(ann),
                ";".join(f"{q} {m}[{role}]" for m, role, q in column), gate, guidance, chemistry,
                json.dumps(delta, sort_keys=True) if delta else "", _describe(missing, forms),
                _describe(uncertain, forms), int(only), lb, ub, "完整" if complete else "未通过",
                _join(f"{m}:{_GRAPH[forms[m].status]}" for m in issues), int(repeated),
                "通过" if not issues else "未通过", _join(raw_ecn), _join(canonical), _join(ec_issues),
                _join(derived_ec.get(rid, ())), reason, _join({e for e, _ in found}),
                _join({b for _, b in found}), _join(parents.get(rid, ())), children[rid], source_gap, outcome, advice,
            ])
            for scope in ("all", "derived" if derived else "original"):
                counters[scope + "_gate"][gate] += 1
                counters[scope + "_chemistry"][chemistry] += 1
                counters[scope + "_lookup"][reason] += 1
                counters[scope].update(dict(
                    reactions=1, formula_complete=not missing, charge_known=not uncertain,
                    annotation_only=only, zero_bounds=closed, balanced_nonzero=chemistry == "守恒",
                    graph_complete=complete, strict_graph_complete=not issues,
                    repeated_site_graph=repeated, has_ec=bool(raw_ecn), normalizable_ec=bool(canonical),
                    index_hits=bool(found), index_pairs=len(found), has_inherited_ec=bool(derived_ec.get(rid)),
                    has_children=bool(children[rid]), unresolved_formula=bool(missing and not children[rid]),
                ))
            if gate == "开放代谢":
                counters["open_metabolic_graph"]["完整" if complete else "未通过"] += 1
                if not found:
                    counters["open_metabolic_without_index_graph"]["完整" if complete else "未通过"] += 1
            if reason == "参与物结构不完整或不一致":
                graph_issues = {_GRAPH[forms[m].status] for m in issues if not forms[m].graph}
                counters["index_graph_issues"][_join(graph_issues)] += 1
            if closed and not only:
                counters["closed_origin"][ann.get("intake_status", "prior_catalogue")] += 1
    if catalogue or counters["all"]["index_hits"] != len(lookup):
        raise ValueError("Missing baseline reactions or index hits")
    return {k: dict(v) for k, v in counters.items()}


def audit_usability(root: Path, master: Path, out: Path) -> dict:
    """Audit the new snapshot against the frozen original EC index; do not edit either."""
    master, out = Path(master).resolve(strict=True), Path(out)
    index = Path(root) / _INDEX
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "usability"
        stage.mkdir()
        report = stage / "反应可用性逐条审计.csv"
        with open_coverage(index) as ix, closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db:
            result = _audit(db, ix, report)
        result.update(
            note="建模入口只核查原式、角色、注释限制和通量边界；开放不保证适用于具体物种或具有通量。"
                 "结构检查与冻结EC检索单独统计。继承EC是来源注释，不证明催化活性。",
            index=_INDEX, index_sha256=file_sha256(index), master_sha256=file_sha256(master),
            csv_sha256=file_sha256(report))
        (stage / "summary.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n",
                                           encoding="utf-8")
        stage.rename(out)
    return result
