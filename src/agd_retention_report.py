"""Human-readable R5 decisions, with independent readback of complete equations."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
import re

from .agd_evidence_rescue import _LABELS, _REASONS
from .agd_formula_join import balance, signature


_REASONS_FA = {
    "not_a_paired_single_chain": "非两个可配对的单链位点",
    "unresolved_fixed_molecule": "固定参与物缺可靠结构",
    "unverified_fixed_identity": "固定参与物来源与采用形式不一致",
    "no_intact_acceptor": "不能恢复同构型受体或核验伴随转化",
    "unexplained_source_difference": "还原碳链边界后仍不守恒",
    "unsupported_source_template": "来源结构或连接位置不可靠",
    "not_same_chain_conversion": "不能证明两侧属于同一链转化",
    "no_supported_chain": "无符合整式和来源限制的链",
    "instantiated": "已匹配具体链",
}
_LABEL = {
    "open": "可复用原库计量", "closed": "保留原关闭约束", "annotation": "仅保留衍生注释",
    "structural_only": "仅结构实例", "blocked": "隔离重复结构", "invalid": "排除原式",
    "incomplete": "保留来源，排除原式",
}


def _render(terms, names):
    sides = [[], []]
    for m, role, n in terms:
        q = Fraction(n)
        coefficient = "" if abs(q) == 1 else f"{abs(q)} "
        sides[q > 0].append(f"{coefficient}{names[m]} [{role}]")
    return " = ".join(" + ".join(s) for s in sides)


def _check_terms(raw, spec):
    terms = [(m, k, Fraction(q)) for m, k, q in raw]
    key = signature([(spec[m][0], k, q) for m, k, q in terms])
    if not key or balance([(*spec[m][1:], q) for m, k, q in terms]):
        raise ValueError("Missing, repeated or unbalanced terms")
    return key


def _ec_comparison(source, target):
    def labels(raw):
        return {s for s in (raw or "").split(";") if re.fullmatch(r"[1-7](?:\.\d+){3}", s)}
    a, b = labels(source), labels(target)
    if not a or not b:
        return "至少一方缺完整EC"
    return "有交集" if a & b else "完整EC不重叠"


def _fatty(db, stage):
    spec, names, acids = {}, {}, {}
    for m, name, g, f, z, tail, label, family in db.execute(
            "SELECT id,name,smiles,formula,charge,tail,label,family FROM fatty_compound"):
        spec[m], names[m] = (g, f, z), name or m
        if family == "acid":
            acids[m] = (tail, label)
    collisions = {e: (r, d) for e, r, d in db.execute("""
        SELECT equation_id,native_id,decision FROM fatty_collision JOIN retention ON reaction_id=native_id""")}
    if len(collisions) != db.execute("SELECT COUNT(*) FROM fatty_collision").fetchone()[0]:
        raise ValueError("Ambiguous native collision")
    equations, keys = {}, set()
    for eid, kind, part, raw in db.execute("SELECT id,kind,partition,terms FROM fatty_equation"):
        terms = json.loads(raw)
        key = _check_terms(terms, spec)
        if key in keys or (part == "metabolic") != (len({k for m, k, q in terms}) == 1):
            raise ValueError("Repeated or misclassified equation: " + eid)
        keys.add(key)
        equations[eid] = (kind, part, _render(terms, names), raw, key)
    counts, targets, alternatives, linked = defaultdict(Counter), defaultdict(set), defaultdict(set), set()
    query = """
        SELECT i.parent_id,i.equation_id,i.acid_id,i.source_ec,i.proof,d.source_id,
               r.name,t.own_ec FROM fatty_instance i JOIN fatty_decision d USING(parent_id)
        JOIN reaction r ON r.id=i.parent_id LEFT JOIN retention t ON t.reaction_id=i.equation_id
        ORDER BY i.parent_id,i.equation_id"""
    with (stage / "脂肪酸具体实例.csv").open("w", encoding="utf-8-sig", newline="") as f:
        write = csv.writer(f).writerow
        write(["原式AGD", "来源编号", "名称", "父式EC（来源）", "碳链", "参照酸ID", "具体式ID", "类别",
               "具体式处置", "本式原有EC", "完整EC对照（不继承）", "质子形式等价原式", "等价原式处置", "计量等式（不表方向）", "计量（ID、区室、系数）"])
        for p, eid, acid, ec, raw, sid, title, own in db.execute(query):
            proof = json.loads(raw)
            kind, part, text, terms, key = equations[eid]
            if (_check_terms(proof["source_terms"], spec) != key
                    or acids[acid] != (proof["tail"], proof["chain"])
                    or len(proof["cuts"]) != 2
                    or any(cut["sites"][0][0] != proof["tail"] for cut in proof["cuts"])):
                raise ValueError("Inconsistent chain or whole column " + p)
            other, alt = collisions.get(eid, ("", ""))
            counts[p][kind] += 1
            linked.add(eid)
            if kind == "open":
                targets[p].add(eid)
            if alt == "open":
                alternatives[p].add(other)
            write([p, sid, title, ec, proof["chain"], acid, eid, part, _LABEL[kind], own, _ec_comparison(ec, own), other,
                   _LABEL.get(alt, ""), text, terms])
    if linked != equations.keys():
        raise ValueError("Orphan fatty equation")
    return counts, targets, alternatives


def _protein(db, stage):
    mean = json.loads(db.execute("SELECT evidence FROM protein_mean").fetchone()[0])
    proteins = set()
    names = dict(db.execute("SELECT id,name FROM metabolite"))
    with (stage / "蛋白状态条件保留.csv").open("w", encoding="utf-8-sig", newline="") as f:
        write = csv.writer(f).writerow
        write(["原式AGD", "来源编号", "载体", "基准态", "变化态", "共同骨架均式（约）", "状态差（含相对电荷）",
               "证据", "Rhea", "原计量关系（不表方向）", "结论"])
        for p, sid, raw, evidence in db.execute("SELECT * FROM protein_equation ORDER BY parent_id"):
            eq, info = json.loads(raw), json.loads(evidence)
            terms = [(s["agd"], s["role"], s["coefficient"]) for s in eq]
            proteins.add(p)
            write([p, sid, info["carrier"], info["reference"], info["changed"], mean["rounded_display"],
                   json.dumps(info["delta"]), info["basis"], info.get("master_id", ""), _render(terms, names),
                   "同一载体、同一区室下可核算差量；绝对式和电荷未知，不开放"])
    return proteins


def _links(db, table):
    found = defaultdict(set)
    for p, c in db.execute(f"SELECT parent_id,child_id FROM {table}"):
        found[p].add(c)
    return found


def _result(p, direct, proteins, targets, fatty, alternatives):
    if p in direct:
        return "直接原件：复用开放具体式"
    if p in proteins:
        return "蛋白状态：仅条件核算"
    if p in targets:
        return "碳链展开：有对应开放具体式"
    if p in alternatives:
        return "碳链展开：仅换质子形式后有开放式"
    if p in fatty:
        return "碳链展开：仅有非开放式"
    return "尚无合格实例或状态差"


def report(db, audit, stage):
    fatty, targets, alternatives = _fatty(db, stage)
    proteins = _protein(db, stage)
    direct = _links(db, "direct_link")
    previous = _links(db, "rescue_link")
    generic = _links(db, "generic_instance")
    history = {p: (gap, result) for p, gap, result in db.execute(
        "SELECT parent_id,original_reason,outcome FROM rescue_decision")}
    chain = dict(db.execute("SELECT parent_id,outcome FROM fatty_decision"))
    states = dict(db.execute("SELECT parent_id,outcome FROM protein_decision"))
    originals = dict(db.execute("SELECT parent_id,outcome FROM direct_decision"))
    aliases = dict(db.execute("SELECT * FROM pool_alias"))
    decisions = {p: (kind, reason, strict) for p, kind, reason, strict in db.execute(
        "SELECT reaction_id,decision,reason,strict_structure FROM retention")}
    open_ids = {p for p, (kind, _, _) in decisions.items() if kind == "open"}
    matrix = open_ids - aliases.keys()
    unresolved = {p for p, (_, result) in history.items() if result == "unresolved"}
    if proteins & (direct.keys() | fatty.keys()) or direct.keys() & fatty.keys():
        raise ValueError("Review overlapping modes before aggregating")
    by_issue, result, reasons, pool, backlog, total = defaultdict(Counter), Counter(), Counter(), Counter(), Counter(), 0
    new_links, new_targets, equivalent_links, all_targets = 0, set(), 0, set()
    with (stage / "全库逐条去留.csv").open("w", encoding="utf-8-sig", newline="") as f:
        write = csv.writer(f).writerow
        write(["AGD编号", "名称", "类别", "原式处置", "原因", "反应池代表ID", "严格图且同位点唯一", "本式EC",
               "冻结索引EC", "原式来源", "下界", "上界", "相对区室计量", "原始方程", "缺失组成", "差额", "结构问题",
               "缺口类型", "R3子式数", "R4核查", "R5新增核查", "已关联开放ID数（含替代）", "R5匹配的开放ID",
               "R5质子形式等价开放ID", "碳链核查", "链实例数", "其中原库无完全相同结构式", "蛋白核查", "直接原件核查", "原式依据或缺少的证据"])
        for row in audit:
            p = row["AGD反应编号"]
            decision, reason, strict = decisions[p]
            why = row["后续所需证据"]
            gap, old = history.get(p, ("", ""))
            if gap:
                why = _REASONS[gap][1]
            if decision == "blocked":
                why = "同一区室出现多个相同结构；需厘清实际身份和区室"
            if decision == "open" and not strict:
                why = "可作计量；结构或立体未核实，不能仅据此确定具体底物"
            if p in aliases:
                why += "；同一矩阵列只导出一次，不转移EC"
            action = _LABEL[decision]
            if decision == "open":
                action = "保留：独立计量列" if p in matrix else "保留来源：相同列不重复导出"
                pool[row["类别"] + ("严格结构" if strict else "仅计量")] += 1
            result[action] += 1
            reasons[reason] += 1
            extra = targets.get(p, set()) | direct.get(p, set())
            prior = generic.get(p, set()) | previous.get(p, set())
            new_links += len(extra - prior)
            new_targets.update(extra - prior)
            forms = alternatives.get(p, set()) - prior - extra
            equivalent_links += len(forms)
            all_targets.update((extra - prior) | forms)
            outcome = ""
            if p in unresolved:
                outcome = _result(p, direct, proteins, targets, fatty, alternatives)
                backlog[outcome] += 1
                by_issue[_REASONS[gap][0]][outcome] += 1
            elif p in fatty or p in proteins:
                outcome = _result(p, direct, proteins, targets, fatty, alternatives)
            number = fatty.get(p, Counter())
            write([p, row["名称"], row["类别"], action, reason, aliases.get(p, p) if p in open_ids else "",
                   strict, row["本式EC"], row["冻结索引EC"], row["代表来源"], row["通量下界"], row["通量上界"],
                   row["AGD计量式（相对区室）"], row["原始方程如有"], row["缺失组成"], row["元素与电荷差额（产物减反应物）"],
                   row["结构问题"], _REASONS[gap][0] if gap else row["源式Formula缺口"], len(generic.get(p, ())),
                   _LABELS.get(old, ""), outcome, len((prior | extra | alternatives.get(p, set())) & open_ids),
                   ";".join(sorted(extra)), ";".join(sorted(alternatives.get(p, ()))),
                   _REASONS_FA[chain[p]] if p in chain else "", sum(number.values()), number["structural_only"],
                   states.get(p, ""), originals.get(p, ""), why])
            total += 1
    if total != len(decisions) or sum(backlog.values()) != len(unresolved):
        raise ValueError("Incomplete ledger")
    with (stage / "剩余缺口分类.csv").open("w", encoding="utf-8-sig", newline="") as f:
        write = csv.writer(f).writerow
        columns = sorted(backlog)
        write(["原始阻碍", "R4未解数", *columns])
        for reason, counts in sorted(by_issue.items()):
            write([reason, sum(counts.values()), *(counts[c] for c in columns)])
    return dict(records=total, open_records=len(open_ids), matrix=len(matrix), actions=dict(result),
                reasons=dict(reasons), pool=dict(pool), backlog=dict(backlog), by_issue=dict(by_issue),
                new_matches_to_open=new_links, distinct_matched_open=len(new_targets),
                new_proton_form_matches=equivalent_links, all_distinct_matched_open=len(all_targets))
