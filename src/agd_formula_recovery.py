"""Additional searches for the v2.7 formula backlog, preserving the R2 evidence."""

from collections import Counter, defaultdict, ChainMap
from contextlib import closing
from fractions import Fraction
from functools import lru_cache
import argparse
import sqlite3
from tempfile import TemporaryDirectory
import csv
import json
from pathlib import Path
import re
import shutil

from rdkit import Chem, rdBase

from .agd_formula_join import Expansion
from .agd_formula_graph import _concrete, pattern, search
from .agd_formula_trace import _rows
from .plmsearch_pipeline import file_sha256


_R2 = "13882157be8e7e3c390e3f530508485d08d7785fbc995cde96026ddd9a2d0c75"


def _export(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def check_base(base):
    if file_sha256(base / "summary.json") != "50626cfe6aec618c0014b1e518d6d92f6c5d078bedb0a7aebdb0ca47990d6274":
        raise ValueError("R2 release manifest changed")
    summary = json.loads((base / "summary.json").read_bytes())
    for filename in ("alphagem_master.sqlite", "molecules.tsv", "cuts.tsv",
                     "trace/missing_terms.tsv", "trace/missing_reactions.tsv", "decisions.tsv"):
        if file_sha256(base / filename) != summary["output_sha256"][filename]:
            raise ValueError(f"R2 input mismatch: {filename}")
    if summary["output_sha256"]["alphagem_master.sqlite"] != _R2:
        raise ValueError("Expected the approved R2 input fingerprint")
    return summary


def _patterns(rows):
    return {p for r in rows if r["kind"] == "R"
            if (p := pattern(r["smiles"], r["formula"], r["charge"])[1])}


def _append(path, graphs, targets, threads):
    if not graphs or not targets:
        return 0
    count = 0
    with path.open("a", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        for graph, target, sites in search(graphs, sorted(targets), threads):
            writer.writerow([graph, target, json.dumps(sites)])
            count += 1
    return count


def extend_inventory(base, stage, threads):
    """Revisit rejected stereo calls. Do not change the molecule or infer stereo."""
    records = list(_rows(base / "molecules.tsv"))
    before = {r["smiles"] for r in records if r["status"] == "ok"}
    changed = []
    for r in records:
        if r["status"] == "unspecified_stereo" and _concrete(r["smiles"]) == "ok":
            changed.append(dict(**r, decision="equivalent_terminal_oxygen"))
            r["status"] = "ok"
    after = {r["smiles"] for r in records if r["status"] == "ok"}
    _export(stage / "molecules.tsv", list(records[0]), records)
    _export(stage / "stereo.tsv", [*records[0], "decision"], changed)
    shutil.copyfile(base / "cuts.tsv", stage / "cuts.tsv")
    graphs = _patterns(_rows(base / "trace/missing_terms.tsv"))
    delta = _append(stage / "cuts.tsv", graphs, after - before, threads)
    return dict(resonance_forms=len(changed), additional_graphs=len(after - before),
                usable_forms=sum(r["status"] == "ok" for r in records),
                graph_count=len(after), new_cuts=delta)


def _without_proton(graph):
    """Enumerate exact, reversible removal of a single heteroatom proton."""
    original = Chem.MolFromSmiles(graph)
    yield graph, 0
    for a in original.GetAtoms():
        if a.GetAtomicNum() not in (7, 8) or a.GetFormalCharge() != 1 or a.GetTotalNumHs() < 1:
            continue
        target = Chem.RWMol(original)
        atom = target.GetAtomWithIdx(a.GetIdx())
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(a.GetTotalNumHs() - 1)
        atom.SetFormalCharge(0)
        with rdBase.BlockLogs():
            if Chem.SanitizeMol(target, catchErrors=True):
                continue
            variant = Chem.MolToSmiles(target)
            atom.SetFormalCharge(1)
            atom.SetNumExplicitHs(a.GetTotalNumHs())
            if not Chem.SanitizeMol(target, catchErrors=True) and Chem.MolToSmiles(target) == graph:
                yield variant, -1


@lru_cache(None)
def _optional_forms(graph, inventory):
    """Explicit optional phosphorylation: require *both* concrete molecules.

    An unbound R in an arbitrary family never licenses a hydrogen substitution.
    The same verified core, including its stereo, must produce both AGD forms.
    """
    if not graph.startswith("*O") or graph.count("*") != 1:
        return None
    choices = []
    for variant, delta in _without_proton(graph):
        core = Chem.MolFromSmiles(variant)
        star = next(a for a in core.GetAtoms() if a.GetAtomicNum() == 0)
        if star.GetNeighbors()[0].GetAtomicNum() != 8:
            continue
        alternatives = []
        for prefix, piece in (("", "*[H]"), ("[O-]P(=O)([O-])", "*P(=O)([O-])[O-]")):
            if not variant.startswith("*O"):
                break
            mol = Chem.MolFromSmiles(prefix + variant[1:])
            if not mol or (target := Chem.MolToSmiles(mol)) not in inventory:
                break
            alternatives.append((target, [[piece, 8, "", []]]))
        if len(alternatives) == 2:
            choices.append((variant, delta, alternatives))
    return choices[0] if len(choices) == 1 else None


def _move_protons(terms, proton, changes):
    """Operate on the original participant's side, never across a membrane."""
    delta = {int(role): Fraction(q) for role, q in changes.items() if Fraction(q)}
    result = []
    for mid, role, q in terms:
        if mid == proton:
            q += delta.pop(role, 0)
        if q:
            result.append((mid, role, q))
    result.extend((proton, role, delta[role]) for role in sorted(delta))
    return result


def recover_inputs(base, stage, threads):
    """Keep the traced source values immutable; project only proven changes."""
    original = list(_rows(base / "trace/missing_terms.tsv"))
    templates = _patterns(original)
    restored = {r["compound_id"]: r for r in _rows(stage / "sources/compound_evidence.tsv")
                if r["outcome"] == "restored_generic_graph"}
    for r in original:
        if r["compound_id"] in restored:
            evidence = restored[r["compound_id"]]
            if (r["smiles"] or r["formula"] != evidence["recovered_formula"]
                    or Fraction(r["charge"]) != Fraction(evidence["recovered_charge"])):
                raise ValueError("Recovered graph conflicts with a frozen term")
            r["smiles"] = evidence["recovered_smiles"]
    hidden = list(_rows(stage / "hidden/hidden_slots.tsv"))
    original.extend(hidden)
    _export(stage / "resolved_slots.tsv", list(original[0]), original)
    adopted = {json.loads(r["proof"])["adopted_smiles"]
               for r in _rows(stage / "hidden/hidden_audit.tsv") if r["decision"] == "verified_proton_form"}
    new = (_patterns(original) | adopted) - templates
    targets = {r["smiles"] for r in _rows(stage / "molecules.tsv") if r["status"] == "ok"}
    return dict(extra_templates=len(new), extra_cuts=_append(stage / "cuts.tsv", new, targets, threads))


class RecoveredExpansion(Expansion):
    """Replay only independently evidenced changes. Original terms remain immutable."""

    def __init__(self, db, stage, base):
        super().__init__(db, stage)
        self.stage, self.db = stage, db
        self.sources = {cid: (f, z, g) for cid, f, z, g in db.execute("""
            SELECT source_id,json_extract(decision,'$.source_formula'),
                   json_extract(decision,'$.source_charge'),json_extract(decision,'$.source_smiles')
            FROM modelseed_compound_intake""")}
        self.inventory = frozenset(self.by_graph)
        self.proton, = db.execute(
            "SELECT metabolite_id FROM modelseed_compound_intake WHERE source_id='cpd00067'").fetchone()
        if self.graphs[self.proton] != "[H+]":
            raise ValueError("Missing source proton identity")
        self.reserved = {}
        with closing(sqlite3.connect((base / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as old:
            prior = defaultdict(list)
            for child, mid, role, q in old.execute("""
                    SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term
                    JOIN reaction ON reaction.id=reaction_id
                    WHERE json_extract(annotations,'$.generic_derived')=1 ORDER BY reaction_id,slot"""):
                prior[child].append((mid, role, Fraction(q)))
            for child, terms in prior.items():
                self.terms[child] = terms
                self.reserved[self.key(terms)] = child
            self.before = set(old.execute("SELECT parent_id,child_id FROM generic_instance"))
        if len(self.reserved) != len(prior):
            raise ValueError("Duplicate legacy equations")
        self.baseline = {r["reaction_id"]: r for r in _rows(base / "decisions.tsv")}
        self.changes = {}
        for path in ("corrections.tsv", "hidden_corrections.tsv"):
            for row in _rows(stage / "residual" / path):
                rid = row["reaction_id"]
                if rid in self.changes or row["proton_id"] != self.proton:
                    raise ValueError("Conflicting form corrections")
                self.changes[rid] = row
        self.hidden = {(r["reaction_id"], r["slot"]): r for r in _rows(stage / "hidden/hidden_audit.tsv")}
        self.rejected = defaultdict(Counter)
        for r in _rows(stage / "hidden/hidden_rejected.tsv"):
            self.rejected[r["reaction_id"]][r["decision"]] += 1
        self.restored = {r["compound_id"] for r in _rows(stage / "sources/compound_evidence.tsv")
                         if r["outcome"] == "restored_generic_graph"}
        self.gaps.clear()
        for row in _rows(stage / "resolved_slots.tsv"):
            self.gaps[row["reaction_id"]].append(row)
        self.parents_path = stage / "affected.tsv"
        parents = []
        for rid, rows in sorted(self.gaps.items()):
            source, = {r["source_id"] for r in rows}
            ecs = [ec for ec, in db.execute(
                "SELECT DISTINCT ec FROM reaction_ec_evidence WHERE reaction_id=? ORDER BY ec", (rid,))]
            causes = "+".join(sorted({r["kind"] for r in rows}))
            parents.append(dict(reaction_id=rid, source_id=source, causes=causes, ec=";".join(ecs)))
        _export(self.parents_path, parents[0].keys(), parents)
        self.reasons = {}

    def _source_guard(self, parent):
        """Require a balanced original and corroborate all adopted fixed graphs."""
        from .agd_formula_residual import _form
        from .agd_formula_trace import _signed_slots
        from .agd_formula_join import balance

        rid = parent["reaction_id"]
        source, = self.db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                  (parent["source_id"],)).fetchone()
        projected = _signed_slots(json.loads(source), [
            (i, m, role, str(q)) for i, (m, role, q) in enumerate(self.terms[rid])])
        variable = {r["compound_id"] for r in self.gaps[rid]}
        raw, errors, local = [], {}, Counter()
        for (mid, role), terms in projected.items():
            for cid, _, q in terms:
                f, z, graph = self.sources[cid]
                if z in ("", "null", "10000000", None) or f in ("", "null", None):
                    errors[cid] = "missing_composition"
                    continue
                raw.append((f, z, Fraction(q)))
                if cid in variable:
                    continue
                status, edit = _form(graph, self.graphs[mid], f, z)
                if status != "identical" and not edit:
                    errors[cid] = status
                if edit:
                    local[role] -= Fraction(q) * sum(a[-1] for a in edit["forward"])
        if errors:
            return "unverified_source_identity", errors
        if residual := balance(raw):
            return "source_imbalance", residual
        expected = json.loads(self.changes[rid]["adjustments"]) if rid in self.changes else {}
        if {str(k): str(v) for k, v in local.items() if v} != expected:
            return "unverified_local_form", dict((k, str(v)) for k, v in local.items())
        return None

    def evaluate(self, parent):
        rid = parent["reaction_id"]
        original = self.gaps[rid]
        self.gaps[rid] = [dict(r) for r in original]
        try:
            status, detail, accepted = self._resolve(parent)
            if accepted and (issue := self._source_guard(parent)):
                return issue[0], issue[1], {}
            return status, detail, accepted
        finally:
            self.gaps[rid] = original

    def _resolve(self, parent):
        from rdkit.Chem.rdMolDescriptors import CalcMolFormula

        rid = parent["reaction_id"]
        rows = self.gaps[rid]
        changes = Counter()
        basis = []
        overrides = {}
        if parent["causes"] != "R":
            return super().evaluate(parent)
        if rid in self.rejected:
            return "hidden_identity_conflict", self.rejected[rid], {}
        if rid in self.changes:
            correction = self.changes[rid]
            if correction["source_id"] != parent["source_id"]:
                raise ValueError("Incorrect source for acid-base correction")
            for role, change in json.loads(correction["adjustments"]).items():
                changes[int(role)] += Fraction(change)
            if changes:
                basis.append("verified_fixed_protonation")
        for r in rows:
            slot = int(r["slot"])
            mid, role, q = self.terms[rid][slot]
            if (mid, role, q) != (r["metabolite_id"], int(r["role"]), Fraction(r["coefficient"])):
                raise ValueError(f"R slot disagrees with AGD: {rid}/{slot}")
            if r["compound_id"] in self.restored:
                basis.append("external_template")
            if (rid, r["slot"]) in self.hidden:
                raw = self.hidden[rid, r["slot"]]
                basis.append("hidden_R")
                if raw["decision"] == "verified_proton_form":
                    edit = json.loads(raw["proof"])
                    changes[role] -= q * (Fraction(edit["adopted_charge"]) - Fraction(r["charge"]))
                    r.update(formula=edit["adopted_template"], charge=str(edit["adopted_charge"]),
                             smiles=edit["adopted_smiles"])
                    basis.append("verified_template_protonation")
            # Require explicit optional-group notation, not an EC or an enzyme list.
            if re.search(r"(?:-P-OR-NOP$|\(P\)[A-Za-z+]*$)", r["source_name"]):
                _, graph = pattern(r["smiles"], r["formula"], r["charge"])
                optional = _optional_forms(graph, self.inventory)
                if optional:
                    variant, delta, hits = optional
                    updated = Chem.MolFromSmiles(variant)
                    formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(updated)).replace("*", "R")
                    r.update(formula=formula, charge=str(Chem.GetFormalCharge(updated)), smiles=variant)
                    changes[role] -= q * delta
                    overrides[variant] = hits
                    basis.append("explicit_optional_phosphate")
        applied = {str(k): str(v) for k, v in sorted(changes.items()) if v}
        self.reasons[rid] = dict(basis=sorted(set(basis)), local_protons=applied)
        matches = ChainMap(overrides, self.matches) if overrides else self.matches
        return super().evaluate(parent, adjust=lambda ts: _move_protons(ts, self.proton, changes),
                                matches=matches)

    def proof(self, pid):
        return self.reasons[pid]

    def finalize(self, db):
        current = set(db.execute("SELECT parent_id,child_id FROM generic_instance"))
        db.execute("""CREATE TABLE generic_retraction(
            parent_id TEXT NOT NULL REFERENCES reaction,child_id TEXT NOT NULL,
            reason TEXT NOT NULL, PRIMARY KEY(parent_id,child_id))""")
        retired = []
        for p, c in sorted(self.before - current):
            outcome, detail = db.execute("SELECT outcome,detail FROM formula_decision WHERE reaction_id=?",
                                         (p,)).fetchone()
            if outcome not in {"unverified_source_identity", "unverified_local_form", "source_imbalance"}:
                conflicts = {k for k in json.loads(detail) if k.startswith("scope_")}
                if not conflicts:
                    raise ValueError(f"Unexplained loss of R2 link {p}/{c}")
                outcome = ";".join(sorted(conflicts))
            retired.append(dict(parent_id=p, child_id=c, reason=outcome, detail=detail))
            db.execute("INSERT INTO generic_retraction VALUES (?,?,?)", (p, c, outcome))
        _export(self.stage / "retractions.tsv", ["parent_id", "child_id", "reason", "detail"], retired)
        db.execute("""CREATE TABLE formula_alternative(
            reaction_id TEXT PRIMARY KEY REFERENCES reaction,
            source_id TEXT NOT NULL, target_id TEXT NOT NULL REFERENCES reaction,
            witness TEXT NOT NULL, signed_scale TEXT NOT NULL,
            evidence TEXT NOT NULL CHECK(json_valid(evidence)))""")
        for r in _rows(self.stage / "residual/existing_reuse.tsv"):
            db.execute("INSERT INTO formula_alternative VALUES (?,?,?,?,?,?)", tuple(
                r[k] for k in ("reaction_id", "source_id", "target_id", "witness", "signed_scale", "evidence")))
        db.execute("""CREATE TABLE formula_recovery(
            reaction_id TEXT PRIMARY KEY REFERENCES formula_decision,
            prior_outcome TEXT NOT NULL, prior_children INTEGER NOT NULL,
            applied TEXT NOT NULL CHECK(json_valid(applied)))""")
        rows, gain, remaining, affected = [], Counter(), Counter(), Counter()
        for pid, status, n in db.execute("SELECT reaction_id,outcome,child_count FROM formula_decision"):
            old = self.baseline.get(pid, {})
            prior, count = old.get("outcome", "hidden_R"), int(old.get("child_count", 0))
            changes = self.reasons.get(pid, {})
            rows.append((pid, prior, count, json.dumps(changes, sort_keys=True)))
            if not count and n:
                gain[prior] += 1
            if not n and old:
                remaining[status] += 1
            if n:
                affected.update(changes.get("basis", ()))
        db.executemany("INSERT INTO formula_recovery VALUES (?,?,?,?)", rows)
        return dict(previous_links=len(self.before), retained_links=len(current & self.before),
                    incremental_links=len(current - self.before), new_parents_by_prior=dict(gain),
                    still_unresolved_in_R2_cohort=dict(remaining), overlapping_repair_types=dict(affected),
                    alternative_equations=db.execute("SELECT count(*) FROM formula_alternative").fetchone()[0])

_REASON = {
    "unverified_source_identity": "固定参与物在源库与AGD间的具体形式未互证",
    "source_imbalance": "原始式失衡，不能以采用式偶然配平代替证据",
    "unverified_local_form": "不同区室的质子变化未获独立确认",
    "invalid_generic_structure": "泛结构缺失、连接位不明或图与原式冲突",
    "generic_imbalance": "采用明确来源的换形后，元素、电荷或R计量仍不平",
    "no_concrete_match": "至少一项在已核验的AGD具体结构中无对应物",
    "no_consistent_fragments": "各端有匹配，但不能同时满足取代基、位点与计量",
    "unverified_fixed_structure": "固定参与物的结构或立体构型未核准",
    "hidden_identity_conflict": "源R槽与采用式身份存在未解决冲突",
    "rejected_assignments": "组合未通过类别、位点或唯一性核验",
    "non_R_gap:blank": "源式空白，未能确认具体组成",
    "non_R_gap:X": "X占位，缺具体结构",
    "non_R_gap:R+blank": "存在R且另有空白式",
    "non_R_gap:R+X": "存在R且另有X占位",
    "instantiated": "已取得具体子式，继承关系只供注释",
    "merged_generic_slot": "多个源槽合并后无法唯一归属",
}

_VERDICT = {
    "incomplete_source": "源组成或电荷未知",
    "already_unbalanced_source": "原始方程已失衡",
    "source_and_mapping_residuals": "原始式已失衡且导入后净差改变",
    "verified_local_proton_form": "已复核同区室质子化换形",
    "unverified_fixed_graph": "原式守恒，换形的结构证据不足",
    "nonproton_form_change": "原式守恒，采用值非单纯质子变化",
}


def ledger(master, stage):
    """One denominator per imported representative, including overlapping issues."""
    slots = defaultdict(list)
    for r in _rows(stage / "resolved_slots.tsv"):
        slots[r["reaction_id"]].append(r)
    blocked = defaultdict(list)
    for r in _rows(stage / "hidden/hidden_rejected.tsv"):
        blocked[r["reaction_id"]].append(r["compound_id"] + ":" + r["decision"])
    residual = {r["reaction_id"]: r for r in _rows(stage / "residual/residual.tsv")}
    source = {r["compound_id"]: r for r in _rows(stage / "sources/compound_evidence.tsv")}
    specs = {r["metabolite_id"]: r["status"] for r in _rows(stage / "molecules.tsv")}
    counters = Counter()
    with closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db, (
            stage / "来源与处理逐条对照.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        terms = defaultdict(list)
        for rid, mid, name in db.execute("""
                SELECT t.reaction_id,m.id,m.name FROM reaction_term t JOIN metabolite m ON m.id=t.metabolite_id
                JOIN formula_decision d USING(reaction_id) ORDER BY t.reaction_id,t.slot"""):
            if mid in specs and specs[mid] != "ok":
                terms[rid].append((mid, name, specs[mid]))
        writer = csv.writer(stream)
        writer.writerow(["AGD编号", "ModelSEED编号", "名称", "类别", "接入时状态", "原始方程", "上版结果",
                         "上版子式数", "本版子式数", "本版结论", "独立完整式AGD编号", "参与物原式",
                         "固定参与物结构问题", "隐藏槽拒绝原因", "差额来源（处理前）", "源式差额",
                         "采用式差额", "采用的换形与定位", "本版判定细节"])
        for rid, sid, name, part, intake, equation, prior, n0, n, status, info, applied, target in db.execute("""
                SELECT r.id,i.source_id,r.name,r.partition,i.outcome,json_extract(i.details,'$.source_equation'),
                    v.prior_outcome,v.prior_children,d.child_count,d.outcome,d.detail,v.applied,a.target_id
                FROM modelseed_annotation_intake i JOIN reaction r ON r.id=i.reaction_id
                LEFT JOIN formula_decision d ON d.reaction_id=r.id
                LEFT JOIN formula_recovery v ON v.reaction_id=r.id
                LEFT JOIN formula_alternative a ON a.reaction_id=r.id
                WHERE i.outcome IN ('new_independent_annotation_only','new_independent_balanced')
                ORDER BY r.id"""):
            raw = residual.get(rid, {})
            if status:
                why = _REASON[status]
            elif target:
                why = "已有独立完整式，仅作关联，不转移EC"
            elif rid in blocked:
                why = _REASON["hidden_identity_conflict"]
            elif raw:
                why = _VERDICT[raw["verdict"]]
            else:
                if intake != "new_independent_balanced":
                    raise ValueError("Unclassified source reaction " + rid)
                why = "已守恒但原库关闭"
            counters[why] += 1
            observed = set()
            sources = []
            for s in slots[rid]:
                cid = s["compound_id"]
                observed.add(s["metabolite_id"])
                result = source.get(cid, {}).get("outcome", "hidden_R")
                sources.append(f"{cid} {s['source_name']} [{s['formula_raw']}] {result}")
            other = [f"{m} {label}: {issue}" for m, label, issue in terms[rid] if m not in observed]
            writer.writerow([rid, sid, name, part, intake, equation, prior, n0, n, why, target,
                             "; ".join(sources), "; ".join(other), "; ".join(blocked[rid]),
                             _VERDICT.get(raw.get("verdict")), raw.get("source_residual"),
                             raw.get("adopted_residual"), applied, info])
    return dict(counters)


def build(root, base, destination, threads=4):
    """Publish only after two independent whole-catalogue readbacks."""
    from functools import partial
    from .agd_formula_hidden import audit_hidden
    from .agd_formula_lineage import verify_lineage
    from .agd_formula_release import publish
    from .agd_formula_residual import audit_residual
    from .agd_formula_route import audit_route
    from .agd_formula_sources import audit_sources
    from .agd_formula_trace import trace
    from .agd_formula_usability import audit_usability

    root, base, destination = map(lambda p: Path(p).resolve(), (root, base, destination))
    if destination.exists():
        raise FileExistsError(destination)
    if threads < 1:
        raise ValueError("Positive thread count required")
    original = root / "var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite"
    previous = check_base(base)
    if previous["rdkit"] != rdBase.rdkitVersion:
        raise ValueError("Cannot mix cut indexes across RDKit versions")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        result = dict(release="AGD v2.7-R3", rdkit=rdBase.rdkitVersion, previous_master=_R2)
        result["trace"] = trace(root, stage / "trace")
        if result["trace"]["output_sha256"] != previous["trace"]["output_sha256"]:
            raise ValueError("Independent source trace differs from R2")
        receipt = audit_route(root, stage / "route", all_intake=True)
        result["historical_routes"] = receipt["affected_parents"]
        audit_sources(root, base, stage / "sources")
        audit_hidden(root, base, stage / "hidden")
        audit_residual(root, base, stage / "residual")
        result["scan"] = extend_inventory(base, stage, threads)
        result["scan"].update(recover_inputs(base, stage, threads))
        result.update(publish(original, stage, engine_type=partial(RecoveredExpansion, base=base)))
        master = stage / "alphagem_master.sqlite"
        result["lineage"] = verify_lineage(base, master)
        result["intake"] = ledger(master, stage)
        if sum(result["intake"].values()) != result["historical_routes"]:
            raise ValueError("Missing intake decisions")
        audit = audit_usability(root, master, stage / "usability")
        if (audit["all"]["reactions"] != result["annotation"]["equations_total"]
                or audit["derived"]["balanced_nonzero"] != result["verification"]["new_reactions"]):
            raise ValueError("Model scope or balance review failed")
        if file_sha256(original) != result["trace"]["input_sha256"][original.name]:
            raise ValueError("Frozen database changed during build")
        check_base(base)
        result["output_sha256"] = {p.relative_to(stage).as_posix(): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
        stage.rename(destination)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--base", type=Path, required=True, help="Frozen R2 snapshot directory")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    result = build(args.resource_root, args.base, args.output, args.threads)
    print(json.dumps(result["lineage"], indent=2))


if __name__ == "__main__":
    main()
