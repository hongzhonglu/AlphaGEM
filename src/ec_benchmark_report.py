"""Post hoc coverage only: historical PLM hits never enter the new annotation pipeline."""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path

from openpyxl import load_workbook

from .ec_specificity import SOURCE_WEIGHTS, content_digest, file_digest, gene_id, read_sequences


_GAPS = {"annotation_only", "transport", "closed", "chemically_excluded", "no_specific_equation"}


def _read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _rows(path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t" if path.suffix == ".tsv" else ",")


def _write(path, rows):
    with path.open("x", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def _labels(path, normalize):
    """Keep unlabelled accessions distinct from absent or retired accessions."""
    output = {}
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            output[row["Entry"]] = {code for raw in row["EC number"].split(";")
                                    if (code := normalize(raw.strip()))}
    return output


def _historical(work, selected):
    # Read original reference IDs, never reverse-map the lossy single Rhea cell.
    book = load_workbook(work / f"{work.name}_rheaid_plmsearch.xlsx", read_only=True)
    hits = defaultdict(set)
    try:
        data = book.active.values
        keys = next(data, ())
        if not {"ID", "Query"} <= set(keys):
            if selected or next(data, None) is not None:
                raise ValueError(f"Missing historical PLM source IDs in {work.name}")
            return hits
        i, j = keys.index("ID"), keys.index("Query")
        for row in data:
            gene = gene_id(row[j])
            if gene in selected:
                hits[gene].add(str(row[i] or "").strip())
    finally:
        book.close()
    return hits


def _project(accessions, labels):
    codes = set()
    missing = incomplete = 0
    for accession in accessions:
        if accession not in labels:
            missing += 1
        elif not labels[accession]:
            incomplete += 1
        else:
            codes.update(labels[accession])
    return codes, missing, incomplete


def _verify_inputs(folder, targets, exclude, info, manifest):
    report = _read(folder / "report.json")
    outputs = {name: file_digest(folder / name) for name in
               ("function_scores.tsv", "protein_ec_evidence.tsv", "function_scores.xlsx")}
    if report.get("ko_supplement") == "enabled":
        outputs["eggnog_ko.tsv"] = file_digest(folder / "eggnog_ko.tsv")
    if report.get("refresh_enabled"):
        for name in ("ec_refresh.tsv", "ec_refresh.json"):
            outputs[name] = file_digest(folder / name)
    search = {name: file_digest(folder / name) for name in
              ("plmsearch_ec.tsv", "plmsearch_ec_hits.tsv")}
    binding = dict(manifest=file_digest(folder / "plmsearch_ec_manifest.json"),
                   plmsearch=search["plmsearch_ec.tsv"], hits=search["plmsearch_ec_hits.tsv"])
    if (outputs != report["outputs_sha256"] or search != manifest["files"]
            or not binding.items() <= report["input_sha256"].items()):
        raise ValueError(f"Benchmark file digest mismatch: {folder}")
    scoring = {k: report[k] for k in ("schema", "threshold", "weights", "clean_strict_threshold")}
    scoring.update({name: digest for name, digest in outputs.items() if name.endswith((".tsv", ".json"))})
    inputs = info["inputs"]
    if "activity" in inputs and inputs["activity"]["evidence_sha256"] != file_digest(folder / "activity_evidence.tsv"):
        raise ValueError("Benchmark activity evidence digest mismatch")
    if (inputs["mapping_sha256"] != file_digest(folder / "ec_reaction_mapping.tsv")
            or inputs["prescore_sha256"] != content_digest(scoring)
            or inputs["search_sha256"] != content_digest(manifest)):
        raise ValueError(f"Benchmark input digest mismatch: {folder}")
    if (info["schema"] != "agd-ec-coverage-report-v1" or info["inference_run"] is not False
            or manifest["schema"] != "plmsearch-ec-v1" or manifest["status"] != "completed"
            or manifest["exclude_self"] is not exclude or manifest["targets_sha256"] != content_digest(targets)
            or report["schema"] != "ec-prescore-v1" or report["plm_binding"] != "verified"
            or report["target_ids_sha256"] != content_digest(sorted(targets))
            or report["reference_sha256"] != manifest["reference_sha256"]
            or report["plm_release"] != manifest["release"] or report["plm_threshold"] != manifest["threshold"]
            or report["weights"] != SOURCE_WEIGHTS or report["clean_strict_threshold"] != 0.7
            or info["threshold"] != 0.4 or report["threshold"] != info["threshold"]
            or info["scores"] != report["counts"] or info["search"] != manifest["counts"]
            or info["scores"]["targets"] != len(targets) or info["search"]["targets"] != len(targets)):
        raise ValueError(f"Unexpected control, cohort, counts or threshold: {folder}")


def _verify_request(folder, targets, info, links):
    request = _read(folder / "ezs_request.json")
    digest = request.pop("request_sha256")
    if (request["schema"] != "agd-ec-handoff-v1" or request["inputs"] != info["inputs"]
            or digest != info["request_sha256"] or digest != content_digest(request)):
        raise ValueError(f"Unverified request digest or inputs: {folder}")
    expected = [dict(gene_id=g, reaction_id=r, ecs=sorted(ecs))
                for (g, r), ecs in sorted(links.items())]
    genes = {g for g, _ in links}
    reactions = {r for _, r in links}
    if (request["assignments"] != expected or request["reactions"].keys() != reactions
            or not all(request["reactions"].values())
            or request["sequences"] != {g: targets[g] for g in genes}
            or info["status"] != ("prepared" if links else "nothing_to_score")
            or info["gene_reactions"] != len(links) or info["distinct_mapped_genes"] != len(genes)
            or info["distinct_reactions"] != len(reactions)
            or info["before_dedup"] != sum(map(len, links.values()))):
        raise ValueError(f"Mapping/request discrepancy: {folder}")


def _run(folder, targets, exclude, versions):
    """Require the exact submitted cohort, including genes with zero EC calls."""
    info = _read(folder / "coverage_report.json")
    manifest = _read(folder / "plmsearch_ec_manifest.json")
    _verify_inputs(folder, targets, exclude, info, manifest)
    scores = {}
    for row in _rows(folder / "function_scores.tsv"):
        key = row["gene_id"], row["ec"]
        score = float(row["score"])
        if (key in scores or key[0] not in targets or row["passed"] != str(score >= 0.4)
                or not 0 < score <= 0.8):
            raise ValueError(f"Invalid or duplicate score: {folder}, {key}")
        scores[key] = (score, row["sources"])
    passed = {key for key, (score, _) in scores.items() if score >= 0.4}
    mapped, gaps, links = Counter(), {}, defaultdict(set)
    for row in _rows(folder / "ec_reaction_mapping.tsv"):
        key = row["gene_id"], row["ec"]
        rid, basis, result = row["reaction_id"], row["basis"], row["result"]
        if (key not in passed or scores[key] != (float(row["score"]), row["sources"])
                or key in gaps):
            raise ValueError(f"Invalid or conflicting mapping: {folder}, {key}")
        if result == "retrieved":
            if not rid.strip() or not basis.strip() or key[1] in links[key[0], rid]:
                raise ValueError(f"Invalid or duplicate reaction mapping: {folder}, {key}, {rid}")
            links[key[0], rid].add(key[1])
            mapped[key] += 1
        elif result in _GAPS and not rid and not basis and key not in mapped:
            gaps[key] = result
        else:
            raise ValueError(f"Unknown or conflicting mapping result: {folder}, {key}, {result}")
    if (mapped.keys() | gaps.keys() != passed or len(mapped) != info["mapped_gene_ec"]
            or dict(Counter(gaps.values())) != info["unmapped_gene_ec"]
            or len({ec for _, ec in passed}) != info["distinct_passed_ec"]
            or len({ec for _, ec in mapped}) != info["distinct_mapped_ec"]
            or len(scores) != info["scores"]["gene_ec"]
            or len(passed) != info["scores"]["passed_gene_ec"]):
        raise ValueError(f"Score/mapping discrepancy: {folder}")
    _verify_request(folder, targets, info, links)
    versions.add((manifest["release"], manifest["reference_sha256"], manifest["threshold"],
                  info["inputs"]["index_sha256"]))
    return scores, mapped, info


def _plm(scores):
    return {key for key, (_, sources) in scores.items() if "plmsearch" in sources.split(";")}


def _changes(previous, current):
    return dict(old=len(previous), new=len(current), shared=len(previous & current),
                gained=len(current - previous), lost=len(previous - current))


def _fraction(numerator, denominator):
    return numerator / denominator if denominator else None


class _Coverage:
    """Union accessions and normalized ECs globally, keeping target IDs local to each archive."""

    def __init__(self):
        self.old_refs, self.new_refs, self.new_ec = set(), set(), set()
        self.passed_ec, self.mapped_ec = set(), set()
        self.counts = Counter()

    def add(self, targets, old, hits, scores, mapped):
        # Historical hits may include the supplemented pilot. Select the submitted genes only.
        for gene in targets:
            self.old_refs.update(old.get(gene, ()))
        for hit in hits:
            if hit["gene_id"] not in targets or not hit["reference_id"].strip():
                raise ValueError("Invalid target or reference in PLMSearch hits")
            self.new_refs.add(hit["reference_id"])
        self.new_ec.update(ec for _, ec in _plm(scores))
        passed = {key for key, (score, _) in scores.items() if score >= 0.4}
        self.passed_ec.update(ec for _, ec in passed)
        self.mapped_ec.update(ec for _, ec in mapped)
        self.counts.update(targets=len(targets), passed_genes=len({g for g, _ in passed}),
                           mapped_genes=len({g for g, _ in mapped}),
                           passed_gene_ec=len(passed), mapped_gene_ec=len(mapped))

    def summary(self, labels):
        old_ec, _, _ = _project(self.old_refs, labels)
        lost = self.old_refs - self.new_refs
        _, missing, incomplete = _project(lost, labels)
        return dict(**self.counts, references=_changes(self.old_refs, self.new_refs),
                    plm_ec=_changes(old_ec, self.new_ec),
                    lost_reference_sources=dict(absent=missing, no_valid_ec=incomplete,
                                                labelled=len(lost) - missing - incomplete),
                    passed_ec=len(self.passed_ec), mapped_ec=len(self.mapped_ec),
                    gene_ec_coverage=_fraction(self.counts["mapped_gene_ec"], self.counts["passed_gene_ec"]),
                    ec_coverage=_fraction(len(self.mapped_ec), len(self.passed_ec)))


def _comparison(targets, old, labels, scores, *, projected_ec=None):
    """Hold the other three votes fixed. Old IDs are a diagnostic counterfactual only."""
    prior = set()
    counts = Counter(old_raw_genes=0, old_refs=0, missing_refs=0, incomplete_refs=0, old_projected_genes=0)
    for gene in targets:
        ids = old.get(gene, set())
        ecs, missing, incomplete = _project(ids, labels)
        prior.update((gene, ec) for ec in ecs)
        counts.update(old_raw_genes=int(bool(ids)), old_refs=len(ids), missing_refs=missing,
                      incomplete_refs=incomplete, old_projected_genes=int(bool(ecs)))
    new = _plm(scores)
    passed = {key for key, (score, _) in scores.items() if score >= 0.4}
    three = {key: round(score - (0.1 if key in new else 0), 10)
             for key, (score, _) in scores.items()}
    projected = {key for key, score in three.items() if score >= 0.4 or (score >= 0.3 and key in prior)}
    if projected_ec is not None:
        projected_ec.update(ec for _, ec in projected)
    genes = _changes({g for g, _ in projected}, {g for g, _ in passed})
    counts.update(targets=len(targets), new_genes=len({g for g, _ in new}),
                  old_projected_ec=len(prior), new_plm_ec=len(new), shared=len(prior & new),
                  old_only=len(prior - new), new_only=len(new - prior),
                  projected_genes=genes["old"], passed_genes=genes["new"],
                  passed_gene_gain=genes["gained"], passed_gene_loss=genes["lost"],
                  projected_pass=len(projected), passed=len(passed),
                  pass_gain=len(passed - projected), pass_loss=len(projected - passed),
                  plm_decisive=sum(three[k] < 0.4 for k in passed))
    return dict(counts)


def _pilot_row(case, code, archive, old, labels, runs, self_hits):
    gene = case["蛋白编号"]
    key = gene, code
    ids = old.get(gene, set())
    prior, missing, incomplete = _project(ids, labels)
    row = dict(case=case["案例"], archive=case["归档"], gene_id=gene, parent=case["泛反应主号"],
               target_ec=code, original_direct_target=gene in archive["reused"],
               old_refs=len(ids), missing_refs=missing, incomplete_refs=incomplete,
               old_projected_ec=";".join(sorted(prior)), old_target_plm=code in prior,
               old_theoretical_ceiling=float(case["最高来源分上限"]),
               old_children=int(case["具体子式数"]), same_sequence_record=case["目标同序列子式记录"],
               self_accession=self_hits["same_accession"], same_sequence=self_hits["identical"],
               same_model_input=self_hits["same_model_input"])
    for mode, (scores, mapped, _) in runs.items():
        score, sources = scores.get(key, (0, ""))
        status = ("目标EC无票" if not score else "低于0.4" if score < 0.4 else
                  "可检索" if mapped[key] else "无具体方程")
        fields = dict(plm="plmsearch" in sources.split(";"), score=score, sources=sources,
                      passed=score >= 0.4, equations=mapped[key], status=status,
                      passed_ec=";".join(sorted(ec for (g, ec), (s, _) in scores.items()
                                                if g == gene and s >= 0.4)))
        row.update({f"{mode}_{name}": value for name, value in fields.items()})
    row["self_dependent"] = row["all_passed"] and not row["exclude_passed"]
    return row


def _validate_cohort(tag, cohort, cases, original):
    genes = cohort["cases"].keys()
    if (sorted(cohort["reused"]) != sorted(genes & original.keys())
            or sorted(cohort["recalculated"]) != sorted(genes - original.keys())):
        raise ValueError(f"Pilot partition disagrees with original worklist: {tag}")
    for gene, case_id in cohort["cases"].items():
        case = cases[case_id]
        if case["归档"] != tag or case["蛋白编号"] != gene:
            raise ValueError(f"Mismatched pilot case: {case_id}, {tag}, {gene}")


def _pilot(work, cohort, cases, codes, pilot, output, old, labels, normalize, versions, coverage):
    targets = read_sequences(pilot / work.name / f"{work.name}_homoleft.fasta")
    if work.name != cohort["name"] or targets.keys() != cohort["cases"].keys():
        raise ValueError(f"Pilot worklist changed: {work.name}")
    runs, self_hits = {}, defaultdict(Counter)
    for mode in ("all", "exclude"):
        folder = output / "pilot" / mode / work.name
        runs[mode] = _run(folder, targets, mode == "exclude", versions)
        hits = list(_rows(folder / "plmsearch_ec_hits.tsv"))
        scores, mapped, _ = runs[mode]
        coverage[mode].add(targets, old, hits, scores, mapped)
        for hit in hits:
            flags = {k: int(hit[k]) for k in ("same_accession", "identical", "same_model_input")}
            if mode == "exclude" and any(flags.values()):
                raise ValueError(f"Self hit survived exclusion: {folder}")
            self_hits[hit["gene_id"], normalize(hit["ec"])].update(flags)
    if not _plm(runs["exclude"][0]) <= _plm(runs["all"][0]):
        raise ValueError("Exclusion introduced new PLM EC calls")
    for gene, case_id in cohort["cases"].items():
        case = cases[case_id]
        ec_set = codes[case["泛反应主号"].split(":")[-1]]
        if len(ec_set) != 1 or None in ec_set:
            raise ValueError(f"Ambiguous pilot label: {case_id}")
        ec, = ec_set
        yield _pilot_row(case, ec, cohort, old, labels, runs, self_hits[gene, ec])


def _pilot_counts(rows):
    result = dict(cases=len(rows), reused=sum(r["original_direct_target"] for r in rows),
                  prior_plm=sum(r["old_target_plm"] for r in rows),
                  missing_projection=sum(not r["old_projected_ec"] for r in rows),
                  self_dependent=sum(r["self_dependent"] for r in rows))
    for mode in ("all", "exclude"):
        passed = [r for r in rows if r[f"{mode}_passed"]]
        reused = sum(r["original_direct_target"] for r in passed)
        result[mode] = dict(target_plm=sum(r[f"{mode}_plm"] for r in rows),
                            any_pass=sum(bool(r[f"{mode}_passed_ec"]) for r in rows),
                            target_pass=len(passed), reused_target_pass=reused,
                            recalculated_target_pass=len(passed) - reused,
                            target_mapped=sum(bool(r[f"{mode}_equations"]) for r in rows),
                            status=dict(Counter(r[f"{mode}_status"] for r in rows)))
    result["old_only"] = sum(r["old_target_plm"] and not r["all_plm"] for r in rows)
    result["new_only"] = sum(r["all_plm"] and not r["old_target_plm"] for r in rows)
    return result


def _ratio(numerator, denominator):
    value = _fraction(numerator, denominator)
    return "无分母" if value is None else f"{numerator:,}/{denominator:,}（{value:.2%}）"


def _coverage_tables(coverage):
    groups = (("archives", "18 档常规"), ("all", "100 例常规"), ("exclude", "100 例排自比"))
    lines = [
        "## PLMSearch 独立命中与变化", "",
        "每组跨档合并后，参考蛋白按 Swiss-Prot 登录号去重，规范 EC 按编号去重。"
        "旧 EC 来自历史命中的当前标签投影。100 例两行使用同一历史基准，仅新搜索区分是否排自比。", "",
        "| 范围 | 统计单位 | 旧 | 新 | 共有 | 新增 | 失去 |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    for key, label in groups:
        for field, unit in (("references", "参考蛋白"), ("plm_ec", "规范 EC")):
            c = coverage[key][field]
            lines.append(f"| {label} | {unit} | {c['old']:,} | {c['new']:,} | {c['shared']:,} | "
                         f"{c['gained']:,} | {c['lost']:,} |")
    lost = coverage["archives"]["lost_reference_sources"]
    lines += [
        "", f"18 档旧有新无的参考编号中，{lost['absent']:,} 个不在当前 EC 来源表，"
        f"{lost['no_valid_ec']:,} 个没有可用规范 EC，另 {lost['labelled']:,} 个在来源表有标签。"
        "来源表有标签不等于实际搜索库包含该序列，不能据此归因为阈值过滤。", "",
        "## 0.4 过线与 AGD 检索覆盖率", "",
        "按四工具合计分统计所有 EC。目标蛋白按归档和蛋白编号去重，蛋白–EC 对再区分规范 EC。"
        "至少有一个具体式即计可检索。100 例此处包含非目标 EC，与上面的指定 EC 统计口径不同。", "",
        "| 范围 | 过线蛋白/提交蛋白 | 可检索蛋白/过线蛋白 | 可检索蛋白–EC 对/过线对 | 可检索规范 EC/过线规范 EC |",
        "|---|---:|---:|---:|---:|",
    ]
    for key, label in groups:
        c = coverage[key]
        lines.append(f"| {label} | {_ratio(c['passed_genes'], c['targets'])} | "
                     f"{_ratio(c['mapped_genes'], c['passed_genes'])} | "
                     f"{_ratio(c['mapped_gene_ec'], c['passed_gene_ec'])} | "
                     f"{_ratio(c['mapped_ec'], c['passed_ec'])} |")
    return lines + [""]


def _report(data):
    p, a = data["pilot"], data["archives"]
    codes = data["coverage"]["archives"]["passed_ec_change"]
    lines = [
        "# EC 前置评分覆盖核查", "",
        f"参考范围：{data['reference_label']}（{data['release']}）。"
        "这里只核查来源投票和 AGD 方程检索，没有运行 EZSpecificity，也不代表准确率、GPR 或生长表现。", "",
        "## 冻结的 100 例", "",
        f"以历史泛反应的唯一核实 EC 为比较目标。{p['reused']} 例在原直接注释工作单中，"
        f"另 {p['cases']-p['reused']} 例补做直接注释，两组均计入分母，未回填到 18 份生产归档。"
        "这些病例按泛反应检索条件选取，不是独立真值集。", "",
        "| PLMSearch 工况 | 目标 EC 有 PLM 票 | 任意 EC 过线 | 目标 EC 过线 | 原工作单目标 EC 过线 | 补录目标 EC 过线 | 目标 EC 可查方程 |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for mode, label in (("all", "常规"), ("exclude", "排自比")):
        row = p[mode]
        lines.append(f"| {label} | {row['target_plm']} | {row['any_pass']} | "
                     f"{row['target_pass']} | {row['reused_target_pass']}/{p['reused']} | "
                     f"{row['recalculated_target_pass']}/{p['cases']-p['reused']} | {row['target_mapped']} |")
    if "cached-only-diagnostic" in data["release"]:
        lines += ["", "**受限诊断的参考库仅覆盖部分序列，与历史全库的搜索范围不同，不能据此判断新旧方法的优劣。**"]
    lines += [
        "", f"排除同编号、同全序列、同截断输入后，{p['self_dependent']} 个目标 EC 不再过线。"
        "只排除 PLMSearch 的相同输入，不能消除其他工具训练集重叠。"
        f"历史命中按当前标签投影后，{p['prior_plm']} 例覆盖目标 EC，"
        f"{p['missing_projection']} 例没有可投影 EC；旧有新无 {p['old_only']}，旧无新有 {p['new_only']}。"
        "历史反应级票数上限与当前 EC 票不同，不直接相减。详见 [逐例表](pilot100.csv)。", "",
        "## 18 份原归档", "",
        f"按各档原直接工作单固定 {a['targets']:,} 个目标。历史 PLM 命中 {a['old_raw_genes']:,} 个，"
        f"在当前 Swiss-Prot 标注中可投影 {a['old_projected_genes']:,} 个；"
        f"新 PLM 有有效 EC 的目标 {a['new_genes']:,} 个。"
        f"旧目标–参考编号中 {a['missing_refs']:,} 组在当前 EC 来源表缺失，"
        f"{a['incomplete_refs']:,} 组没有可用完整 EC。", "",
        f"按归档、目标蛋白和规范 EC 去重，旧投影 {a['old_projected_ec']:,} 组，新 PLM {a['new_plm_ec']:,} 组，"
        f"共有 {a['shared']:,} 组，旧有新无 {a['old_only']:,} 组，新有旧无 {a['new_only']:,} 组。"
        "旧编号仅作事后标签投影；若同一编号版本间序列有变化，投影不等于原注释。", "",
        f"固定其他三工具，只在统计时将 PLM 的 0.1 票换成历史投影，得到 {a['projected_pass']:,} 组过线。"
        f"实际新流程 {a['passed']:,} 组过线，其中新增 {a['pass_gain']:,} 组、失去 {a['pass_loss']:,} 组。"
        "过线状态只在其他三工具合计 0.3 分时受 PLM 票影响。"
        f"新流程中 {a['plm_decisive']:,} 组依赖 PLM 票过线，{a['mapped_gene_ec']:,} 组能查到具体式，"
        f"其余 {a['passed']-a['mapped_gene_ec']:,} 组无可检索式。"
        "旧命中不参与新评分，增减不代表对错。详见 [分归档结果](archives.csv)。", "",
        f"同一对照下，过线蛋白从 {a['projected_genes']:,} 个变为 {a['passed_genes']:,} 个"
        f"（新增 {a['passed_gene_gain']:,}，失去 {a['passed_gene_loss']:,}）；"
        f"跨档去重的过线规范 EC 从 {codes['old']:,} 个变为 {codes['new']:,} 个"
        f"（新增 {codes['gained']:,}，失去 {codes['lost']:,}）。", "",
    ]
    return "\n".join(lines + _coverage_tables(data["coverage"]))


def summarize(root: Path, pilot: Path, output: Path, db, *, reference_label: str):
    """Consume completed, version-verified runs. Do not merge the pilot into the archives."""
    from .agd_ec_coverage import normalize_ec

    @lru_cache(maxsize=None)
    def normalize(code):
        return normalize_ec(db, code)

    benches = root / "outputs"
    pin = benches / "v2-start-20261214/index-pin.json"
    case_file = benches / "ezspecificity-pilot100-20261216/100例.csv"
    intake = _read(pilot / "intake.json")
    if file_digest(pin) != intake["index_sha256"] or file_digest(case_file) != intake["case_sha256"]:
        raise ValueError("Pilot cohort or archive index differs from frozen intake")
    cases = {row["案例"]: row for row in _rows(case_file)}
    codes = defaultdict(set)
    for parent, ec in db.execute("SELECT DISTINCT parent,ec FROM ec_trace WHERE reason='ok'"):
        codes[parent].add(normalize(ec))
    labels = _labels(root / "data_available/ec_reference/uniprot_2026_04/source.tsv.gz", normalize)
    pilot_rows, archives, versions, totals = [], [], set(), Counter()
    coverage = {mode: _Coverage() for mode in ("archives", "all", "exclude")}
    projected_ec = set()
    for tag, original in _read(pin)["models"].items():
        work = root / "working" / Path(original["file"]).parent.name
        targets = read_sequences(work / f"{work.name}_homoleft.fasta")
        cohort = intake["archives"].get(tag)
        selected = set(targets)
        if cohort:
            _validate_cohort(tag, cohort, cases, targets)
            selected.update(cohort["cases"])
        old = _historical(work, selected)
        if cohort:
            pilot_rows.extend(_pilot(work, cohort, cases, codes, pilot, output, old, labels,
                                     normalize, versions, coverage))
        folder = output / "archives" / work.name
        scores, mapped, info = _run(folder, targets, False, versions)
        coverage["archives"].add(targets, old, _rows(folder / "plmsearch_ec_hits.tsv"), scores, mapped)
        counts = _comparison(targets, old, labels, scores, projected_ec=projected_ec)
        counts.update(mapped_gene_ec=len(mapped), mapped_genes=info["distinct_mapped_genes"],
                      gene_reactions=info["gene_reactions"])
        totals.update(counts)
        archives.append(dict(archive=tag, work=work.name, **counts))
    pilot_rows.sort(key=lambda row: row["case"])
    if (len(pilot_rows) != 100 or {r["case"] for r in pilot_rows} != cases.keys()
            or len(archives) != 18 or len(versions) != 1):
        raise ValueError("Incomplete or mixed benchmark runs")
    release, ref_sha, threshold, index_sha = versions.pop()
    data = dict(reference_label=reference_label, release=release, reference_sha256=ref_sha,
                plm_threshold=threshold, index_sha256=index_sha, inference_run=False,
                coverage={mode: group.summary(labels) for mode, group in coverage.items()},
                pilot=_pilot_counts(pilot_rows), archives=dict(totals))
    data["coverage"]["archives"]["passed_ec_change"] = _changes(projected_ec, coverage["archives"].passed_ec)
    _write(output / "pilot100.csv", pilot_rows)
    _write(output / "archives.csv", archives)
    with (output / "analysis.json").open("x", encoding="utf-8") as out:
        json.dump(data, out, ensure_ascii=False, indent=2)
        out.write("\n")
    with (output / "报告.md").open("x", encoding="utf-8") as out:
        out.write(_report(data))
    return data
