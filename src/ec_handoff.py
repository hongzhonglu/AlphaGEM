"""Four EC tools → AGD equations. No direction choice or EZSpecificity inference."""

import argparse
from collections import Counter, defaultdict
import csv
from functools import partial
import json
import os
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from .ec_specificity import content_digest, file_digest, gene_id, read_sequences
from .use_plmsearch_ec import DEFAULT_REFERENCE, ROOT, search_ec


def _targets(work):
    name = work.name
    fasta = work / f"{name}.fasta"
    subset = work / f"{name}_homoleft.fasta"
    sequences = read_sequences(fasta)
    targets = read_sequences(subset)
    if not sequences or any(not seq or sequences.get(gene) != seq for gene, seq in targets.items()):
        raise ValueError("Invalid direct annotation worklist or mismatched FASTA")
    matrix = work / f"matrix_homolog{name}.xlsx"
    if matrix.exists():
        import pandas as pd
        homologs = pd.read_excel(matrix, dtype=str, keep_default_na=False).iloc[:, 2]
        if targets.keys() != sequences.keys() - {gene_id(g) for g in homologs}:
            raise ValueError("Submitted proteins disagree with the original homolog matrix")
    elif targets.keys() != sequences.keys():
        raise ValueError("A subset requires its original homolog matrix")
    return targets


def _equation(db, rid, *, activity=False):
    query = ("""
                 SELECT slot,mid,role,q,smiles FROM agd.acid_active_term t
                 JOIN agd.acid_active_compound c ON t.mid=c.id
                 WHERE equation_id=? ORDER BY slot""" if activity else """
                 SELECT slot,metabolite_id,role,coefficient,smiles
                 FROM term JOIN compound USING(metabolite_id)
                 WHERE reaction_id=? ORDER BY slot""")
    terms = [dict(slot=slot, metabolite_id=mid, role=role, coefficient=q, smiles=graph)
             for slot, mid, role, q, graph in db.execute(query, (rid,))]
    if not terms or any(not t["smiles"] for t in terms):
        raise ValueError(f"Incomplete indexed equation: {rid}")
    return terms


def _map(db, passed, targets, directory, *, additions=None):
    """One concrete request per gene × reaction; independent passing ECs stay distinct."""
    from .agd_union_interface import _APP_ID

    equations, links, options = {}, defaultdict(list), {}
    reasons = Counter()
    union = db.execute("PRAGMA application_id").fetchone()[0] == _APP_ID
    additions = additions or {}
    mapping = directory / "ec_reaction_mapping.tsv"
    with mapping.open("x", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_id", "ec", "score", "sources", "reaction_id", "basis", "result"])
        for row in passed:
            gene, ec = row["gene_id"], row["ec"]
            if gene not in targets or not 0.4 <= row["score"] <= 0.8:
                raise ValueError("Invalid prescore handoff")
            if ec not in options:
                query = ("SELECT reaction_id,basis,result FROM annotation_pair" if union else
                         "SELECT reaction_id,basis,'retrieved' FROM ec_specific")
                options[ec] = db.execute(query + " WHERE ec=? ORDER BY reaction_id", (ec,)).fetchall()
            base = [gene, ec, row["score"], ";".join(row["sources"])]
            extra = additions.get((gene, ec), [])
            pairs = options[ec] + extra
            if not pairs:
                gap = None if union else db.execute("SELECT reason FROM ec_gap WHERE ec=?", (ec,)).fetchone()
                reason = gap[0] if gap else "no_specific_equation"
                reasons[reason] += 1
                writer.writerow([*base, "", "", reason])
                continue
            statuses = {option[2] for option in pairs}
            if "retrieved" not in statuses:
                reasons[next(iter(statuses)) if len(statuses) == 1 else "no_eligible_equation"] += 1
            for rid, basis, status in pairs:
                writer.writerow([*base, rid, basis, status])
                if status != "retrieved":
                    continue
                if rid not in equations:
                    equations[rid] = _equation(db, rid, activity=(rid, basis, status) in extra)
                links[gene, rid].append(ec)
    pairs = [dict(gene_id=g, reaction_id=r, ecs=sorted(ecs))
             for (g, r), ecs in sorted(links.items())]
    return pairs, equations, dict(reasons)


def _write(path, obj):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(obj, handle, sort_keys=True, ensure_ascii=False, allow_nan=False)
        handle.write("\n")


def prepare_archive(work, db, reference, output, *, index_sha256, resource_root=ROOT,
                    exclude_self=False):
    """Check all submissions, run only EC search + scoring, publish atomically."""
    from .agd_ec_coverage import normalize_ec_reason
    from .agd_union_interface import _UNLABELLED
    from .eggnog_ko import KO_INDEX
    from .ec_refresh import DEFAULT_INDEX
    from .function_prescore import prescore

    output, work = Path(output), Path(work).resolve()
    if os.path.lexists(output):
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    targets = _targets(work)
    with TemporaryDirectory(dir=output.parent) as temp:
        search = Path(temp) / "plm"
        plm = search_ec(work, reference, search, targets=targets,
                        resource_root=resource_root, exclude_self=exclude_self)
        result = Path(temp) / "result"
        # Only legacy workbook-only archives may lack the raw mapper record.
        has_raw = os.path.lexists(work / f"test{work.name}.emapper.annotations")
        ko_enabled = has_raw or (work / "ec_fasta_manifest.json").is_file()
        ko_index = Path(resource_root) / KO_INDEX if ko_enabled else None
        meta = dict(db.execute("SELECT key,value FROM meta"))
        refresh_index = Path(resource_root) / DEFAULT_INDEX if meta.get("release") == _UNLABELLED else None
        passed = prescore(work, search, result, targets=set(targets), ko_index=ko_index,
                          refresh_index=refresh_index,
                          reference_sha256=reference.manifest["reference_sha256"],
                          plm_threshold=plm["threshold"], normalize=partial(normalize_ec_reason, db))
        if targets != _targets(work):
            raise ValueError("Direct annotation worklist changed during search")
        for file in search.iterdir():
            file.rename(result / file.name)
        scores = json.loads((result / "report.json").read_text())
        additions, activity = {}, {}
        if meta.get("release") == _UNLABELLED:
            from .agd_activity import INDEX, supplement
            additions, activity = supplement(db, Path(resource_root) / INDEX, index_sha256,
                                             reference, passed, targets, result, exclude_self)
        rows, equations, missing = _map(db, passed, targets, result, additions=additions)
        genes = sorted({row["gene_id"] for row in rows})
        # Hash the logical evidence, not Excel ZIP timestamps or temporary input paths.
        scoring = {k: scores[k] for k in ("schema", "threshold", "weights", "clean_strict_threshold")}
        scoring.update({p: file_digest(result / p) for p in scores["outputs_sha256"]
                        if p.endswith((".tsv", ".json"))})
        inputs = dict(index_sha256=index_sha256, agd_sha256=meta["agd_sha256"],
            search_sha256=content_digest(plm), prescore_sha256=content_digest(scoring),
            mapping_sha256=file_digest(result / "ec_reaction_mapping.tsv"))
        if activity:
            inputs["activity"] = activity
        request = dict(schema="agd-ec-handoff-v1", inputs=inputs,
                       sequences={gene: targets[gene] for gene in genes},
                       reactions=equations, assignments=rows)
        request["request_sha256"] = content_digest(request)
        _write(result / "ezs_request.json", request)
        mapped = len(passed) - sum(missing.values())
        report = dict(schema="agd-ec-coverage-report-v1",
                      status="prepared" if rows else "nothing_to_score", inference_run=False,
                      scores=scores["counts"], threshold=scores["threshold"], search=plm["counts"],
                      ko_supplement=scores["ko_supplement"] if ko_enabled or not targets else "legacy_no_raw",
                      request_sha256=request["request_sha256"], inputs=inputs,
                      mapped_gene_ec=mapped, unmapped_gene_ec=missing,
                      distinct_mapped_genes=len(genes), distinct_reactions=len(equations),
                      gene_reactions=len(rows), before_dedup=sum(len(r["ecs"]) for r in rows),
                      distinct_passed_ec=len({row["ec"] for row in passed}),
                      distinct_mapped_ec=len({ec for row in rows for ec in row["ecs"]}))
        if meta.get("release") == _UNLABELLED:
            from .agd_routes import write_routes
            report["routes"] = write_routes(db, passed, targets, result, additions=additions)
        _write(result / "coverage_report.json", report)
        result.rename(output)
    return report


def add_input_arguments(parser, *, allow_prepared=False, allow_targets=False):
    source = parser.add_mutually_exclusive_group(required=True)
    if allow_prepared:
        source.add_argument("--prepared-dir", type=Path, help="Reuse a verified R36 EC handoff")
    if allow_targets:
        source.add_argument("--research-targets", type=Path,
                            help="Explicit replay TSV: gene_id, sequence, reaction_id (nc650-research only)")
    source.add_argument("--work-dir", type=Path, help="Existing three-tool + embedding archive")
    source.add_argument("--fasta", type=Path, help="Run direct annotation on all submitted proteins")
    parser.add_argument("--resource-root", type=Path, default=ROOT)
    parser.add_argument("--index", type=Path, required=not allow_prepared, help="Verified AGD EC coverage release")
    parser.add_argument("--ec-reference", type=Path)
    parser.add_argument("--exclude-self", action="store_true", help="Exclude identical PLMSearch hits")
    parser.add_argument("--output-dir", type=Path, required=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--annotation-backend", choices=["agd"], required=True)
    parser.add_argument("--ez-stage", action="store_true", required=True)
    parser.add_argument("--prepare-only", action="store_true", required=True)
    add_input_arguments(parser)
    args = parser.parse_args(argv)
    out = args.output_dir.absolute()
    if os.path.lexists(out):
        parser.error(f"Use a new output path: {out}")
    try:
        result = prepare(args, out)
    except (KeyError, OSError, ValueError, RuntimeError, sqlite3.DatabaseError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2))
    return 0


def prepare(args, out):
    """Publish a handoff, shared by preparation-only and NC650 inference."""
    from .agd_union_interface import open_handoff_index
    from .ec_reference import ECReference

    root = args.resource_root.resolve()
    index_sha256 = file_digest(args.index)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open_handoff_index(args.index) as db, TemporaryDirectory(dir=out.parent) as tmp:
        ref = ECReference(args.ec_reference or root / DEFAULT_REFERENCE)
        work = args.work_dir
        if args.fasta is not None:
            from .ec_fasta import prepare_fasta
            work = Path(tmp) / "target"
            prepare_fasta(args.fasta.resolve(strict=True), work, root)
        stage = Path(tmp) / "output"
        result = prepare_archive(work, db, ref, stage, index_sha256=index_sha256,
                                 resource_root=root, exclude_self=args.exclude_self)
        if args.fasta is not None:
            work.rename(stage / "target")
        if file_digest(args.index) != index_sha256:
            raise ValueError("EC index changed during request preparation")
        stage.rename(out)
    return result
