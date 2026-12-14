"""Select the independent legacy annotation path or an opt-in experiment.

Importing this module (including CLI help) does not load either backend's data.
The standalone command resumes only the legacy annotation/insertion stage from
saved upstream results, writing to a separate, unused output directory.
"""

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DB = ROOT / "GENERATE_POOL_NEW/COMPLETE-POOL/ANNOTATION-DB/v2026.09.24/annotation.sqlite"


def add_pipeline_arguments(parser, *, include_agd=False):
    backends = ["legacy", "database"] + (["agd"] if include_agd else [])
    parser.add_argument(
        "--annotation-backend", choices=backends, default="legacy",
        help="legacy: original Rhea resources; database: opt-in experimental specificity workflow (default: %(default)s)",
    )
    parser.add_argument("--annotation-db", type=Path, default=DEFAULT_DB,
                        help="SQLite database for the selected database backend")
    parser.add_argument("--specificity-scores", type=Path,
                        help="database only: content-bound real enzyme/substrate model scores JSON")
    parser.add_argument("--specificity-threshold", type=float, default=0.8,
                        help="database only: uncalibrated operational pair-score gate (default 0.8)")
    parser.add_argument("--specificity-margin", type=float, default=0.1,
                        help="database only: minimum complete-candidate ranking margin (default 0.1)")
    parser.add_argument("--ensemble-threshold", type=float, default=0.4,
                        help="minimum combined source weight (default 0.4)")


def validate_annotation_options(annotation_backend, annotation_db=None,
                                specificity_scores=None, ensemble_threshold=0.4):
    """Check selected options without opening experimental data in legacy mode."""
    if annotation_backend not in {"legacy", "database"}:
        raise ValueError(f"Unknown annotation backend: {annotation_backend}")
    if not 0 <= ensemble_threshold <= 0.8:
        raise ValueError("Ensemble threshold must be between 0 and 0.8")
    if annotation_backend == "legacy":
        if specificity_scores is not None:
            raise ValueError("--specificity-scores requires --annotation-backend database")
        return
    database_path = Path(annotation_db) if annotation_db is not None else DEFAULT_DB
    if not database_path.is_file():
        raise FileNotFoundError(f"Experimental annotation database not found: {database_path}")
    if specificity_scores is not None and not Path(specificity_scores).is_file():
        raise FileNotFoundError(f"Specificity score file not found: {specificity_scores}")


def prepare_empty_nonhomolog_inputs(name, work_dir=None):
    """Materialize zero-row inputs only when the homolog table covers the full FASTA."""
    import pandas as pd
    from Bio import SeqIO

    work = Path(work_dir) if work_dir is not None else ROOT / "working" / name
    targets = set(pd.read_excel(work / f"{name}.xlsx").iloc[:, 0])
    matched = set(pd.read_excel(work / f"matrix_homolog{name}.xlsx").iloc[:, 2].dropna())
    if targets - matched:
        return False

    with (work / f"{name}.fasta").open(encoding="utf-8") as handle:
        fasta_ids = [record.id.split("|")[1] for record in SeqIO.parse(handle, "fasta")]
    if not fasta_ids or len(fasta_ids) != len(targets) or set(fasta_ids) != targets:
        raise ValueError("Cannot verify an empty nonhomolog worklist against the normalized FASTA")

    # The scoring backends still read their ordinary input formats. Inference
    # cannot add evidence when its target set is empty.
    (work / f"{name}_homoleft.fasta").write_text("", encoding="utf-8")
    (work / f"{name}_homoleft_maxsep.csv").write_text("", encoding="utf-8")
    pd.DataFrame(columns=["gene", "EC", "Rec"]).to_excel(work / f"eggec2{name}.xlsx", index=False)
    pd.DataFrame(columns=["Query", "Rhea_id"]).to_excel(work / f"{name}_rheaid_plmsearch.xlsx", index=False)
    deepec = work / f"{name}_deepec_result"
    deepec.mkdir(exist_ok=True)
    (deepec / "DeepECv2_result.txt").write_text("sequence_ID\tEC\n", encoding="utf-8")
    (work / "nonhomolog_worklist.json").write_text(json.dumps({
        "input_proteins": len(fasta_ids),
        "matched_proteins": len(fasta_ids),
        "nonhomolog_proteins": 0,
        "inference": "no_target_proteins",
    }, indent=2) + "\n", encoding="utf-8")
    return True


def run_annotation_stage(name, refmodel, *, annotation_backend="legacy",
                         annotation_db=None, specificity_scores=None,
                         specificity_threshold=0.8, specificity_margin=0.1,
                         ensemble_threshold=0.4, work_dir=None, output_dir=None,
                         resource_root=None):
    """Run score → refinement → insertion, without upstream inference/gapfilling.

    Legacy mode reads only original RDF/pickle/pool resources. Database mode
    retains the local experimental workflow and must be explicitly selected.
    Isolated output/resource roots are currently supported only for legacy.
    """
    validate_annotation_options(annotation_backend, annotation_db, specificity_scores,
                                ensemble_threshold)
    root = Path(resource_root).resolve() if resource_root is not None else ROOT
    work = Path(work_dir).resolve() if work_dir is not None else root / "working" / name
    output = Path(output_dir).resolve() if output_dir is not None else work
    if annotation_backend == "legacy":
        reference = Path(refmodel)
        if not reference.is_absolute():
            reference = root / "models" / reference
        required = [
            root / "rhea/rhea.rdf", root / "data_available/rhea2kegg_reaction.tsv",
            root / "data_available/general2specific.pkl", root / "models/reaction_pool_final.json",
            reference, work / f"model2{name}.yml", work / f"eggec2{name}.xlsx",
            work / f"{name}_homoleft_maxsep.csv", work / f"{name}_rheaid_plmsearch.xlsx",
            work / f"{name}_deepec_result/DeepECv2_result.txt",
        ]
        missing = [str(path) for path in required if not path.is_file()]
        if missing:
            raise FileNotFoundError("Legacy annotation inputs missing: " + ", ".join(missing))
        from src import legacy_annotation, legacy_reaction_insertion

        scores = legacy_annotation.nonhome(
            name, True, True, work_dir=work, output_dir=output, resource_root=root,
        )
        gprs = legacy_annotation.get_spe_reactions(
            name, filter_num=ensemble_threshold, work_dir=output,
            output_dir=output, resource_root=root,
        )
        insertion = legacy_reaction_insertion.model_reaction(
            name, refmodel, work_dir=work, annotation_dir=output,
            output_dir=output, resource_root=root,
        )
        report = {
            "backend": "legacy", "ensemble_threshold": ensemble_threshold,
            "ensemble_rows": len(scores), "gpr_reactions": len(gprs),
            "insertion": insertion,
        }
        (output / "legacy_annotation_run.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8",
        )
        return report

    if output != work or root != ROOT:
        raise ValueError("Experimental database dispatch does not support isolated output/resource roots; "
                         "use the existing src.ec_specificity commands")
    from src.ec_specificity import run_annotation
    from src.add_reactions_based_pool import model_reaction

    database = Path(annotation_db) if annotation_db is not None else DEFAULT_DB
    annotation = run_annotation(
        name, database, specificity_scores, clean_use=True, deepec_use=True,
        specificity_threshold=specificity_threshold, specificity_margin=specificity_margin,
        ensemble_threshold=ensemble_threshold, work_dir=work, output_dir=output,
    )
    insertion = model_reaction(name, refmodel, annotation_db=database, work_dir=work)
    return {"backend": "database", "annotation": annotation, "insertion": insertion}


def main(argv=None):
    from src.solver_config import add_solver_arguments, select_solver, write_solver_manifest

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--refmodel", required=True,
                        help="reference SBML filename under models/, or absolute path")
    parser.add_argument("--work-dir", type=Path, help="saved species inputs (default: working/<name>)")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="separate unused directory; existing nonempty directories are refused")
    parser.add_argument("--resource-root", type=Path, default=ROOT,
                        help="root containing the original rhea/, data_available/, models/ resources")
    parser.add_argument("--ensemble-threshold", type=float, default=0.4)
    add_solver_arguments(parser)
    args = parser.parse_args(argv)
    work = (args.work_dir or args.resource_root / "working" / args.name).resolve()
    output = args.output_dir.resolve()
    if output == work or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
        parser.error("--output-dir must be a separate unused directory; saved species outputs are protected")
    try:
        validate_annotation_options("legacy", ensemble_threshold=args.ensemble_threshold)
        select_solver(args.solver)
        report = run_annotation_stage(
            args.name, args.refmodel, work_dir=work, output_dir=output,
            resource_root=args.resource_root, ensemble_threshold=args.ensemble_threshold,
        )
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(str(error))
    write_solver_manifest(output / "solver.json")
    print(json.dumps({
        "backend": report["backend"], "ensemble_rows": report["ensemble_rows"],
        "gpr_reactions": report["gpr_reactions"], "counts": report["insertion"]["counts"],
        "output_dir": str(output),
    }, ensure_ascii=False))


if __name__ == "__main__":
    main()
