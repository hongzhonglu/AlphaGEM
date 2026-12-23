import sys
import warnings

import pandas as pd

warnings.filterwarnings("ignore")
sys.path.append('./src')
sys.path.append('./plmsearchtools/plmsearch/plmsearch_util')
import argparse
import warnings
import time
import os
from src.annotation_pipeline import (
    add_pipeline_arguments,
    prepare_empty_nonhomolog_inputs,
    run_annotation_stage,
    validate_annotation_options,
)
from src.solver_config import add_solver_arguments, nonnegative_number, positive_number, select_solver, write_solver_manifest
from src.plmsearch_pipeline import add_plmsearch_arguments, PlmsearchSettings, run_homolog_search
from src.reference_mapping import load_reference_loci


warnings.filterwarnings("ignore", category=FutureWarning)
t1=time.time()
path_taryeast_structure=''
path_reference_structure=''


def main():
    # Route before importing search/structure code. The incremental backend
    # has a different input contract; reject irrelevant FASTA/legacy flags.
    router = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    router.add_argument("--annotation-backend", action="append")
    router.add_argument("--ez-stage", action="store_true")
    router.add_argument("--ez-model", choices=["nc650", "nc650-research"])
    router.add_argument("--prepare-only", action="store_true")
    router.add_argument("--decisions")
    selected, _ = router.parse_known_args()
    if len(selected.annotation_backend or []) > 1:
        router.error("Specify --annotation-backend only once")
    if selected.ez_model:
        if selected.annotation_backend != ["agd"] or not selected.ez_stage:
            router.error("--ez-model requires --annotation-backend agd --ez-stage")
        if selected.prepare_only or selected.decisions is not None:
            router.error("NC650 scores evidence only; omit --prepare-only and --decisions")
        from src.ezs650_stage import main as nc650_main
        raise SystemExit(nc650_main())
    if selected.prepare_only:
        if not selected.ez_stage or selected.annotation_backend != ["agd"] or selected.decisions is not None:
            router.error("--prepare-only requires --annotation-backend agd --ez-stage without --decisions")
        from src.ec_handoff import main as prepare_ec
        raise SystemExit(prepare_ec())
    if selected.ez_stage:
        if selected.annotation_backend != ["agd"]:
            router.error("--ez-stage requires --annotation-backend agd")
        if selected.decisions is None:
            from src.agd_ez_stage import main as ez_main
            raise SystemExit(ez_main(as_backend=True))
    if selected.annotation_backend == ["agd"]:
        from src.agd_insertion import main as agd_main
        raise SystemExit(agd_main(as_backend=True))

    parser = argparse.ArgumentParser(description="Reconstruct a metabolic model with AlphaGEM.",
                                     allow_abbrev=False,
                                     epilog="Use --annotation-backend agd --help for AGD migration and insertion; "
                                            "add --ez-stage --ez-model nc650 or nc650-research for R36 scoring, "
                                            "--ez-stage for original scoring or --ez-stage with --decisions "
                                            "to check new AGD assignments before insertion.")
    parser.add_argument('--mode',type=str,default='structure_alignment',choices=['structure_alignment','plmsearch'])
    parser.add_argument('--refname', default='yeast',type=str, help='reference name',choices=['yeast','human','ecoli','strco','synechocystis'])
    parser.add_argument('--name', type=str, help='target GEMs name')
    parser.add_argument('--fasta',default='', type=str, help='your target species genome')
    parser.add_argument('--maplist', '--list', type=str,default='', help='mapping list of structures and genes names')
    parser.add_argument('--structure', type=str,default='', help='files you store structures')
    parser.add_argument('--cleanuse', type=bool, help='whether you have used CLEAN')
    parser.add_argument('--USalignfilter',type=float,help='US alignment filter',default=0.5)
    parser.add_argument('--TMscore', type=float,default=0.7,help='filter TMscore')
    parser.add_argument('--upTMscore', type=float, default=0.9, help='safe TMscore')
    parser.add_argument('--TMscoretrans', type=float,default=0.7, help='filter TMscoretrans')
    parser.add_argument('--coverage', type=float,default=0.8, help='filter coverage')
    parser.add_argument('--upcoverage', type=float, default=0.95, help='safe coverage')
    parser.add_argument('--coveragetrans',type=float,default=0.8, help='filter coveragetrans')
    parser.add_argument('--pLDDT', type=float,default=70, help='filter pLDDT')
    parser.add_argument('--esp', type=float, default=1.0, help='cluster esp')
    parser.add_argument('--prottrans_distance', type=float, default=1.2, help='prottrans-distance')
    parser.add_argument('--grothmedium',type=str,default='min', help='grothmedium',choices=['min','full'])
    parser.add_argument('--essentialrxns', type=str, help='essential genes for gapfilling, an excel file')
    parser.add_argument('--gapfill-time-limit', type=positive_number, default=3600,
                        help='maximum seconds for each gapfilling MIP solve; default: 3600')
    parser.add_argument('--gapfill-soft-mem-limit', type=positive_number, default=8,
                        help='memory limit in GB: Gurobi SoftMemLimit / COPT MemLimit; default: 8')
    parser.add_argument('--gapfill-mip-gap', type=nonnegative_number, default=0.01,
                        help='accepted relative MIP gap for gapfilling; default: 0.01')
    add_pipeline_arguments(parser, include_agd=True)
    add_solver_arguments(parser)
    add_plmsearch_arguments(parser)
    args = parser.parse_args()
    try:
        validate_annotation_options(args.annotation_backend, args.annotation_db,
                                    args.specificity_scores, args.ensemble_threshold)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    mode=args.mode
    fasta=args.fasta
    if fasta=='':
        print('No fasta file')
        sys.exit()
    try:
        select_solver(args.solver)
    except (RuntimeError, ValueError) as error:
        parser.error(str(error))
    import fasta_handle
    import plmsearch_embedding
    import orthofinder_datahandle
    import US_align_knock1
    import US_align_choose
    import foldseek_knock1
    import foldseek_choose
    import foldseek_choose2
    import foldseekcluster
    import homolog_concat2
    import filter_by_prottrans
    import model_build1
    import model_build2
    import use_clean
    import use_eggnog
    import use_rhea
    import gapfilling
    import use_deepectransformer
    import generate_list

    refname=args.refname
    if refname=='':
        print('please specify a reference name, we chosed yeast as default')
        sys.exit()
    refmodel=''
    name=args.name
    listfile=args.maplist
    structurefile=args.structure
    USalignfilter=args.USalignfilter
    TMscore = args.TMscore
    TMscoretrans=args.TMscoretrans
    upTMscore=args.upTMscore
    coverage = args.coverage
    cleanuse=args.cleanuse
    coveragetrans=args.coveragetrans
    upcoverage=args.upcoverage
    pLDDT=args.pLDDT
    spe=args.esp
    distance=args.prottrans_distance
    grothmedium=args.grothmedium
    gapfill_time_limit=args.gapfill_time_limit
    gapfill_soft_mem_limit=args.gapfill_soft_mem_limit
    gapfill_mip_gap=args.gapfill_mip_gap
    if args.essentialrxns:
        essential=[i for i in pd.read_excel(args.essentialrxns)['reaction_id']]
    else:
        essential=None
    if refname == 'ecoli':
        refmodel = 'ecoli-GEM.xml'
    if refname == 'yeast':
        refmodel = 'yeast-GEM.xml'
    if refname == 'strco':
        refmodel = 'Sco-GEM.xml'
    if refname == 'human':
        refmodel = 'Human-GEM.xml'
    if refname == 'synechocystis':
        refmodel = 'iSynCJ816.xml'
    if refname == 'universal':
        refmodel = 'universal-GEM.xml'
    try:
        os.mkdir(f'./working/{name}')
    except FileExistsError:
        pass
    write_solver_manifest(f'working/{name}/solver.json')
    fasta_handle.handle(fasta,name)
    # Check the mapping resource before loading the large ESM checkpoint.
    load_reference_loci(refname)
    plmsearch_embedding.embedding_generate(name)
    if mode=='structure_alignment':
        generate_list.generare_list_with_structure(name,listfile,structurefile)
        orthofinder_datahandle.datahandel(name,refname)
        target_structure = structurefile or path_taryeast_structure
        US_align_knock1.US_align_find(name, target_structure,refname,path_reference_structure)
        US_align_choose.US_align_choose(name,USalignfilter)
        foldseek_knock1.foldseekfind(target_structure, name, refname)
        foldseek_choose.foldseek_choose(name, refname, target_structure)
        foldseek_choose2.foldseek_choose2(refname,refmodel,name,TMscoretrans,coveragetrans,TMscore,coverage,pLDDT)
        foldseekcluster.cluster(name,spe,uptm=upTMscore,upcov=upcoverage)
        homolog_concat2.homo(name)
        filter_by_prottrans.filter_by_prottrans(name,refname,distance)
        pass
    if mode=='plmsearch':
        run_homolog_search(name, refname, PlmsearchSettings.from_args(args))
    model_build1.modelbuild(refmodel,name)
    model_build2.modelbuild(refmodel, name)
    if prepare_empty_nonhomolog_inputs(name):
        print("Nonhomolog annotation: no target proteins; using empty evidence tables.")
    else:
        use_eggnog.eggnog(name, refname, 1)
        use_clean.clean_result(name)
        use_deepectransformer.use_deepectransformer(name)
        use_rhea.rhea(name, refname)
    run_annotation_stage(
        name, refmodel, annotation_backend=args.annotation_backend,
        annotation_db=args.annotation_db, specificity_scores=args.specificity_scores,
        specificity_threshold=args.specificity_threshold,
        specificity_margin=args.specificity_margin,
        ensemble_threshold=args.ensemble_threshold,
    )
    gapfilling.gapfill(
        name,
        refname,
        refmodel,
        grothmedium,
        essential,
        use_full=(grothmedium == 'full'),
        time_limit=gapfill_time_limit,
        soft_mem_limit=gapfill_soft_mem_limit,
        mip_gap=gapfill_mip_gap,
    )


if __name__=='__main__':
    main()
    t2=time.time()
    print('AlphaGEM costs ',str(t2-t1),' seconds')
