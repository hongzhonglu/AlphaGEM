AlphaGEM
======
_Han, W., Xiao, L., Sun, H. et al. AlphaGEM enables precise genome-scale metabolic modelling by integrating protein structure alignment with deep-learning-based dark metabolism mining. Nat Commun (2026). https://doi.org/10.1038/s41467-026-75549-w_

 >## Platform: Ubuntu only (tested on Ubuntu 20.04/22.04). #

Installation:
======
## Install codes and datas: #
You can install AlphaGEM through git
   
    git clone https://github.com/hongzhonglu/AlphaGEM.git AlphaGEM

Download the **latest runtime resource bundle (2026-10-27)**:
[data_source.tar.xz — Google Drive, 2.75 GB](https://drive.google.com/file/d/1-Te8n0j8H6wo2hN9Aemw9hg9q4nNTClJ/view?usp=sharing).
Place it in the repository root and verify it against
`data_source.tar.xz.sha256` in this checkout before extraction.
The [previous Figshare bundle](https://dx.doi.org/10.6084/m9.figshare.30630524)
is an older snapshot and does not match this update.

See [resource extraction, verification and tool database installation](docs/RESOURCE_INSTALLATION.md).
Downloadable eggNOG databases are excluded from the archive and prepared using
the bundled tool's own methods. The existing Rhea annotation rules and reaction
pool remain in use.

## Prepare the environment #
DeepEC and the other annotation tools run in one AlphaGEM environment.
The [DeepEC adapter](docs/RESOURCE_INSTALLATION.md#deepec-runtime) uses
the existing trained checkpoint and tokenizer from the resource bundle.

* __1.create environment for AlphaGEM:__

      conda env create -f AlphaGEM.yml

* __2.activate AlphaGEM environment:__
  
      conda activate AlphaGEM
  
* __3.install PyTorch/CUDA/cuDNN:__
 
   Please install a compatible combination of `PyTorch`, `CUDA`, and `cuDNN` for your system yourself. (Recommended `PyTorch` version: >= 2.4.0)
  
   Use the official selector to obtain the correct command for your OS and CUDA version: [PyTorch Local Installation](https://pytorch.org/get-started/locally/)
  
   >Tested platform for this project: `PyTorch 2.9.0` + `CUDA 13.0` on `Nvidia GeForce RTX 5080` and `RTX 5070ti`.

* __4.install ESM (provides `esm` package used by embeddings):__

      pip install fair-esm==2.0.0

* __5.prepare the source data:__
  
      python setup.py install

* __6.Select and license an optimizer (Gurobi or COPT):__

  Choose either Gurobi or COPT and configure a valid license for your chosen
  optimizer. Both are supported through COBRApy/optlang.

  ### Option A: Gurobi

  **Installation** (in the AlphaGEM environment):

  ```bash
  conda install -n AlphaGEM -c gurobi gurobi=11.0.3
  ```

  **License:** Obtain a valid license following the
  [Gurobi licensing guide](https://www.gurobi.com/documentation/).
  For a license key retrieved with `grbgetkey`, run:

  ```bash
  conda run -n AlphaGEM grbgetkey <YOUR-LICENSE-KEY>
  ```

  **Selection:** Use `--solver gurobi` to require Gurobi.

  ### Option B: COPT

  **Installation** (in the AlphaGEM environment):

  ```bash
  conda run -n AlphaGEM python -m pip install coptpy==8.0.6 optlang-copt==0.2.1
  ```

  These packages are already included in `AlphaGEM.yml`. The COBRApy/optlang
  adapter is [optlang-copt](https://github.com/HanWeishang/optlang-copt) `0.2.1`.
  Version `0.2.1` is available on
  [PyPI](https://pypi.org/project/optlang-copt/0.2.1/).

  **License:** Obtain and configure a valid license following the
  [COPT licensing documentation](https://guide.coap.online/). Installing the
  Python packages alone does not configure a license for AlphaGEM-sized models.

  **Selection:** Use `--solver copt` to require COPT.

  ### Automatic selection and shared solver settings

  `--solver auto` (default) tests Gurobi first, then COPT. Detection solves LP and
  binary MIP problems with more than 2,000 variables to reject missing/invalid or
  size-limited licenses before reconstruction. Use `--solver gurobi` or
  `--solver copt` to require that backend; an unavailable explicit choice stops
  immediately. `ALPHAGEM_SOLVER=gurobi|copt` can also select the backend when the
  CLI uses `auto`; an explicit CLI choice takes precedence. GLPK/CPLEX are not
  automatic fallbacks.

  The main entry point sets COBRApy's global solver before creating any models
  and propagates it through `ALPHAGEM_SOLVER`. Drafts, reference/pool models,
  gapfilling, pFBA and knockout checks all use the selected solver, including
  standalone reaction-addition/gapfilling calls. Each run records the solver and
  package versions in `working/<name>/solver.json`. `src/main.py` forwards to the
  same pipeline and accepts the historical mode/argument spellings.

  `optlang-copt 0.2.1` implements variable-removal, quadratic-objective and
  context-rollback fixes inside the adapter. LP/MIP models delete variables
  directly; current/former QP models use a safe rebuild. Copies and rebuilds
  preserve solver configuration and nondefault native parameters, including
  memory limits and relative MIP gaps. AlphaGEM retains its process-local
  fallback only for `0.2.0`; it does not patch `0.2.1`. Infeasible
  drafts retain their solver status and expose missing primal/objective values
  as `NaN`, so COBRA can represent them and proceed to gapfilling without
  interpreting COPT's no-solution sentinel as growth. If a gapfilling solve hits
  a resource limit, an incumbent is accepted only after finite-value checks and
  growth validation. Missing/invalid solutions stop the workflow; final exports
  require finite positive growth.

  CLEAN and its ESM extraction subprocess use the AlphaGEM Python interpreter.
  For legacy ESM1b checkpoints under PyTorch 2.6+, the extraction child temporarily
  allowlists `argparse.Namespace`; weights-only loading remains enabled. Tool
  failures stop the workflow instead of reusing stale annotation output.

  Use the Foldseek `9.427df8a` and DIAMOND `2.1.10` versions declared in
  `AlphaGEM.yml`. Older Foldseek releases lack the required alignment-normalized
  TM-score/probability fields; older DIAMOND releases lack eggNOG's `--iterate`.
  AlphaGEM checks Foldseek output capabilities before starting the search.

Test:
======
   
   ## Create GEM for _C. albicans_ #
   
   Structure alignment mode
   
      python AlphaGEM.py --name candida --mode structure_alignment --fasta ./working/candida/candida.fasta --refname yeast
      
   PLMsearch mode
   
      python AlphaGEM.py --name candida --mode plmsearch --fasta ./working/candida/candida.fasta --refname yeast

   To rerun both Candida workflows with COPT in independent output directories:

      conda run --no-capture-output -n AlphaGEM python AlphaGEM.py --name candida_copt_plmsearch --mode plmsearch --fasta data_available/candida.fasta --refname yeast --solver copt
      conda run --no-capture-output -n AlphaGEM python AlphaGEM.py --name candida_copt_structure --mode structure_alignment --fasta data_available/candida.fasta --structure struct_data/taryeast/candida --refname yeast --solver copt

   Replace `--solver copt` with `--solver gurobi` to require Gurobi, or omit it
   for automatic detection. These commands rerun homolog search, draft transfer,
   annotation, reaction addition and gapfilling. Target ESM embeddings are reused
   only when their manifest matches the current FASTA, checkpoint and embedding
   file hashes. Missing, legacy or mismatched caches are regenerated. The default
   `legacy` backend uses the original Rhea annotation rules and reaction pool.
   A verified empty nonhomolog worklist skips inference and still runs the
   annotation stage with empty evidence. This is different from missing inputs.
   Structure mode requires the downloaded Candida/reference PDBs.

   The optional `database` experiment requires a separate audited resource
   directory (`ALPHAGEM_RESOURCE_DIR`), a compatible SQLite database, and
   specificity scores bound to the request generated for the current input.
   These experimental assets are not in the default runtime bundle. Without
   scores, the experiment writes the request and stops before reaction insertion.
   It never switches to legacy results.

   Backend regression tests (unavailable licensed backends are reported as skips):

      conda run -n AlphaGEM python -m pytest -q tests/test_solver_config.py tests/test_clean_compat.py tests/test_foldseek_compat.py tests/test_plmsearch_pipeline.py
 
Usage:
======

 ## Parameters: #
  - **--solver**: `auto` (default), `gurobi`, or `copt`.
  - **--annotation-backend**: `legacy` (default), `database` (experimental),
    or [`agd` (incremental)](docs/agd-insertion.md). Run
    `python AlphaGEM.py --annotation-backend agd --help` for its options.
    Use `--from-search` to reuse a completed search with the matched native
    SBML, or `--model` to reuse a verified draft. Use `--decisions` for
    resolved assignments or `--migrate-legacy` with `--legacy-sha256` to
    check an archived target. Optional `--restore-delta` restores verified
    historical gapfill additions and checks both JSON and SBML exports.
    Migration and insertion require existing evidence. The `database` backend
    does not select AGD. For incremental direct annotation use
    [`--annotation-backend agd --ez-stage`](docs/agd-ez-stage.md) with
    `--work-dir`, `--index` and `--output-dir`. The default EZSpecificity
    root is `tools/EZSpecificity`; the prepared target features default to
    `<work-dir>/ezspecificity/features`. No feature pack means a blocked run
    (exit 2), unless reusing a verified complete score batch. Without
    `--decisions`, scoring produces direct evidence only. Add `--ez-stage`
    and `--index` to a [resolved AGD write](docs/agd-insertion.md#check-new-assignments-with-ezspecificity)
    to require that evidence before inserting new reactions. The writer
    still requires independent GPR, site and interval evidence.
    Independent research models use a protein sequence and a specific
    substrate SMILES without docking: the [150M baseline](docs/ezs-no-complex.md)
    and [NC650 with bidirectional residue–atom attention](docs/ezs-nc650.md).
    Both support FASTA input. [Lite](docs/ezs-lite.md) also supports offline
    binary evaluation on sequence and SMILES tables with a small region
    attention head. Their scores are not AGD insertion evidence.
    Before EC preparation from FASTA or an archive with raw eggNOG records,
    [install the pinned KO–EC table](docs/ec-prescore.md#eggnog-ko-supplement).
    A unique KO with matching non-self PLMSearch evidence can supply the
    missing eggNOG EC vote. The 0.4 gate is unchanged.
    For the trained four-fold NC650 release use
    [`--annotation-backend agd --ez-stage --ez-model nc650`](docs/ezs-nc650-stage.md).
    It accepts `--fasta`, `--work-dir` or `--prepared-dir` and reports
    protein–ligand evidence for R36. No docking or complex feature pack
    is needed. Omitting `--ez-model` retains the original 3-D workflow.
    The [NC650 research scorer](docs/ezs650-research.md) runs independently
    with `python -m src.ezs650_pairs --pairs pairs.csv --output-dir working/pairs`.
    Use `--ez-model nc650-research` in the AGD stage to score individual
    participants, including those on incomplete sides, and merge the scores
    back to equations. Only R36 leaves without explicit generic markers
    appear in `nc650_reactions.tsv`; see `nc650_excluded.tsv` for the rest.
    [Evaluation](docs/ezs-role-study.md) uses the same rule for predictions,
    legacy annotations and reference labels.
    With a full R36 handoff, add [`--verify-activities`](docs/reaction-decisions.md)
    to `--ez-model nc650-research` for a sequence-specific decision per leaf.
    In `reaction-annotations-v2`, a cited reaction without an explicit
    catalytic EC has an empty `accepted_ec` and `model_action=no_write`.
    Check `accepted_ec` for EC claims, not just `annotation=accept`. Existing
    NC650 results can be verified without repeating inference. An accepted
    catalytic annotation does not change GPRs, compartments or flux bounds.
    Add [`--rank-activities`](docs/reaction-decisions.md#compare-external-references)
    to this check for a separate within-EC ranking. Unreferenced leaves
    remain visible, and ties never change an annotation decision.
    Both training commands also accept `--cohort cold-seven --fold N` for
    [unseen enzymes and substrates](docs/ezs-nc650-cold.md). NC650 uses the
    released AP-based schedule in this mode and prohibits checkpoint reuse.
    For offline positive/negative audits, see the
    [binary evaluation contract](docs/ezs-binary-audit.md). It is independent
    of inference and does not update production thresholds.
    See [AGD structure index and EZSpecificity](docs/agd-specificity.md)
    for direct and inherited EC lookup, the public inference check and
    archived target coverage diagnostic. The optional concrete reaction
    index keeps the native links intact. Use `python -m src.agd_ec_index
    lookup --index working/ec.sqlite --ec 3.1.1.5` to retrieve specific
    equations, optionally restricted by `--parent-rhea 15177`.
  - **--ensemble-threshold**: Minimum combined evidence score (default `0.4`, range 0–0.8).
  - [Direct PLMSearch EC search](docs/plmsearch-ec.md) uses a separate `--plm-ec-threshold` (strictly above `0.9` by default) against the Swiss-Prot EC reference.
    The [EC reference builder](docs/ec-reference.md) accepts `--previous-reference DIR`
    to reuse verified vectors for identical sequences when updating the snapshot.
  - [EC preparation](docs/ec-handoff.md): `--annotation-backend agd --ez-stage --prepare-only` accepts `--work-dir` or `--fasta`. Only a gene and normalized EC with at least 0.4 source support can retrieve concrete AGD reactions. This mode performs no EZSpecificity inference.
    The [R36 route ledger](docs/ec-handoff.md#r36-route-ledger) preserves every passing gene, including those with no strict match. Signed reaction sides describe available materials, not substrate direction.
    For new R36 preparations, build the [missing-EC search index](docs/ec-refresh.md)
    and the [protein-scoped activity supplement](docs/agd-activity.md) under the same resource root.
    The former fills only missing DeepEC calls. The latter adds no votes.
    It limits extra leaf equations to matched reference proteins with experimental citations.
  - [AGD formula audit and generic annotations](docs/agd-formula.md): `python -m src.agd_formula_release` builds a separate database snapshot with traceable R substitutions, inherited EC annotations and closed reaction exports.
  - [AGD open alternatives](docs/agd-formula.md#r4-find-independently-open-equations-for-unresolved-originals): `python -m src.agd_evidence_rescue` audits the outstanding R3 records and exports separately verified native metabolic and transport equations. `find_rescues` requires explicit opt-in for alternatives, including carrier changes.
  - [AGD model pool and family evidence](docs/agd-formula.md#r5-model-pool-and-family-evidence): `python -m src.agd_family_retention` exports unique open columns and separately records verified fatty-chain instances and conditional protein-state equations.
  - [AGD R6 annotation catalogue](docs/agd-formula.md#r6-annotation-catalogue): `python -m src.agd_annotation_union` reconciles eight source archives and includes closed and derived equations in EC lookup. Pass the paired R6 `ec.sqlite` to `--prepare-only --index` to record all matches and hand off only eligible chemistry.
  - [AGD R7 evidence expansion](docs/agd-formula.md#r7-structural-instances-and-missing-ec): `python -m src.agd_evidence_expansion` adds verified molecular alternatives, reaction-side audits and independently checked EC links. Use its paired `ec.sqlite` with the same preparation command, or query a verified source ID without an EC.
    Use `python -m src.agd_formula_recovery` with the frozen R2 snapshot to recheck source chemistry, recover supported forms and export the R3 usability ledger.
  - [AGD R8 structural alternatives](docs/agd-formula.md#r8-structural-alternatives): `python -m src.agd_variant_resolution` reconciles source versions, molecular forms, and EC evidence. The paired `ec.sqlite` excludes unconfirmed assignments; inspect these with `structural_assignments`.
  - [AGD R9 source reconciliation](docs/agd-formula.md#r9-source-reconciliation): `python -m src.agd_source_reconciliation` checks original signed equations, structural alternatives and EC splits. Use `source_reconciliation` for individual decisions and the paired index for preparation only.
  - [AGD R24: catalytic clauses](docs/agd-formula.md#r24-catalytic-clauses): inspect whole-equation EC evidence, repeat lengths and prior equivalent ions before retrieving a substrate pair.
  - [AGD R23: primary molecule evidence](docs/agd-formula.md#r23-primary-molecule-evidence): inspect the exact missing source slots, accepted drawings and rejected polymers for 128 original equations.
  - [AGD R22: phosphate ions](docs/agd-formula.md#r22-phosphate-ions): query separate, charge-balanced ionic children and the original source column without inheriting ECs or flux.
  - [AGD R21: structural alternatives](docs/agd-formula.md#r21-structural-alternatives): inspect full structural variants, retained address ranges, transport evidence and current EC matches without relying on a historical synonym.
  - [AGD R20: original structures and ECs](docs/agd-formula.md#r20-original-structures-and-ecs): inspect scoped BiGG and Human-GEM drawings, alternative charge forms and the EC-specific preparation decision.
  - [AGD R19: independent source checks](docs/agd-formula.md#r19-independent-source-checks): recover BiGG records, review concrete family members and look up verified relative transport labels.
  - [AGD R18: recover original structures and index alternatives](docs/agd-formula.md#r18-original-structures-and-indexed-alternatives): inspect restored structures, independent evidence and unlabelled families without propagating ECs.
  - [AGD R17: original forms and product positions](docs/agd-formula.md#r17-original-forms-and-product-positions): audit the publisher drawing before ionic normalization and check atom-level conflicts in EC-specific products.
  - [AGD R16: structural domains and source coverage](docs/agd-formula.md#r16-structural-domains-and-source-coverage): inspect unlabelled equations, reproduce individual structural alternatives by address and review the exact limits of the EC handoff.
  - [AGD R15 molecular evidence and alternatives](docs/agd-formula.md#r15-molecular-evidence-and-alternatives): look up individual structural drawings and distinguish their parent-specific evidence from EC eligibility.
  - [AGD R14 structure and evidence decisions](docs/agd-formula.md#r14-structure-and-evidence-decisions): inspect any equation, including those without an EC, with `annotation_decision`. Only individual verified pairs in `ec_specific` can enter the preparation interface.
  - [AGD R13 source recovery](docs/agd-formula.md#r13-source-recovery): reconstruct primary structures against full source equations and trace recovered terms from their original accessions.
  - [AGD R12 positions and transport](docs/agd-formula.md#r12-positions-and-transport): `python -m src.agd_position_resolution` verifies positional descriptors and compartment evidence. Preserve historical EC links separately from effective retrieval.
  - [AGD R11 structure and EC replay](docs/agd-formula.md#r11-structure-and-ec-replay): audit missing labels against primary equations and inspect each structural assignment separately. Use the paired R11 index for EC retrieval.
  - [AGD R10 ionic and structural alternatives](docs/agd-formula.md#r10-ionic-and-structural-alternatives): `python -m src.agd_ionic_resolution` matches registered ionic forms and provides individually addressable assignments, separate from EC evidence.
  - **--annotation-db**: SQLite database for the selected backend. **--specificity-scores**: score JSON for the experimental `database` backend only.
  - **--specificity-threshold**: Minimum uncalibrated score, inclusive. Default `0.44` for AGD `--ez-stage` (based on the public fold-0 subset); `0.8` for the separate `database` backend. The AGD stage tests each distinguishable reaction independently, then applies `--ensemble-threshold`. Use `--reuse-from` to reapply thresholds to an identical, completed AGD run.
  - **--specificity-margin**: Ranking margin for the experimental `database` backend only (default `0.1`).
  - **--mode**: Workflow mode. Default: `structure_alignment`. Choices: `structure_alignment`, `plmsearch`
  - **--plm-threshold**, **--plm-score**: PLMSearch homolog score, fraction from 0 to 1. Default: `0.8`.
  - **--plm-coverage**: Minimum pairwise BLAST alignment coverage of both proteins in a PLM candidate. Default: `0.5`.
  - **--plm-identity**: Minimum pairwise BLAST identity of a PLM candidate, in percent (0–100). Default: `20`.
  - **--bbh-coverage**: Minimum query coverage in each direction of the independent BLAST search. Default: `0.25`.
  - **--bbh-identity**: Minimum identity for the independent BLAST best-hit branch, in percent. Default: `60`.
  - **--bbh-direction**: `direct` (default, includes one-way best hits) or `bidirect` (reciprocal best hits only).
  - **--refname**: Reference species. Choices: `ecoli`, `yeast`, `strco`, `human`, `synechocystis`. Required
  - **--name**: Job/species name used to create `working/<name>`. Required
  - **--fasta**: Target species FASTA file path. Required
  - **--list**: Path to a list file of structures and gene names. Default: empty
  - **--structure**: Directory containing structure files. Default: empty
  - **--cleanuse**: Whether CLEAN has been used. To enable, pass `--cleanuse True`; to disable, omit the flag
  - **--USalignfilter**: USalign filter threshold. Default: 0.5
  - **--TMscore**: Structure alignment filter threshold(foldseek). Default: 0.7
  - **--upTMscore**: Safe TMscore(foldseek). Default: 0.9
  - **--TMscoretrans**: Transporter TMscore filter (foldseek). Default: 0.7
  - **--coverage**: Coverage filter threshold(foldseek). Default: 0.8
  - **--upcoverage**: Safe coverage(foldseek). Default: 0.95
  - **--coveragetrans**: Transporter coverage filter(foldseek). Default: 0.8
  - **--pLDDT**: pLDDT filter threshold. Default: 70
  - **--esp**: Clustering parameter. Default: 1
  - **--grothmedium**: Growth medium. Default: `min`; choices: `min`, `full`
  - **--gapfill-time-limit**: Maximum seconds for each gapfilling MIP solve. Default: `3600`.
  - **--gapfill-soft-mem-limit**: Memory limit per gapfilling MIP solve, in GB (Gurobi soft / COPT hard). Default: `8`.
  - **--gapfill-mip-gap**: Accepted relative MIP gap for gapfilling. Default: `0.01`.

PLMSearch uses the union of two evidence branches: PLM candidates supported by
pairwise BLAST, and an independent proteome BLAST best-hit search. PLM score,
PLM coverage, and both identity cutoffs use strict `>` comparisons; BBH coverage
uses `>=`. BBH retains the historical highest-identity hit selection; `direct`
includes nonreciprocal hits with a covered reverse hit. These options apply only
to homolog transfer in `--mode plmsearch`; they do not change Rhea search or
structure-alignment thresholds.

The defaults above restore the historical `src/main.py` homolog settings. Earlier
`AlphaGEM.py` used conflicting hardcoded cutoffs: PLM `0.95`, coverage `0.9`,
identity `70`, and BLAST coverage `0.8`, identity `70`. Those stringent identity
cutoffs discard many distant fungal homologs. To reproduce that earlier setup,
append:

```bash
--plm-threshold 0.95 --plm-coverage 0.9 --plm-identity 70 \
--bbh-coverage 0.8 --bbh-identity 70 --bbh-direction direct
```

The restored settings are a starting point for homolog discovery, not a
species-independent validation of enzyme specificity. Inspect paralogs, GPR
assignments and pathway support before interpreting added reactions. Each new
PLM run prints its parameters and records input hashes, screening settings,
completion status and homolog counts in `working/<name>/plmsearch_parameters.json`.
BLAST best hits are recomputed against the current FASTAs, preventing reuse of a
coverage-only cache from a different reference or target. Lowering the PLM score
reruns similarity inference; refiltering a previously truncated `0.95` result
cannot recover candidates below that score. Target embeddings have a companion
`<name>_embedding.manifest.json`; changes to the normalized FASTA or checkpoint,
a missing manifest, or a changed embedding file trigger regeneration. Packaged
reference embeddings remain versioned input assets and are hashed in the run
manifest. Use a new `--name` for comparisons to preserve earlier results.
The first run after this update recomputes target embeddings that have no manifest.
Reference tables are checked before ESM loading. An accession missing from the
table is an error; proteins listed with no ordered locus are excluded from PLM
and BLAST homolog transfer and recorded in `*_unmapped_reference.json` files.
Their target genes can still enter the later non-homolog annotation stage.
GPR transfer matches complete gene tokens, and exported drafts remove reference
gene objects that no longer participate in any reaction.
The compatibility entry point `src/main.py` shares these CLI defaults.

`--grothmedium min` runs only the minimal-medium gapfilling pass. The optional
full-medium pass runs only with `--grothmedium full`. Gapfilling uses solver
tolerances of `1e-6`; both backends apply the configurable time and relative
MIP-gap limits above. Memory uses Gurobi `SoftMemLimit` in GB or COPT `MemLimit`
in MB (the CLI GB value is multiplied by 1024). The COPT memory limit is hard;
its behavior is not identical to Gurobi's soft limit. Validation failures at an
optimal solution retry with `1e-9` tolerances. Resource-limit configuration errors
stop the run instead of silently dropping the limits. Presolve is explicitly
enabled so optlang does not automatically repeat an entire solve after a resource
limit. Each call uses one native solve; a separate validation retry receives its
own time budget. Resource-limited incumbents still require growth validation.
Gapfill gene alignments stop on external command failure and publish their
output only after success. BLAST comment lines and valid empty results are
handled explicitly; malformed results stop the run. The bit-score cutoff remains 200.

 ## Examples: #
  - **Structure alignment mode (default)**
  
    > **Pre-requisites for Structure Alignment:**
    > If you perform structure alignment, please provide:
    > 1. A directory containing structure data via the `--structure` parameter.
    > 2. A genome-wide table file via the `--list` parameter. 
    >
    > **List File Format Requirements:**
    > *   The table must contain the following columns: **Entry**, **Entry Name**, **Structure Data**.
    > *   The content of the **Entry** column must strictly match the gene IDs provided in your `--fasta` file.

        python AlphaGEM.py \
          --mode structure_alignment \
          --name my_species \
          --refname yeast \
          --fasta ./my_species.fasta \
          --structure ./structure_dir \
          --list ./my_species.xlsx \
          --cleanuse True \
          --TMscore 0.7 --coverage 0.8 --pLDDT 70

  - **PLMSearch mode**

        python AlphaGEM.py \
          --mode plmsearch \
          --name my_species \
          --refname ecoli \
          --fasta ./my_species.fasta
