# Score AGD R36 with the trained AlphaGEM NC650 models

Use this direct annotation stage after the four EC tools. It scores a protein
sequence against individual molecules with the [four cold-seven heads](ezs-nc650-cold.md).
It does not need a protein–ligand complex. The [original 3-D EZSpecificity
stage](agd-ez-stage.md) remains available without `--ez-model nc650`.

## Inputs

From a checkout with installed resources:

```bash
conda run --no-capture-output -n AlphaGEM python AlphaGEM.py \
  --annotation-backend agd --ez-stage --ez-model nc650 \
  --fasta proteins.fasta --output-dir working/target-nc650
```

Choose exactly one input:

- `--fasta` runs the existing four-tool EC workflow on all submitted proteins.
- `--work-dir` reuses CLEAN, DeepEC, eggNOG and target embeddings from an
  [existing direct annotation worklist](ec-handoff.md), rerunning EC search
  and scoring. Both paths retain their upstream files in `prepared/`.
- `--prepared-dir` consumes an existing R36 handoff without rerunning the
  tools or reading the database again. Supply the directory containing
  `coverage_report.json`, `ezs_request.json`, `ec_reaction_mapping.tsv` and
  the three files `reaction_routes.tsv`, `reaction_materials.jsonl` and
  `route_sequences.json`. Also accepts historical three-file route bundles
  with `routes_audit.json` instead of a full handoff. Their provenance only
  extends to the route ledger. A request JSON alone has no verified side
  materials. Search/index overrides are disallowed for a prepared input.

Both NC650 modes reject historical handoffs with a protein-specific
activity supplement, including header-only `activity_evidence.tsv`, bound
activity metadata or scoped routes. Keep the old bundle intact for
[offline audit](reaction-decisions.md). For scoring, replace `--prepared-dir`
with `--work-dir` pointing to the original work directory or the archived
`prepared/target/` of a FASTA run. This regenerates EC search and routing
without retraining or rebuilding a model.

For example, reuse a previous preparation:

```bash
conda run --no-capture-output -n AlphaGEM python AlphaGEM.py \
  --annotation-backend agd --ez-stage --ez-model nc650 \
  --prepared-dir working/target-nc650/prepared --device cuda \
  --output-dir working/target-nc650-replay
```

The output directory must be new. Missing or inconsistent inputs, an
incorrect checkpoint, or missing/non-finite predictions stop publication.
The feature cache can be reused after failure. A valid input with no
evaluable pairs produces header-only pair scores and `nothing_to_score`.

## Resources

Paths below are relative to `--resource-root` (default: checkout root).
Specify a separate resource root when using a code-only worktree.

| Option | Default / requirement |
| --- | --- |
| `--index` | `data_available/agd/AGD-v2.7-R36/ec.sqlite` for FASTA or work directory |
| `--nc650-model-dir` | `data_available/ezspecificity/nc650-cold` |
| `--nc650-cache` | `data_available/ezspecificity/nc650`, writable |
| `--nc650-resources` | `data_available/ezspecificity/zenodo-17981381` |
| `--device` | `cpu` or `cuda`, default `cpu`, for NC650 only; the EC tools keep their own device policies |

The model directory must contain the project's **2026-12-21 trained weights**
at `fold0/enhanced/model.pt` through `fold3/enhanced/model.pt`. Point
`--nc650-model-dir` directly at the archived training root or copy those
four files preserving their relative paths. They are not the authors'
weights or part of Git. Each file must match its
[release hash](../src/ezs650_ensemble.py), schema, fold, cohort, seed,
variant and inference precision. Reproducing training will not necessarily
produce byte-identical files. Do not substitute a random-split classifier.
[Encoder installation](ezs-nc650.md#resources) is needed for cache misses.

## Reading results

Only complete Gene–EC calls reaching **0.4** enter this stage. The two
stoichiometric signs are kept separate. R36 supplies no assay direction.
Only `materials_ready` sides of strict `retrieved` and supplementary
`one_side` entries are scored. Generic parents reference existing strict
members; missing material, excluded routes and sequences longer than 1,022
residues have explicit outcomes. There is no truncation or placeholder score.

- `nc650_routes.tsv` retains all upstream route rows, including the source
  EC, evidence weights, parents and exclusions. `nc650_result` records the
  disposition. For `see_strict_member`, follow the member ID, not the parent.
- `nc650_sides.tsv` has one row per examined gene, reaction and sign.
  `ligand_pairs` maps each AGD metabolite ID to a pair ID. `min_pair_mean`
  is the smallest mean among scored ligands on this side; it is blank for
  unscored sides. `shared_with` lists other reactions sharing that input
  set within any of the same gene's passing ECs. This flags possible
  ambiguity before direction assignment, not duplicate chemistry.
- `nc650_pairs.tsv` contains one row per normalized sequence and canonical
  isomeric SMILES, independent of gene aliases, ECs, reaction IDs and sides.
  It reports each fold's raw sigmoid score, their arithmetic mean, and
  how many meet their own validation F1 cutoffs. The four heads share one
  feature bank per block. No threshold is applied to the mean.
- `nc650_report.json` records model, release and input fingerprints, output
  hashes, per-route counts, oversize inputs and the number of gene–reaction
  pairs with at least one scored side. `prepared/coverage_report.json` refers
  only to preparation, so its own `inference_run` remains false.

The arithmetic mean and fold counts are descriptive. The published
four-fold evaluation used one held-out head per fold, not this ensemble.
A four-fold score is not a probability of catalysis, an EC tool vote or
proof of a particular product. This stage never chooses the higher-scoring
side as the substrate, assigns a GPR or alters a GEM. It rejects
`--prepare-only` and `--decisions`; the original 3-D cutoff is not reused.
