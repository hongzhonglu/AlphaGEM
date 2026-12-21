# Apply resolved AGD assignments to one model

Use `python AlphaGEM.py --annotation-backend agd` or the equivalent
`python -m src.agd_insertion` in the AlphaGEM environment. Both select
AGD v2.7 or R36 and its native reference as one versioned pair. This incremental
step accepts either resolved decisions or a matching target archive. It
does not rerun homology or solve a new gapfill problem. EZSpecificity is
opt-in for new assignments only. The default CLI remains `legacy`.
The AGD master is an external read-only resource. Never substitute an EC,
a database cross-reference or a catalogue side label for a resolved assignment.

## Use the R36 bundle

Keep the published `alphagem_master.sqlite`, `ec.sqlite` and `summary.json`
together, e.g. in `data_available/agd/AGD-v2.7-R36/`. Supply the master as
`--annotation-db` for resolved writes and the index as `--index` for
[EC preparation](ec-handoff.md). The writer checks the
[registered hashes](../src/agd_r36_bundle.json), the paired annotation
projection, the source SBML and all 36,518 open columns. Its audit records
the release and both companion digests. A previous JSON export must match
the same bundle; an older v2.7 export cannot be relabelled as R36.

The 17 duplicate open IDs are not separate columns. A decision using one
returns `noncanonical_flux_alias` and the representative ID. Resolve that
column under its own evidence before submitting. Annotation-only records
remain ineligible. R36 `--from-search` checks the five registered search
bundles (reference FASTA, locus table, reference embedding, PLM weights and
the archived default parameters) before accepting a completed archive.
Native SBML checks alone do not require search assets.

The original `--ez-stage` scorer below expects v2.7 and its old index.
Do not substitute an R36 preparation request for scored evidence.

## Check new assignments with EZSpecificity

Use `--ez-stage` together with **independently resolved** `--decisions`.
This runs the [four-tool scorer](agd-ez-stage.md) once before publishing
the AGD model. For a verified target draft with its matching audit:

```bash
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd --ez-stage \
  --annotation-db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --model working/draft/model.json --reference-model yeast \
  --work-dir working/target --index working/ec.sqlite \
  --decisions resolved.json --output-dir working/checked-target
```

Alternatively, use `--from-search working/target` in place of `--model`
and `--reference-model`. This also supplies the default tool directory.
The normalized FASTA must match the target of the draft. Keep output
outside the input archive. Use `python -m src.agd_insertion --ez-stage --help`
for the combined options. Without `--decisions`, the top-level
`--ez-stage` command runs the scorer alone. Historical migration is separate.

- Only a **support** vote for the same target gene and AGD reaction counts.
  Defaults: each tested pair ≥ 0.44 and combined source weight ≥ 0.4.
  Existing reactions retain their GPR and interval without requiring
  fresh votes. A matched assignment never adds an OR branch.
- A new assignment still needs the full GPR, sites, bounds and independent
  evidence described below. By default every gene in its rule must have
  support. If the independent assignment identifies catalytic genes in a
  complex, its optional `ez_genes` list can specify them. Every listed
  gene must belong to the rule and be supported. Removing all listed genes
  must disable the entire Boolean rule, so no alternative can bypass the
  check. The full rule, including other required subunits, is preserved.
- The writer consumes the freshly aggregated `ezspecificity/evidence.json`,
  not a user-supplied vote file. Neither that file nor the scorer's
  `decisions.json` can replace the independent assignments. To reuse scores,
  point `--reuse-from` at the directory containing the original scored
  `report.json` and `scores.json`. A combined run saves those under
  `<output-dir>/ezspecificity/`. Use a new output directory for every run.
- Missing features or invalid cached scores stop the run (exit 2) with
  a scoring report and no model. An unsupported new assignment rejects
  the batch (exit 1) with an audit and no model. A successful write records
  the scoring report and evidence digest in `audit.json` next to the
  re-read-checked `model.json`. With `--dry-run`, only evidence and audit
  are published.

## Migrate a target archive

Example for a checkout containing the 1.0 archive and a verified AGD
draft. Set `draft` to the prior native draft with its sibling `audit.json`
and supply the expected final 1.0 JSON digest from the frozen model index.
The output directory must not exist.

```bash
draft=outputs/v2-start-20261214/agd-reference-switch/cli-pichi/model.json
archive=working/pichi_plm_copt_20261206
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd \
  --annotation-db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --resource-root . --model "$draft" --reference-model yeast \
  --migrate-legacy "$archive" \
  --legacy-sha256 61c4e7e43b170adb1aefd8fbbe5268b933ceb16f1d3b5538e5a1a87e729094fd \
  --restore-delta --solver copt --output-dir outputs/pichi-agd-replay
```

If no draft exists, replace `--model "$draft" --reference-model yeast`
with `--from-search "$archive"`. The archive directory name supplies the
target name. Keep its normalized FASTA, PLM manifest, homolog matrix,
`<name>gpr_score.xlsx`, `<name>legacy_insertion_audit.json`, and
`<name>-GEM.json` together. The optional delta also requires
`<name>-GEM_withgaps.yml`. The frozen Rhea 143 equation ledger is
`var/reaction-integration/full/rhea-audit/rhea_full_audit.jsonl` under
the resource root. Its checksum and that of the bundled yeast identity
table are pinned in source. To reproduce the table, see the generator
and source checksums in [agd_native_identity.py](../src/agd_native_identity.py).

1. Verify the draft, its target and its native reference. Match the
   archive ledger line by line to the GPR table and original final model.
   This migration supports historical cytosolic assignments only.
2. Normalize Rhea directional IDs, then compare the signed equation
   against the AGD representative structures, composition and charge.
   A family, closed reaction or EC alone cannot supply a column.
   For native yeast, verify scoped structure links using ChEBI or MNX
   and the unchanged template site. A reference-derived historical
   column can use a unique signed native equation only after matching
   all participants, cross-references, coefficients and limits. Such
   a match never creates a global metabolite alias.
3. If the AGD column is `k` times the old one, divide both old bounds by
   `k` and sort them. An existing instance must retain its logical GPR and
   exact interval in its own units. A newly migrated reaction uses the
   archived target rule, never a template rule or a proposal substituted
   for an old model assignment.
4. Each row is migrated, reused or rejected with a reason. Rejections
   leave the model untouched for that row. Missing prerequisites, changes
   to the preserved input, interacting assignments or a batch with no
   successful decisions prevent publication of a model. The default
   output here is intermediate JSON plus an audit.
5. With `--restore-delta`, compare the archived pre-gapfill and final
   models and require a purely additive reaction change. Restore only
   unique native equations with matching sites, annotations and bounds.
   A rule containing donor genes stays in the audit; never remove an AND
   subunit and assert the remainder. The audit records inherited balance
   residuals, if any. Require a finite optimal objective above 1e-6 and
   verify both JSON and SBML on read-back, including all coefficients,
   bounds, GPRs, charges and the objective. The restored model ID uses
   SBML-safe characters in both formats. Successful export establishes
   file integrity and feasibility, not biological accuracy or coverage.

## Write a batch of resolved assignments

For a target, start with a completed PLM search and resolved AGD assignments.
The reference name comes from the search manifest. Only the two template-dependent
drafts are rebuilt, in temporary storage. The old model is never used as the
starting point. Keep the original FASTAs, locus table, embeddings, search
weights and homolog matrix available for digest checks.

```bash
conda run -n AlphaGEM python -m src.agd_insertion \
  --db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --from-search working/target --resource-root . \
  --decisions decisions.json --output-dir working/target-agd
```

The template table in `src/agd_references.py` pins the release sources under
`--resource-root`. Yeast and human use the native files in
`GENERATE_POOL_NEW/REF-POOL-MODELS/` rather than same-named files in `models/`.
The five search names include `ecoli` (ecoli-GEM, not iML1515), `strco`
and `synechocystis`. The remaining iML1515 and universal namespaces are for
reference checks. The resource root defaults to the checkout. An unknown
database, changed template, or loss of the last matched GPR locus for any
target stops the command. The latter requires refreshed direct annotation;
this incremental command does not support those changed worklists yet.

For a reference-only reuse check, save this example as `decisions.json`:

```json
[{"reaction_id":"AGDr_0009770","role_to_site":{"0":"c"},"evidence_id":"yeast-GEM:r_0722"}]
```

```bash
conda run -n AlphaGEM python -m src.agd_insertion \
  --db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --model GENERATE_POOL_NEW/REF-POOL-MODELS/yeast-GEM.xml --reference-model yeast \
  --decisions decisions.json --output-dir working/agd-checked
```

- Existing input must be native SBML or a prior JSON export with its
  matching audit and resource hashes. A reference-only model cannot receive
  target genes. Later updates must use the same target FASTA as the draft.
  Output must be a new directory.
  Success writes one re-read-checked `model.json` and `audit.json`. The audit
  records input hashes, each original assignment and each decision. With
  `--dry-run`, perform the same decisions on a copy and publish only the audit.
  A conflict returns exit 1 and publishes the reasons without a model; a
  malformed input file or failed export raises an error.
- Supply `--reference-model` with `--model`. The optional `--template` is a
  consistency assertion, not an override. Only a verified whole equation can anchor
  the corresponding target metabolite IDs. Target sites, composition and
  identifiers are checked; a native interval constrains the request in
  AGD units. No template gene is copied.
- A reuse needs an explicit assignment of every AGD position to an existing
  model site, plus an evidence ID. Even with an identical equation, an
  incompatible GPR is a conflict. An existing GPR, flux interval, objective
  and signed equation remain unchanged; no OR branch is generated. Where
  the catalogue is reversible but the native model is one-way, an existing
  unique linked instance can be recognized without requesting a new interval.
  Explicit requests to widen the interval or reverse it are still rejected.
- A new enzymatic insertion also needs `"complete":true`, `"gpr"` (a complete
  target Boolean rule), `"bounds":[lower,upper]` (a finite nonempty interval
  containing zero, within catalogue limits), and `--target-fasta` containing
  normalized target protein IDs. These assertions must come from the
  upstream catalytic and localization decisions; this writer does not
  establish their biological validity. Rule genes are checked against the
  actual target FASTA, not inherited draft genes. Unconnected reactions,
  annotation-only entries, ambiguous matches, unresolved formula/site
  duplicates and collapsed transport positions cannot be added.
- Python: open `src.agd_reaction_database.AGDReactionDatabase(path)` as a
  context manager for lookups and read-only `prepare_for_model` inspection.
  Preparation and writing share the checks for internal reactions, unresolved
  duplicates and a connection to an existing metabolite. Equal formulae and
  charges at matching sites can block insertion as an unresolved overlap,
  even if no participant IDs match. They never establish equivalence.
  A shared Rhea accession alone does not permit reuse. An `add` preflight
  still requires separate catalytic evidence, target genes and bounds.
  `src.agd_insertion.apply_batch(model, db, decisions, reference_model=namespace,
  target_genes=ids, reference_template=template)` returns a copy and an audit
  list. No change to the input model is permitted. If any row has status
  `conflict`, additions are marked `rolled_back` and the returned copy is
  unchanged. Repeated submissions must use the same reference context.
