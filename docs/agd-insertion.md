# Apply resolved AGD assignments to one model

Run `python -m src.agd_insertion` in the AlphaGEM environment to use the
AGD v2.7 database and its native reference as one versioned pair. This
step does not rerun homology, infer protein functions or gapfill. The result
is an intermediate model, not a complete reconstruction.
The default legacy CLI and experimental `database` backend are unchanged.
The AGD master is an external read-only resource. Never substitute an EC,
a database cross-reference or a catalogue side label for a resolved assignment.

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
  identifiers are checked; no template gene or bound is copied.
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
