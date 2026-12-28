# Offline R36 molecule-role replay

Run from the branch based on #68 in the AlphaGEM environment. These scripts compare
aggregation strategies without changing the production stage, annotating genes, inferring
direction or writing a model. They require an existing R36 handoff directory per archive
and its matched prior NC650 score directory. Use new output directories.
Because this replay computes additional scores, it accepts only handoffs
without the historical activity supplement. Its manifest is `audit_only`.

```bash
conda run -n AlphaGEM python -m scripts.ezs_role_replay \
    --prepared "$prepared_archives" --prior "$prior_archives" \
    --assets data_available/ezspecificity \
    --master data_available/agd/AGD-v2.7-R36/alphagem_master.sqlite \
    --device cuda --out "$study/run"
conda run -n AlphaGEM python -m scripts.ezs_role_compare \
    --index data_available/agd/AGD-v2.7-R36/ec.sqlite \
    --run "$study/run" --prior "$prior_archives" \
    --references "$evaluation/evidence_stages.tsv" \
    --legacy "$evaluation/legacy_lookup.csv" --out "$study/results"
```

The replay checks archived input and output hashes and the four model identities against
the original report (use the same device type). It retains exact archived pair scores
and scores each missing sequence and structure combination once. It uses verified R36
ChEBI structures for previously excluded molecules. The existing molecular input checks
keep water and protons as equation terms only. An incomplete side is never promoted.
The replay writes edges.jsonl (terms, pair references and exclusions in negative,
positive order), extra.tsv (four scores and vote counts), and manifest.json.

Reference TSV fields: archive, gene_id, reaction_id (empty if not mapped), experimental_pmids
(empty if not cited). Include rows for every reference protein, including unmapped records.
The legacy CSV supplies archive, gene, equation; an empty equation means no verified
mapping. Use an independently checked mapping to AGD equation IDs. Results are known-link
retrieval diagnostics; unlabelled competitors are **not** measured negatives.

Scores below use the mean of the four heads per distinct protein–molecule pair.
Rescue takes the old maximum, falling back to the restored maximum only if empty.
All-max and all-mean use the union of old and restored pairs. Side takes the higher
of the two side means, ignoring empty sides. Rarity uses weights 1 + log(group
size / number of equations containing the molecule). Contrast averages after removing
ubiquitous inputs; if any member becomes empty, the whole group uses all-mean.
Tie-only orders by rescue, then by the restored-only mean if every tied member has one.

Apply the [R36 leaf rule](ezs650-research.md#what-qualifies-as-a-leaf)
to candidates, legacy and reference labels before building the evaluation
pool, sequence background and rankings. Unmapped labels are counted separately.
Supply Rhea master IDs in `master_id` (reference) and `master` (legacy)
to distinguish unmapped generic sources. See `audit.json` for exclusion counts.
Rank within open, strictly retrieved
candidates of the same archive, protein and exact EC set. Fixed means original scored
candidates; expanded includes restored candidates; only_new is the restored subset.
Cited panels remove other known links. Other-protein panels require another distinct
sequence for each equation in the EC set. Top ties share credit, pairwise ties count
half, and genes receive equal weight. Joint puts verified historical GPR support first.
The primary comparison is fixed vs its own before_mean or before_side (vs_matched),
otherwise rescue. For other_mean and other_side, vs_matched compares to target
sequence scores. Intervals resample EC sets 10,000 times. No multiple-test correction
or model refitting; do not choose a production threshold from these data.

For coverage on existing **automatic** research archives (not explicit replay):

```bash
conda run -n AlphaGEM python -m scripts.ezs_leaf_evaluate \
    --index data_available/agd/AGD-v2.7-R36/ec.sqlite \
    --candidates all_archives.csv --legacy legacy_coverage.csv \
    --references references.csv --out working/leaf-coverage
```

All three CSVs use `archive,gene,reaction` with R36 equation IDs. Supply all
pre-filter candidate rows (one per key). Labels can include `master` and
must include `experimental_pmids` for references. Optional `--gaps` takes
a cited subset with absent EC links. Output includes filtered CSVs,
`excluded.csv` and `metrics.json`. Coverage counts unique mapped keys.
An overlap measures retrieval, not precision or proof of catalysis.
