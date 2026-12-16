# Reproduce the EC retrieval benchmark

This is a frozen regression suite, not the interface for a new organism.
Start from the [EC handoff](ec-handoff.md) checkout, with the verified EC
coverage SQLite file and **complete** reviewed Swiss-Prot 2026_04 reference.
Keep the original archive layout under the resource root, including the
18 saved models and working directories referenced by
`outputs/v2-start-20261214/index-pin.json` and the 100 cases from
`outputs/ezspecificity-pilot100-20261216/100例.csv`.

```bash
conda run --no-capture-output -n AlphaGEM python -B scripts/ec_pilot/replay.py . results/pilot-input
conda run --no-capture-output -n AlphaGEM python -B -m scripts.validate_ec \
    --resource-root . --pilot results/pilot-input --index results/ec-coverage.sqlite \
    --output-dir results/validation
```

Use an unused destination for each step. Skip step 1 if the saved pilot input
already exists. The replay extracts 29 original direct annotations, recovers
eggNOG from full original tables and recomputes CLEAN and DeepEC on the other
71 proteins. It checks the archived ESM1b fingerprints, reusing matching
sequences for CLEAN and handling long proteins separately. It does not edit
the original worklists or train on held-out cases. Production archives use
only their original 98,351 direct targets in aggregate.

The full run rejects an incomplete reference and verifies the frozen cohort
before and after processing. It searches each pilot twice, once excluding
same accessions, sequences and truncated model inputs, plus the production
archives once. The original reference identifiers are projected to the same
release's labels for comparison only. That projection is not a rerun of the
historical Rhea pipeline or a measure of accuracy.

Read 报告.md, pilot100.csv, archives.csv and analysis.json alongside
reference_coverage.json. Output includes each underlying EC table and
handoff. No solver, model reconstruction, real EZSpecificity scoring or
phenotype comparisons are part of this benchmark.
