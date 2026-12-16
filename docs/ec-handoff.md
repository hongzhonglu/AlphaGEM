# EC-first direct annotation

Install the original three annotation tools, the [Swiss-Prot EC reference](ec-reference.md)
and the [EC coverage projection](ec-coverage.md). A finished reference is required:
a partial shard set must never pass as a complete search.

```bash
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd --ez-stage --prepare-only \
    --work-dir working/target --index /path/to/coverage/ec.sqlite --output-dir results/run1
```

For a fresh submission replace `--work-dir working/target` with `--fasta input.faa`.
This runs the four tools on the submitted proteins and saves the new archive
under `results/run1/target`. An archived run uses its existing direct annotation
subset, CLEAN, DeepEC, eggNOG and original ESM1b cache. The template workflow is
independent. The default reference is data_available/ec_reference/uniprot_2026_04
under `--resource-root`; override it with `--ec-reference`. Use a new destination.
The optional `--exclude-self` control filters accession and sequence/model-input
identity from PLMSearch only.

The [source scores](ec-prescore.md) count each tool once per normalized EC.
At the inclusive 0.4 cutoff the reader joins the **entire** EC scope in
`ec_specific`, without consulting a Rhea parent or assigning a substrate
direction. Input and resource errors stop publication.

- `function_scores.xlsx` and its TSV copy contain accepted and rejected scores.
  `protein_ec_evidence.tsv` records the origin of each vote. PLMSearch hit and
  aggregate tables and their manifest are retained alongside the scores.
- `ec_reaction_mapping.tsv` lists each passing gene/EC and reaction with basis,
  or an explicit reason why the query has no concrete equation.
- `ezs_request.json` uses `agd-ec-handoff-v1`. Each entry in `assignments` is a
  unique gene and AGD ID with all its passing ECs. Sequences are keyed by gene
  and equations by reaction ID. Each term retains its original slot, signed
  rational coefficient, role, metabolite ID and structure. Inputs and the
  full request (excluding request_sha256 itself) are content-addressed.
- `coverage_report.json` counts passing, retrieved, unmapped and deduplicated
  results. `prepared` or `nothing_to_score` describes retrieval only. These are
  neither scored v1 pairs nor reaction/gene decisions and cannot be supplied
  to the model writer. Subsequent direction, substrate and ambiguity checks
  are still required before inference.
