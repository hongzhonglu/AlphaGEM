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

In R36 both the mapping ledger and the side routes use only the paired
`annotation_pair` index for each passing EC. All proteins with the same
passing EC have access to the same equations for that EC. Preparation does
not query `activity.sqlite`, citations or rankings. Historical handoffs
that included a protein-specific supplement are [audit-only](reaction-decisions.md).

Alternatively supply `--index /path/to/AGD-v2.7-R6/ec.sqlite` with the
[R6 master and manifest](agd-formula.md#r6-annotation-catalogue) alongside it.
The mapping ledger then includes the whole EC evidence scope in
`annotation_pair`, including transport, closed and inherited entries.
Only rows marked `retrieved` in this ledger reach the request. Other statuses
explain a missing strict structure, a scope conflict, an unverified EC or a
transport equation. An inherited match remains a hypothesis about specificity.
The original v2.7 index retains its own validator and semantics.

The [R7 catalogue](agd-formula.md#r7-structural-instances-and-missing-ec)
uses the same command with its own paired master, manifest and EC index.
`r7_structure` and `r7_family` are **inherited retrieval evidence**. They
do not count as a separate predictor. The side ledger records the signed
ligand materials even for incomplete equations, without silently assigning
a substrate direction. No call is created for a protein solely because its
EC-free equation is present in that ledger.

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

## R36 route ledger

Use the same preparation command with the R36 `ec.sqlite`, sibling
`alphagem_master.sqlite` and `summary.json`. Three extra files are published
atomically alongside the original strict request:

- `route_sequences.json` maps each passing gene to its sequence, including
  genes with no strict hit or no indexed equation at all.
- `reaction_routes.tsv` keys each row by gene, EC, original `reaction_id`
  and `member_id` within this run. The original `result` and `basis` are retained.
  For a strict match the member is the original. For a non-strict origin,
  one row per distinct **same-EC** strict child points back to the existing
  strict match (`same_ec_child`); no additional request or vote is generated.
  Without such a child the member is empty and the route records a complete
  signed side (`one_side`), some individual ligands (`ligand_only`), or none
  (`no_ligand`). Other results, including transport and conflicts, stay separate.
  `flux_id` and `member_flux_id` report separate catalogue links; neither
  authorizes insertion or transfer of a parent's bounds.
- `reaction_materials.jsonl` records both sides of each distinct strict or
  non-strict metabolic hit by original equation ID. It includes current
  equation-specific ligand graphs, missing terms and exclusions. A child's
  materials are in its own record. Neither a sign nor a complete side implies
  that those compounds are substrates. R36 supplies no direction here.

`coverage_report.json` includes file hashes and counts under `routes`.
`by_gene_ec_origin` counts a multi-child origin once per gene and EC;
`rows` counts all expanded rows. Strict retrieval metrics and the
`ezs_request.json` contract are unchanged. The route ledger is not an inference
request. For read-only inspection, pass a connection from
`agd_union_interface.open_handoff_index` to `agd_routes.ReactionRoutes`
and call `for_ec` with a normalized EC.
