# Verifying a concrete catalytic activity

This optional R36 check answers one question: does the submitted sequence
have a cited catalytic activity for this leaf equation retrieved via a passing EC?
An EC used to find a reaction is not necessarily an EC reported for that reaction.
It runs after [EC preparation](ec-handoff.md) and
[NC650 research scoring](ezs650-research.md). The homology workflow and
the default CLI are unchanged. The research scorer is still usable alone.

## Resources and commands

Install the paired AGD R36 master and EC index, Swiss-Prot 2026_04 EC and
PLMSearch reference, [DIAMOND refresh index](ec-refresh.md),
[KO table](ec-prescore.md#eggnog-ko-supplement), [activity supplement](agd-activity.md)
and [NC650 resources](ezs-nc650-stage.md#resources). Build the additional
read-only catalogue once using the same pinned UniProt activity download
as the activity supplement, Rhea 143 audit and KEGG crosswalk. The resource
root can be another checkout containing the assets. Keep the pinned
`data_available/ec_reference/uniprot_2026_04/source.tsv.gz` at runtime:
records with partial ECs can disprove a unique sequence match even though
they are absent from the search index.

```bash
conda run -n AlphaGEM python -m src.reaction_evidence_build \
    --resource-root . --activities activities.tsv.gz
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd --ez-stage \
    --ez-model nc650-research --verify-activities --resource-root . \
    --fasta proteins.faa --device cuda --output-dir working/activity-run
```

The builder creates `data_available/agd/AGD-v2.7-R36/specificity/` with
14,162 cited activity records, 3,836 unambiguous KEGG links and a manifest.
It requires a balanced, approved, non-transport Rhea equation, complete
chemical identity, live equation verification and an unambiguous AGD leaf.
A prior source cross-reference cannot bypass live verification. Never
replace the AGD master with this catalogue. Incompatible releases or changed
files require a coordinated rebuild and review of the pinned checksums.

Replace `--fasta` with `--work-dir working/<archive>` to use an existing
worklist or `--prepared-dir <prepared>` to use a verified FASTA handoff
containing its own `target/`. For an archived handoff without `target/`,
score first without `--verify-activities`, then bind the original work
directory as below. This second command reuses existing scores without
running the four EC tools or NC650 again. Omit `--work-dir` if the prepared
directory already contains `target/`.

```bash
conda run -n AlphaGEM python -m src.reaction_decisions \
    --resource-root . --prepared-dir working/scored/prepared \
    --scored-dir working/scored --work-dir working/archive \
    --output-dir working/verified
```

Use a fresh output directory. Explicit replay targets, self-exclusion
benchmarks and strict-side NC650 scores are incompatible. Missing original
eggNOG records for a nonempty cohort, inconsistent EC votes, absent scores
for a retained equation, wrong checkpoints or mismatched chemical inputs
stop publication. An empty but verified worklist is valid.

## Decision and audit trail

1. Reconcile counted evidence with the per-source columns, EC total and
   route origins. A tool counts once per gene and full EC; the gate is
   **≥0.4**. A parent is never a specific functional label.
2. Retain separate EC paths even when they converge on one leaf. Require
   the full sequence, a verified equation and an ECO:0000269 PubMed citation
   for that catalytic clause, never just its direction. Accept an EC claim
   only if that clause explicitly supplies the passing EC and the R36
   association is open, strict and not inherited only.
   A known reference ID with a conflicting sequence cannot be rescued by
   another ID. An unregistered FASTA ID requires exactly one accession for
   that full sequence across the entire pinned Swiss-Prot EC source.
   A gene can pass for multiple reactions, or none.

   If the cited clause omits EC, a single complete protein EC with only
   compatible partial labels may retrieve the equation. Require that EC
   to pass, no conflicting explicit activity for that equation and a
   strict, open, EZ-ready metabolic leaf linked to an existing flux record.
   The path must be retrieved and non-inherited or an exact supplement
   matching the same accession, Rhea master, publication set and lookup
   basis. A transfer alone cannot qualify. Accept the **reaction only**;
   this never creates an EC association in AGD or a model insertion.
3. Record other-sequence support from PLMSearch (>0.9) and DIAMOND
   (identity ≥30%, both coverages ≥70%, E ≤1e−10), excluding worklist
   accessions and matching search inputs. Count shared sequences once in
   the union. Only directly mapped eggNOG KEGG reactions provide equation
   support. These channels are correlated; they do not add EC votes.
   A protein's sole compatible EC is a lookup key, never an explicit
   catalytic EC. Resolve transferred PLMSearch ECs before the KO support
   count, best-hit supplement, transfer check and ranking. A cached external
   reference set may narrow the eligible pool but cannot add to it.
   Transfer, frequency and NC650 scores do not override step 2.
4. Mark non-inherited paths and paths with specific support or an applicable
   target citation as priority for review. If a gene–EC group would be empty,
   keep the entire group in view. This flag never filters the output or
   changes the decision.

Read `annotations/` in integrated mode or the output directory in standalone mode:

- `reaction_annotations.tsv`: one accept/reject per gene and leaf.
  **Migration from v1:** `annotation=accept` identifies a cited activity.
  Use nonempty `accepted_ec` for explicit EC claims. With
  `reason=cited_reaction_only`, the Rhea master and PMIDs support the reaction,
  `accepted_ec` is empty and `model_action=no_write`. The `ecs` column lists
  retrieval paths, never assigned ECs. Scores
  are means of distinct pairs separated by ordinary participants, currency
  and diagnostic drawings. A missing role has an empty mean. Neither sign
  identifies the physiological substrate.
- `reaction_scope.tsv`: one row per EC path, with support, reference
  sequence hashes, accession, direct citations and separate lookup citations.
- `unmapped_ec.tsv`: passing gene–EC groups without a leaf and their route
  or hierarchy exclusions. Below-gate calls stay in `function_scores.tsv`.
- `report.json`: schema `reaction-annotations-v2`, cohort counts, file
  fingerprints and separate counts for `accepted_with_explicit_ec` and
  `accepted_reaction_only`. Their sum is the number of accepted pairs.

A rejection means insufficient evidence for this assertion, not inactivity.
An acceptance is a **database lookup**, not a prospective prediction.
No result in these files is an insertion request. Reuse or insertion still
requires [independent model evidence](agd-insertion.md) for the exact equation,
Boolean GPR, compartment and bounds. Do not delete an existing reaction on
the basis of this verifier.

## Compare external references

Add `--rank-activities` to either command above that verifies activities.
The integrated command requires both `--verify-activities` and
`--ez-model nc650-research`. A completed score bundle needs no new inference:

```bash
conda run -n AlphaGEM python -m src.reaction_decisions \
    --resource-root . --prepared-dir working/scored/prepared \
    --scored-dir working/scored --work-dir working/archive \
    --rank-activities --output-dir working/ranked
```

The extra `reaction_ranking.tsv` has one row per gene, canonical EC and
leaf in `reaction_scope.tsv`. It preserves the original annotation reason.
Score only within the same complete EC, after resolving transferred EC
numbers with the R36 registry. An external reference must explicitly cite
that catalytic EC and map to a strict, open, non-inherited equation. Exclude
worklist accessions (including sequence aliases) and identical PLMSearch
inputs. Different accessions for one full sequence count once per equation.

| Basis | Meaning |
|---|---|
| `nearest_plm` | Highest PLMSearch similarity strictly above 0.9, with the number of distinct supporting sequences breaking ties. |
| `frequency_only` | No qualifying similarity hit. Use only the number of distinct supporting reference sequences, below all qualifying hits. |
| `no_reference` | No qualifying external reference. Leave rank blank, including when the target itself has a direct citation. |

`n_reference_sequences` is the number of external sequences for this EC
and equation, not the number above the search cutoff. `best_references`
contains the full-sequence digests tied at the best qualifying similarity.
Zero in `best_plm` denotes no such hit. Equal keys share competition ranks
(1, 1, 3); `top_ties` is the number at rank 1, or zero for an unranked group.
DIAMOND and eggNOG support are shown for context. Neither the target's
annotation nor an NC650 score breaks ties. Frequency is a database prior,
not a probability that this protein catalyses the reaction.

In a retrospective held-out test of 506 protein–EC groups, the EC-macro
first-place citation recovery was 82.24%, compared with 81.36% for frequency
alone. The paired 95% interval for the difference includes zero. This test
fixed the EC and required at least two externally documented equations. It
also excluded shared papers and matching organism identifiers or normalized
species names between a target and its references. These additional
benchmark exclusions do not apply to a normal FASTA run. Unlabelled
alternatives are not experimental negatives. This ranking is opt-in and
does not authorize adding a model reaction or excluding lower ranks.
