# Verifying a concrete catalytic activity

This optional R36 check answers one question: does the submitted sequence
have a cited catalytic activity for this leaf equation under the passing EC?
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
root can be another checkout containing the assets.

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
2. Retain separate EC paths even when they converge on one leaf. Accept a
   path only when the full sequence matches, the same catalytic clause
   explicitly supplies that EC and an ECO:0000269 PubMed citation, and
   the verified R36 association is open, strict and not inherited only.
   A known reference ID with a conflicting sequence cannot be rescued by
   another ID. An unregistered FASTA ID requires exactly one accession for
   that full sequence in the EC reference. The same gene can pass for more
   than one reaction, or none.
3. Record other-sequence support from PLMSearch (>0.9) and DIAMOND
   (identity ≥30%, both coverages ≥70%, E ≤1e−10), excluding worklist
   accessions and matching search inputs. Count shared sequences once in
   the union. Only directly mapped eggNOG KEGG reactions provide equation
   support. These channels are correlated; they do not add EC votes.
   A protein's sole compatible EC is a lookup key, never an explicit
   catalytic EC. Transfer, frequency and NC650 scores do not override step 2.
4. Mark non-inherited paths and paths with specific support or an applicable
   target citation as priority for review. If a gene–EC group would be empty,
   keep the entire group in view. This flag never filters the output or
   changes the decision.

Read `annotations/` in integrated mode or the output directory in standalone mode:

- `reaction_annotations.tsv`: one accept/reject per gene and leaf. Only
  accepted paths contribute to `accepted_ec`, Rhea masters and PMIDs. Scores
  are means of distinct pairs separated by ordinary participants, currency
  and diagnostic drawings. A missing role has an empty mean. Neither sign
  identifies the physiological substrate.
- `reaction_scope.tsv`: one row per EC path, with support, reference
  sequence hashes, accession, direct citations and separate lookup citations.
- `unmapped_ec.tsv`: passing gene–EC groups without a leaf and their route
  or hierarchy exclusions. Below-gate calls stay in `function_scores.tsv`.
- `report.json`: cohort counts, decisions and file fingerprints.

A rejection means insufficient evidence for this assertion, not inactivity.
An acceptance is a **database lookup**, not a prospective prediction.
No result in these files is an insertion request. Reuse or insertion still
requires [independent model evidence](agd-insertion.md) for the exact equation,
Boolean GPR, compartment and bounds. Do not delete an existing reaction on
the basis of this verifier.
