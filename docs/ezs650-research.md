# NC650 research: independent protein–molecule scoring

Use the [four NC650 heads and encoder resources](ezs-nc650-stage.md#resources).
The scoring unit is one normalized protein sequence and one isomeric SMILES.
No EC, reaction, AGD index, docking result or substrate direction is needed
to call the scorer. The reaction workflow is a separate caller.

## Score an explicit pair list

```bash
conda run -n AlphaGEM python -m src.ezs650_pairs \
  --pairs pairs.csv --fasta proteins.faa --device cuda --output-dir working/pair-study
```

Supply CSV columns `gene,smiles` with FASTA (exact first header token), or
`sequence,smiles` without FASTA. Additional input columns are preserved.
Use a new output directory and optionally set `--resource-root` to a checkout
with assets. Default device: CPU. Invalid sequences, unresolved atoms,
missing FASTA keys, mismatched sequences and incomplete predictions stop
publication. `scores.csv` retains input order and repeated rows;
`nc650_pairs.tsv` contains each distinct pair once. `report.json` records
input, feature, checkpoint and output fingerprints.

For Python callers, `src.ezs650_pairs.MolecularBatch.add(sequence, smiles)`
returns a stable pair ID; `batch.score(ensemble, cache, resources)` returns
rows in `PAIR_FIELDS` order. All four heads see the same inputs. A protein
over 1,022 residues uses evenly spaced, overlapping 1,022-residue ESM2
windows with stride at most 768. Average vectors for each covered residue
before passing the full sequence to attention. Research CPU protein features
use a separate cache under `research-cpu`. The long-sequence policy has not
been calibrated on independent long-protein labels.

## Use the scorer from AlphaGEM

```bash
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd --ez-stage \
  --ez-model nc650-research --fasta proteins.faa --device cuda \
  --output-dir working/research
```

Replace `--fasta` with `--work-dir` or `--prepared-dir` as in
[standard NC650](ezs-nc650-stage.md). Even a prepared bundle needs the
paired R36 index and master in the resource root: the adapter verifies
the original side materials and retrieves additional molecular drawings.
The direct annotation threshold remains 0.4. EC conflicts, unverified ECs,
transport and absent equations stay in the route ledger, outside metabolic
pair scoring. No changes are made to gene rules, model bounds or direction.

Separate mode: replace the input with `--research-targets targets.tsv`
(header `gene_id`, `sequence`, `reaction_id` in that order, tab separated).
This explicitly replays supplied R36 metabolic equations. It requires
unique gene–reaction keys and consistent sequences. It cannot be mixed
with EC input or counted as automated retrieval.

## How scores are mapped back

The adapter handles each side independently and keeps valid participants
even if a neighbour is unsupported. Approved currency molecules except
water and protons can be scored. A parent never inherits a child's score.
Where neither side has a usable molecule, try an existing connected
drawing with uncertain stereochemistry or element support. Last resorts
are an existing Mg drawing with radical flags restricted to Mg, or the
representative metabolite's single ModelSEED publisher record with matching
formula and charge. A key discrepancy is marked `key_unconfirmed`.
These are **drawing-only diagnostics**, not new chemical identities.
The adapter never fills missing scores with zeros or generates structures.

- `nc650_pairs.tsv`: deduplicated scores as for standalone use.
- `nc650_sides.tsv`: molecule-to-pair links, roles, sources, missing terms
  and side completeness. The two signs are stoichiometric, not physiological.
- `nc650_reactions.tsv`: one row per gene and leaf equation with origin ECs,
  number of usable sides, windowing, currency-only flag and the unweighted
  mean of distinct pair means. `complete_side` means at least one side has
  usable input and no unresolved terms. `partial_only` and `drawing_only`
  are separately identified. No encodable input gives
  `no_encodable_molecule`, a blank score and an incomplete report.
- `nc650_excluded.tsv`: the other gene–equation readouts with exclusion
  reasons, for auditing only. Both tables retain their own pair means.
- `nc650_routes.tsv` includes `reaction_exclusion`. The v2 report records
  the full scoring counts, leaf counts, exclusion counts and hierarchy hashes.

### What qualifies as a leaf

Check the full paired R36 release, not a gene's short list. Resolve aliases,
ignore self-links and withdrawn instances, and exclude every parent in
`replay_active_instance`, `generic_instance` and `fatty_instance`, including
intermediate nodes. Exclude explicitly generic parents even without children.
The pinned Rhea 143 supplement covers approved subclass links and explicit
variable terms (GENERIC, POLYMER or formula R). Apply these to AGD only with
verified mappings. A shared EC, a missing structure or a bare cross-reference
does not establish parenthood. A parent never supplies a label to its children:
each leaf needs its own retrieval evidence. A gene can have zero leaves.
The rule applies to automated retrieval and explicit replay; the independent
pair scorer and the original route and side ledgers retain their full scope.

To regenerate the small supplement from the pinned R36 master, Rhea RDF and
audit ledger, run `python -m scripts.build_agd_leaf_sources --resource-root .
--out /tmp/agd_leaf_rhea.json` with a new output path. Compare with
`src/agd_leaf_rhea.json` before replacing it and updating its digest in
`src/agd_leaf.py`. No RDF download or processing is needed at inference.

The pair mean is a descriptive statistic. It cannot establish catalysis
or admit a reaction into a metabolic model. The original `--ez-model nc650`
retains its strict side and length rules.
Citation lookup and reference rankings are available only as a separate
[offline audit](reaction-decisions.md) of completed scores. Older handoffs
with activity supplements require [re-preparation](ezs-nc650-stage.md).
