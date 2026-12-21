# AGD direct annotation with EZSpecificity

This page describes the original 3-D model. See the [NC650 R36 stage](ezs-nc650-stage.md)
for the four trained AlphaGEM heads without a complex or docking.

This is an incremental stage for saved tool calls. It uses the [AGD v2.7
structure index extended with EC evidence](agd-specificity.md#look-up-specific-reactions-by-ec).
Run it alone for direct evidence, or [during an AGD write](agd-insertion.md#check-new-assignments-with-ezspecificity)
to check independently resolved assignments. It does not rerun searches or
derive GPRs. Both AlphaGEM.py and its compatibility wrapper src/main.py
support these modes. The default legacy pipeline and the older experimental
`database` scorer remain independent.

## Installation and invocation

Place the trusted external checkout at `tools/EZSpecificity/` under the
resource root (a symlink is fine), or supply `--ez-root`. This directory
contains the upstream `src/` and `saved_model/`, not species outputs.
Keep the code, checkpoint files and feature data outside Git. Use the
[optional CPU runtime](agd-specificity.md#score-the-public-overlap) in the
AlphaGEM environment. Only the structure_sequence **complex** model is
supported. The default is general fold 0, batch size 4; select folds 0–3
with `--ez-fold` and change batching with `--ez-batch-size`.

From the checkout, with a saved target directory named `target`:

```bash
conda run -n AlphaGEM python AlphaGEM.py --annotation-backend agd --ez-stage \
  --work-dir working/target --index working/ec.sqlite \
  --specificity-threshold 0.44 --ensemble-threshold 0.4 \
  --output-dir working/target/ezspecificity/run-01
```

Equivalent: `python -m src.agd_ez_stage` with the same arguments after
`--ez-stage`. Supply `--resource-root` for an external resource tree.
The AGD master defaults to
`var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite`
there; override with `--annotation-db`. Use the frozen Rhea 143
`raw/rhea.rdf.gz`, `raw/rhea2uniprot_sprot.tsv` and
`full/rhea-audit/rhea_full_audit.jsonl` from the same resource tree.

## One batch across all four sources

The work directory basename supplies the target name. Required inputs:

| File under working/target | Evidence used |
| --- | --- |
| target.fasta | Full normalized target sequences |
| target_homoleft_maxsep.csv | CLEAN EC calls (existing input filter > 0.7) |
| target_deepec_result/DeepECv2_result.txt | DeepEC EC calls |
| eggec2target.xlsx | eggNOG EC and KEGG reaction calls, one tool vote |
| target_rheaid_plmsearch.xlsx | PLMSearch Rhea IDs, including generic accessions |

The stage consumes the recorded calls, not a reannotation of the reference
proteins. It cannot recover omitted upstream calls. A missing file is an
input error, distinct from a verified empty table.

1. Resolve each tool assertion in its own scope. EC queries retain all
   qualifying AGD equations. Generic Rhea calls use only verified paths
   from the stated parent. Direct Rhea calls require a verified equation.
   A KEGG call needs one Rhea master without conflicting AGD links.
2. Require a supported test direction: an explicit directional Rhea call
   or one consistent direction in Swiss-Prot. Reject ambiguous, conflicting
   or bidirectional evidence. This proposes an assay side only. Signed
   master coefficients, not AGD bounds, determine the compounds on that
   side. The ChEBI exclusion list in `src/agd_ez_catalogue.py` omits
   currency compounds from the specificity test, not from the equation.
   If a remaining ligand is unsupported, reject the whole test for that
   equation. No model site or physiological direction is inferred.
3. Deduplicate full sequence + canonical isomeric SMILES by content hash.
   Use one model load and one batch stream per run. Responses remain
   attached to their full pair IDs, not row order. Sequences must contain
   1–1450 standard residues. The ligand must be a connected supported
   graph with 2–280 heavy atoms.
4. Require **every** remaining substrate to clear `--specificity-threshold`
   (minimum sigmoid score ≥ 0.44 by default, range 0–1). A competing equation
   containing the same tested ligands can block a vote, even if its
   direction is unknown. Other untestable equations retain their own
   rejection reason; passing a test is not a claim of exclusive activity.
   Multiple distinct reactions may pass. There is no top-one rule.
5. Count each original source once per target gene and AGD reaction:
   CLEAN 0.2, DeepEC 0.2, eggNOG 0.3, PLMSearch 0.1. EZSpecificity is
   not a fifth vote. Support requires ≥ `--ensemble-threshold` (default
   0.4, range 0–0.8). These settings are operational, not calibrated
   accuracy claims. Threshold rejection is not proof of absent activity.

The 0.44 default is a working cutoff, selected for positive-class F1 on
82 public, deduplicated fold-0 test pairs from one family. It tied with
0.43 on a 0.01 grid. Compared with 0.80, recall went from 60.9% to 87.0%
and precision from 87.5% to 76.9%. This is a retrospective pair-level
comparison, not validation of reaction assignments or of other folds.
Pass `--specificity-threshold 0.80` to reproduce the previous cutoff.

## Target feature contract

`--ez-features` defaults to `<work-dir>/ezspecificity/features/`.
A FASTA alone cannot supply all inputs to this checkpoint. A trusted
external producer must supply the actual target features, not the public
benchmark, embeddings pooled across residues, or zero vectors. The
adapter implements scoring from these files, not docking or feature
generation. No target labels are required.

- `enzymes/<sequence_sha256>.npz`: scalar `sequence`, per-residue
  ESM2 `embedding` with shape [sequence length, 1280].
- `substrates/<smiles_sha256>.npz`: scalar `smiles`, GROVER `grover`
  [heavy atoms, 2400] in the supplied SMILES order, and `grover_mean`
  [4885]. Morgan bits are computed locally. No pickled arrays.
- `complexes/<pair_id>.pdb` and `.sdf`: a single-chain pocket with
  one-based full-sequence residue numbering and a matching single 3D
  heavy-atom ligand, in the same coordinate system. SDF atom maps are
  zero-based positions in the supplied SMILES. Graph, stereochemistry,
  residue identities and contact within the checkpoint cutoff are
  checked. These checks cannot establish a pose's accuracy.
- `manifest.json`: immutable file SHA-256 values. For a request produced
  by the stage, the trusted producer can obtain the exact relative paths
  with `feature_paths(pair)` and seal the **completed** files once:

```python
import json
from pathlib import Path
from src.ezspecificity_batch import feature_paths, index_features

root = Path("working/target/ezspecificity")
pairs = json.loads((root / "run-01/request.json").read_text())["pairs"]
paths = [feature_paths(pair) for pair in pairs]
index_features(root / "features", pairs)
```

If any required pair lacks inputs, the stage stops with exit 2. It
publishes only `request.json` (includes actual sequences, structures,
source scopes, excluded terms and pair IDs) and `report.json` with status
`blocked`. Supply the complete pack and run again in a new output directory.
Malformed tool inputs or invalid catalogues fail before publishing a
request. A run with no applicable pairs reports `nothing_to_score`; it
does not invoke a model or label anything as scored.

## Results and threshold changes

A completed run adds `scores.json` (raw logits, uncalibrated sigmoid,
weights, configuration, feature and request digests), `decisions.json`
(per-claim and per-equation decisions) and `evidence.json` (deduplicated
gene–reaction source votes with support/reject status). This last file
is **not** a complete GPR or a `--decisions` input to the model writer.
Only the supported rows are positive direct evidence. Neither rejection
nor a blocked run deletes any existing homolog-supported reactions.

To change just the thresholds, give the same inputs and fold, a new
`--output-dir`, and `--reuse-from` pointing at a previous scored directory
instead of `--ez-features`. The previous run's feature snapshot is reused;
if features change, run fresh inference. No scores are reused across
different requests or checkpoints. Output directories are never overwritten.
