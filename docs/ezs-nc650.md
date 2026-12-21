# NC650: protein sequence and substrate SMILES

NC650 is an independent AlphaGEM research model for the binary pair task
in [EZSpecificity](https://doi.org/10.1038/s41586-025-09697-2). It is
trained from scratch on top of frozen encoders, **not** a recovered copy
of the authors' no-structure ablation or their 3-D classifier. There is no
docking, complex graph, EC, reaction product or family label in the model.
The scores are not proof of catalysis, reaction direction or a gene rule.
Use the [R36 scoring stage](ezs-nc650-stage.md) to run the four cold-seven
heads from the AlphaGEM CLI. They do not add reactions to a model.

## Resources

Use the AlphaGEM environment with the README's PyTorch and fair-esm steps.
Tested with PyTorch 2.9.0, fair-esm 2.0.0 and RDKit 2024.03.6. Use a CUDA
device supporting BF16 or omit `--device cuda` to use CPU. From the checkout:

- Install [ESM-2 650M](https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t33_650M_UR50D.pt)
  in `checkpoints/esm2_t33_650M_UR50D.pt` under `torch.hub.get_dir()`.
  Also install the companion [contact regression file](https://dl.fbaipublicfiles.com/fair-esm/regression/esm2_t33_650M_UR50D-contact-regression.pt)
  alongside the weights: the fair-esm loader reads it even though contact predictions are unused.
- Under `data_available/ezspecificity/zenodo-17981381/` place the original
  `src.zip` and `data/pretrain_model/grover_large.pt` from
  [the authors' archive](https://zenodo.org/records/17981381). Only the
  GROVER Python package is imported from the checksum-verified source.
  Both encoder checkpoints are checked before loading.
- For training, use the [same eight ESIBank input directories and split
  rules as the 150M baseline](ezs-no-complex.md#controlled-esibank-comparison).
  No paired structure files or author classifier weights are needed. The
  paper-all cohort filters by nonnegative structure index only to reproduce
  Table S2 counts. That index is never given to the network.
- Use a trusted local feature cache. For the random fold, allow about 13 GiB
  on disk for cached features plus space for weights and output. Reusing the
  cache skips encoding. A missing feature requires the original resources.
  For independent replications, fix software versions, device and cache:
  FP16 GPU and FP32 CPU ESM encoding can differ slightly before FP16 storage.
  The ligand schema includes RDKit version and hashes of source and weights.

## Train and score

Use a fresh output directory for each training stage. The first command
trains both variants in turn with exactly the same input pairs. We used
validation AP to choose the enhanced head for the second stage.

```bash
python -m src.ezs650_train --data data_available/ezspecificity/esibank-public \
  --resources data_available/ezspecificity/zenodo-17981381 --cache working/nc650-cache \
  --out working/nc650 --device cuda
python -m src.ezs650_train --data data_available/ezspecificity/esibank-public \
  --resources data_available/ezspecificity/zenodo-17981381 --cache working/nc650-cache \
  --variant enhanced --init working/nc650/enhanced/model.pt --epochs 18 --seed 3408 \
  --out working/nc650-refine --device cuda
python -m src.ezs_nc_eval --data data_available/ezspecificity/esibank-public \
  --run working/nc650-refine/enhanced
python -m src.ezs650_predict --checkpoint working/nc650-refine/enhanced/model.pt \
  --cache working/nc650-cache --resources data_available/ezspecificity/zenodo-17981381 \
  --pairs pairs.csv --fasta proteins.fasta --output working/nc650-pairs.csv --device cuda
```

Prediction uses `gene,smiles` (exact first FASTA header token), or
`sequence,smiles` without `--fasta`. Each original row receives an
uncalibrated `nc_score` and an `nc_pass` flag using the stored validation
threshold. The existing CSV loader rejects invalid or unresolved molecules,
duplicate FASTA IDs and sequences outside 1–1,022 residues. It neither
truncates sequences nor publishes partial results or overwrites files.

## What changed

- ESM-2 t33 650M: one 1,280-dimensional vector per residue, using layer 33
  as in the released code, excluding BOS and EOS. The article describes
  the penultimate layer. We follow the code, not that description.
- GROVER-Large: per-atom vectors of width 2,400; a global 4,885-dimensional
  feature including 85 ordered RDKit flags; plus a separate 1,024-bit
  radius-2 Morgan fingerprint. Batch molecules of equal graph padding
  width to avoid changes in GROVER messages when neighbors are padded.
- Both heads use two independent eight-head cross-attention layers at
  width 128. Residues query atoms and atoms query residues. Key masks
  and masked pooling exclude padding. The three-layer classifier receives
  the two masked means, both contextual means, GROVER global and Morgan.
- `restore` reproduces the exported atom feature (the same 1,200 columns
  twice), attention dropout 0.9 and six-input classifier. `enhanced` uses
  both distinct GROVER atom outputs, layer normalization, attention dropout
  0.15 and two learned summaries of query × context interactions. These
  changes were evaluated together, not as separate single-factor ablations.

## Evaluation protocol

The first stage uses seed 3407, up to 14 epochs of AdamW, batch size 128,
eight warm-up epochs to 0.0003, binary cross entropy and gradient norm
clipping at 8. Four epochs without improved validation AP stop training.
The optional second stage initializes from the selected head, checks its
feature version, variant, cohort, fold and data hashes, then starts a new
optimizer. The learning rate decays from 0.0002 to 0.000006 by cosine.
Evaluate and save an exponential moving average (0.995 old, 0.005 new)
of the trainable parameters, stopping after six non-improving epochs.
Neither stage fine-tunes ESM or GROVER. This differs from the authors'
training duration, schedule, sampling and complex-quality filters.

Select the checkpoint by validation average precision (AP) and set its
cutoff by maximum validation F1, preferring higher thresholds on ties.
Each variant directory contains `model.pt` (head and metadata),
`data_audit.json`, `history.json`, `metrics.json`, `val.csv` and `test.csv`.
The test identity is the full sequence hash and canonical isomeric SMILES.
A data hash mismatch prevents cross-fold or cross-cohort refinement.
The optional `cold-augmented` cohort follows the separate BRENDA protocol
in the baseline document; it does not implement the paper's all-source
double-cold evaluation.

CUDA epoch selection uses mixed precision. After loading the selected
weights, the classifier recomputes validation scores in FP32 to choose
the cutoff. Only then is it tested. Standalone scoring uses the same
FP32 classifier on cached features. This avoids batch-dependent BF16
rounding for close predictions. The selected epoch's training history
can therefore differ slightly from the final validation metrics.

## Results and limits

The pooled random fold 0 has 242,484 train, 24,181 validation and 56,483
test pairs across eight sources. The two rightmost columns are overlapping
halogenase subsets, not additional training sets. The 612-pair replay
matches the released complex ligand to the precise isomeric SMILES.
The 82-pair historical subset also matches AGD. All columns except AP
and within-EC are AUROC.

| Model | Pooled | Pooled AP | Within-EC | 612 | 82 |
|---|---:|---:|---:|---:|---:|
| Previous 150M | 0.8864 | 0.5745 | 0.6681 | 0.8159 | 0.7340 |
| NC650 restore | 0.8582 | 0.4863 | 0.5836 | 0.7502 | 0.6691 |
| NC650 enhanced | 0.8979 | 0.5685 | 0.6530 | 0.8089 | 0.7074 |
| NC650 enhanced after refinement | 0.9128 | 0.6294 | 0.7123 | 0.8456 | 0.7789 |
| Released full 3-D model, local replay | — | — | — | 0.9401 | 0.9064 |

The selected enhanced model used epoch 14 followed by epoch 8 of the
second stage. Within-EC measures concordance across 5,718 positive vs
negative comparisons in 870 BRENDA groups with fixed enzyme and EC.
Its improvement does not extend to every measure: on the 612 pairs AP
fell from 0.6379 (150M) to 0.6180 (refined) versus 0.8553 (full 3-D).
Neither replay is a blind benchmark. All 56 enzymes and 27 substrates
of the 82 pairs individually occur in the training tables. The paper's
[0.7198 and 0.7036](https://www.nature.com/articles/s41586-025-09697-2/figures/3)
are four-fold averages on unseen enzymes **and** unseen substrates for
the full model and the no-structure ablation, respectively. No such
generalization claim follows from this single random split.
