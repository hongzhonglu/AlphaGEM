# Lite: offline sequence–molecule classification

This is an independent research baseline, not a release of the authors'
EZSpecificity model. The input is an existing pair of a protein sequence
and a concrete molecular graph. A positive pair label is not a full
reaction, product, EC assignment, GPR or insertion decision. Neither
AlphaGEM entrypoint calls this code.

## Representation

Frozen ESM-2 150M layer 30 is averaged in eight contiguous sequence bins
(640 values each). The same bins give eight residue composition features.
The molecular input consists of 2,048 chiral radius-2 Morgan counts
(clipped at 255) and twelve scaled 2-D descriptors. No complex, docking,
source ID, structure index, target label or EC is a predictor.

- `global`: mean of the eight projected bins.
- `region`: add a molecule-conditioned weighted mean of the bins.
- `lite`: add a learned bias from ten dimensionless composition–descriptor
  products and a soft mixture of three small output heads. This changes
  two components together. It is not an isolated test of either one.

Sequence bin weights are neither contact probabilities nor physical
coordinates. The bias is a statistical prior, not an energy function.
The frozen encoder's memory and input processing costs are additional
to the head. The torch hub ESM-2 150M weights alone are about 565 MiB.

## Fit and replay

Use the AlphaGEM environment with fair-esm, PyTorch and RDKit as for
[NC](ezs-no-complex.md). The encoder accepts 1–1,022 residues; it does not
truncate longer sequences. Protein and molecule registries must be
unique after normalization. Use zero-based row IDs. Only use explicit
observations or published labels with their provenance recorded. Do not
substitute zero for an unmeasured result.

The example assumes a prepared NPZ registry containing `protein`,
`composition`, `counts`, `descriptors`, and a split NPZ with integer
`train` and `val` matrices whose first three columns are protein row,
molecule row and binary label. To build a registry from normalized lists
use `src.ezs_lite_features.feature_tables(sequences, molecules, device, cache)`.
Check the registry and fold fingerprints together before fitting. Split
by normalized identities across all sources **before** forming the arrays.
The fitter checks for repeated pairs in/between train and validation;
caller-owned test isolation and cold endpoint checks are still required.

```python
import numpy as np
from src.ezs_lite_train import Tables, fit, predict
from src.ezs_lite_replay import load_model, save_model

with np.load("features.npz", allow_pickle=False) as features:
    tables = Tables(features, "cpu")
with np.load("fold.npz", allow_pickle=False) as fold:
    train, val = fold["train"][:, :3], fold["val"][:, :3]
model, chosen, history = fit(tables, train, val, "region")
save_model("head.pt", model, chosen)
restored, cutoff = load_model("head.pt")
logits = predict(restored, tables, val[:, :2])
calls = logits >= cutoff
```

The default seed is 3407; train for 20 epochs with AdamW and a one-cycle
schedule. Each fresh fit uses only unique training proteins for normalization.
Maximum validation F1 selects the epoch, then MCC, then earliest epoch.
Ties between validation thresholds pick the larger threshold. For a separate
training imbalance control, pass `training_groups` to `fit`: one nonnegative
source ID per training row. The loss weights are proportional to the inverse
square root of the source count and normalized to mean one. This changes
the effective class distribution. Group IDs are not used for inference.

To replay an existing labeled panel using the frozen checkpoint, independently
of the training registry:

```python
import pandas as pd
from src.ezs_lite_replay import predict_pairs
from src.ezs_binary_audit import binary_summary

panel = pd.read_csv("panel.csv", keep_default_na=False)
logits, cutoff = predict_pairs(panel[["sequence", "smiles"]], "head.pt")
print(binary_summary(panel["label"], logits, cutoff))
```

This API preserves row order and repeated pairs. Supply a deduplicated
panel to avoid counting observations twice. Checkpoints store the RDKit
version and input layout. Use the original encoder, device precision and
split for exact replay. CPU and CUDA floating point differences can
change a decision exactly at a threshold. The cutoff is a raw logit, not
a probability. It is specific to the validation task, not universal.
Evaluate both precision and recall, confusion counts and MCC in addition
to F1. Report experimental results separately from constructed negatives.
Do not use the test panel to change checkpoints or thresholds.
