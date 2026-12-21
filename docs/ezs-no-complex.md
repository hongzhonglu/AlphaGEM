# Sequence and SMILES research baseline

AlphaGEM NC is a separately trained binary pair classifier. It is **not**
the authors' EZSpecificity "w/o structure" checkpoint from
[Fig. 3b](https://www.nature.com/articles/s41586-025-09697-2/figures/3).
It does not consume an EC, product, coordinate, structure index, protein
structure or docking result. It does require a specific substrate SMILES.

The model is experimental: it did not reliably rank alternative substrates
within an enzyme and EC. Never substitute its scores for the production
EZSpecificity evidence or interpret a pair score as a GPR, a direction or a
complete equation. `AlphaGEM.py` and the legacy pipeline do not import it.

## Reproduce

Use the AlphaGEM environment including the separate PyTorch and fair-esm
installation in the README. Tested on RDKit 2024.03.6, fair-esm 2.0.0 and
PyTorch 2.9.0. The first run needs the standard ESM-2 150M weights in the
torch hub cache or internet access to download them. The classifier
checkpoint contains the trained head, normalization and threshold, not ESM.

From [the paper's ESIBank folder](https://drive.google.com/drive/folders/1-lfpKPhmf_P837UBfgUt_7R00_f45DtA?usp=drive_link),
use `ESIBank/brenda/` as the data directory. It must contain
`enzymes.csv`, `reaction_smiles.csv` and
`all_split/{training,val,testing}_datas_0.csv` (use the corresponding
number for other folds). If present, `reaction.csv` is cross-checked against
the SMILES lookup. No LMDB or complex files are needed.

```bash
python -m src.ezs_nc_train --data data_available/ezspecificity/esibank-brenda \
  --cache working/nc-cache --out working/nc-fold0 --fold 0 --device cuda
python -m src.ezs_nc_eval --data data_available/ezspecificity/esibank-brenda \
  --run working/nc-fold0
python -m src.ezs_nc_predict --checkpoint working/nc-fold0/model.pt \
  --pairs pairs.csv --output working/nc-predictions.csv --cache working/nc-cache --device cuda
```

Use a new output directory per run and a new prediction filename. CPU is
the default. Pass `sequence,smiles` in a CSV, or `gene,smiles` together with
`--fasta proteins.fasta` using the exact first header token. Additional
columns are copied but not scored. The encoder accepts 1–1,022 residues;
longer inputs, ambiguous IDs and invalid molecules stop prediction before
output is published. It does not split or truncate a protein. The results
are `nc_score` (uncalibrated sigmoid) and `nc_pass` (score ≥ validation
cutoff). No universal cutoff is established.

## What is fitted

- Fixed ESM-2 layer 30 embeddings are averaged in eight contiguous sequence
  bins. The cache separates FP16 CUDA and FP32 CPU. On a trusted local disk,
  reuse it only with the same ESM weights. Minor rounding differences can
  occur across devices or batches.
- RDKit produces four chiral Morgan count vectors, one per radius 0–3,
  each hashed into 4,096 bins. The model combines these with projected
  sequence bins by bidirectional attention and a binary classifier.
- Hold out test identities first, then validation identities. Remove exact
  sequence or canonical isomeric substrate overlap, duplicate pairs and
  contradictory pairs. This does not imply disjoint homology families,
  scaffolds or perfectly unique fingerprints. Standardization uses only
  training proteins. Select the epoch by validation average precision (AP)
  and its threshold by maximum validation F1, never test performance.
- `data_audit.json` records source hashes and exclusions. `metrics.json`
  records training history, threshold and checkpoint hash. `val.csv` and
  `test.csv` contain the identity and score for each retained observation.
  The optional evaluation joins the held-out metadata **after** scoring,
  requiring an unambiguous complete EC and matching original and decoy EC.
  It compares each positive with each negative for a fixed sequence and EC.
  Ties count half. Groups without both labels contribute no comparisons.

## Validation boundary

For four published BRENDA all_split folds, mean test AUROC was 0.7173,
mean AP 0.2037, and mean positive fraction 0.0965. Within a fixed sequence
and EC, the mean of four fold-wise concordances was 0.5072 across 7,775
comparisons; giving each eligible group equal weight within a fold yielded
0.4983. The 82-pair public halogenase replay yielded fold-wise AUROCs
0.433, 0.428, 0.475 and 0.483. The inputs, sampled negatives and retained
rows differ from the published structure-based evaluation. These numbers
are not a replication of the reported ablation or evidence of superiority.

## Controlled ESIBank comparison

Use `--cohort` to change the training population, keeping the network and
validation rules fixed. The default `brenda-cold` uses the BRENDA directory
described above. Other cohorts take its parent, laid out as follows:

- `brenda/{enzymes.csv,reaction_smiles.csv,random_split/}`
- `small_family/<name>/{enzymes.csv,substrates.csv,reactions.csv,random_split/}`,
  where names are Duf, Esterase, Gt_acceptor, Nitrilase, Phosphatase,
  Thiolase and halogenase. The six non-halogenase families and BRENDA
  are from the ESIBank folder above. The halogenase example is in
  [the authors' public archive](https://zenodo.org/records/17129896)
  under `enzyme_specificity_public/data/small_family/halogenase`.

Each random_split directory needs the training, val and testing CSV files
for fold 0. For example, from the checkout root:

```bash
python -m src.ezs_nc_train --data data_available/ezspecificity/esibank-public \
  --cohort paper-all --out working/nc-paper-all --device cuda --cache working/nc-cache
python -m src.ezs_nc_eval --data data_available/ezspecificity/esibank-public \
  --run working/nc-paper-all
```

The three `paper-*` controls use fold 0 of the public random split. Requiring
a nonnegative structure index matches the counts of enzyme IDs, reaction IDs,
positives and negatives in Supplementary Table S2 (323,783 rows). The index
is only a population filter. It is never fed to the model or required in
prediction. This does not establish which rows the authors actually loaded.
Within a partition remove contradictory pairs and collapse exact duplicates.
Reserve each key for its earliest partition (train, then validation, then test),
including conflicting keys. Before restricting training sources, freeze the
same pooled validation and test sets in all three arms. Thus every arm uses
family labels for validation. The inputs to a new pair can have appeared
individually in training. The EC ranking audit only uses BRENDA rows.

| Gradient training sources | Cohort | Pooled test AUROC | 82-pair replay AUROC |
|---|---|---:|---:|
| BRENDA only | paper-brenda | 0.7991 | 0.4827 |
| BRENDA and six families except halogenase | paper-six | 0.8756 | 0.5004 |
| All eight | paper-all | 0.8864 | 0.7340 |

For the separate double-cold control, set `--cohort cold-augmented --fold N`
and provide the original `brenda/all_split` files for that fold. This adds
only the seven families' random fold 0 training pool to the original BRENDA
training fold, excluding any extra record with either held-out identity.
It keeps the original BRENDA validation and test pairs unchanged. Across
four folds, mean AUROC rose to 0.7243, AP was 0.2030, and within-sequence,
within-EC concordance was 0.5128. The higher random-split performance is
not evidence of reliable substrate selection for novel inputs.
