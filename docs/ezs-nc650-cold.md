# NC650: enzymes and substrates both held out

This is a separate benchmark for the [no-complex head](ezs-nc650.md).
A random-split classifier is ineligible: the same enzymes and substrates
occur individually in its supervised data. Initialize a fresh classifier
for every fold. Only unsupervised protein and ligand encoder features
are shared. No coordinates, docking, EC or family identifier are model
inputs. The evaluation does not modify reaction assignments.

## Population

Use the public [ESIBank](https://drive.google.com/drive/folders/1-lfpKPhmf_P837UBfgUt_7R00_f45DtA)
`all_split` tables for BRENDA, Duf, Esterase, Gt_acceptor, Nitrilase,
Phosphatase and Thiolase. Follow the baseline's
[lookup layout](ezs-no-complex.md#controlled-esibank-comparison), supplying
`all_split/{training,val,testing}_datas_{0,1,2,3}.csv` per source. The
released halogenase example provides random folds, not the corresponding
double-cold folds. It is excluded from all seven-source train, validation
and test sets. Do not substitute a random fold or call this a full
replication of the paper's eight-source ablation.

1. Require a nonnegative structure index as a population filter, matching
   the Table S2 proxy in the earlier random-split controls. No complex
   files are read. The proxy cannot reproduce all original quality filters.
2. Resolve source-local row indices before pooling. Normalize complete
   sequences and canonical isomeric SMILES. Drop invalid pairs and all
   contradictory observations; collapse exact duplicates within each
   split. For shared identical records, BRENDA takes precedence.
3. Reserve both endpoints from every eligible test row before validation,
   then both from validation before training. Even the usable half of a
   rejected eligible row is reserved. Either endpoint matching a protected
   identity disqualifies a pair, including across sources. This is exact
   identity exclusion, not a sequence-cluster or molecular-scaffold split.
4. Persist per-input hashes, counts, rejection reasons and a sorted
   sequence-hash/SMILES/label digest for each partition. The `cold-seven`
   cohort is distinct from `cold-augmented`, which tests BRENDA only.

## Reproduce

Install the [ESM and GROVER resources](ezs-nc650.md#resources). Run this
command once per fold, replacing both instances of 0 with 1, 2 and 3
respectively. Each output directory must be new.

```bash
python -m src.ezs650_train --data data_available/ezspecificity/esibank-public \
  --cache working/nc650-cache --resources data_available/ezspecificity/zenodo-17981381 \
  --cohort cold-seven --variant enhanced --fold 0 --out working/cold/fold0 --device cuda
```

On large GPUs, add `--resident` to build both token tables directly in
device memory instead of staging the protein table on the CPU. It keeps
the same sampler, slab boundaries, order and feature precision. This
uses more GPU memory and less host RAM.

Do not use `--init`. The enhanced cross-attention architecture is the same
as the previous NC650 experiment. There is no initialization from supervised
random-split weights. Only validation average precision selects the epoch.
The released code and checkpoints of the general model inform this schedule:

- Seed 3407. AdamW defaults including weight decay 0.01. BCE with equal row
  weights, gradient clipping at 8, nominal batch 128 on a single device.
  Length-bucketed batches include the final partial batch. The author's
  released continuation used 4 devices × 16 examples × 2 microbatches.
- Learning rate 0.000005 at epoch 1, linearly increasing to 0.0003 at epoch
  9. After 11 consecutive misses at relative tolerance 0.0001 (PyTorch
  plateau patience 10), halve the rate down to a minimum of 0.000005.
- Stop after 60 validation checks without any AP increase. The local
  upper limit is 200 epochs. Save only the highest-AP weights. No cosine
  continuation or averaging. FP32 logits on the entire validation partition
  are used for checkpoint selection. At the selected epoch use maximum
  validation F1 on probabilities to set the cutoff. Test exactly once.

This restores the optimizer policy of the available full-model code;
it does not establish the authors' unreleased ablation settings. The
[paper](https://doi.org/10.1038/s41586-025-09697-2) describes a batch of
32, 0.000006 warm-up start and learning-rate-based stopping. The released
configuration and checkpoint callbacks differ. We use one GPU, no
distributed metric aggregation, no paired graph and no structure quality
whitelist.

For the [150M control](ezs-no-complex.md), use the same folds with
`python -m src.ezs_nc_train --cohort cold-seven` and the corresponding
data, fold, device, cache and output flags. Its learning rules are unchanged.
The control tests the complete training setups, not just encoder size.

```bash
python -m src.ezs650_eval --data data_available/ezspecificity/esibank-public \
  --runs working/cold/fold0/enhanced working/cold/fold1/enhanced \
    working/cold/fold2/enhanced working/cold/fold3/enhanced \
  --output working/cold/summary.json
```

The evaluator recomputes the folds, checks identities, labels, checkpoint
hashes and thresholds, and reports the unweighted mean and sample SD of
four test metrics per measure. It does not pool predictions across unlike
cutoffs. Per-source AUROC and AP are omitted for single-class subsets but
all rows contribute to the global measure. Within-EC concordance uses only
unambiguous BRENDA pairs with matching complete ECs. A high global AUROC
does not guarantee correct ranking of alternative substrates for one enzyme.
