# Offline evaluation of EZSpecificity binary labels

Use this only with a held-out classification panel. A citation lookup, an
unreported reaction and an unmeasured substrate are not negative observations.
This command has no link to genome annotation, model selection or reaction
insertion. It prints JSON and does not update any checkpoint or deployed cutoff.

```bash
conda run -n AlphaGEM python -m src.ezs_binary_audit path/to/panel.csv
```

Required CSV fields, with fictitious identifiers:

```csv
fold,split,pair_id,label,label_source,score
0,val,A,1,assay,0.8
0,val,B,0,assay,0.2
0,test,C,0,assay,0.7
0,test,D,1,assay,0.81
```

* Use one score convention and one model per fold; larger scores mean label 1.
  Supply the same validation and test identities when comparing models. Hold out
  test data before tuning. All reported metrics are per fold.
* Use `assay` for actual measurements with an explicit endpoint and detection
  rule. Use `published_binary` for a benchmark's original binary labels,
  including constructed negatives. Evaluate these populations separately.
  A source tag is a declaration; the reader cannot verify the assay itself.
* Before export, use stable pair IDs from normalized full sequence and substrate
  identities, retaining stereochemistry. Check actual training overlap separately;
  this reader rejects duplicate IDs within a fold, including validation/test overlap.
  For replicate structures of one measured pair aggregate logits before thresholding;
  resolve conflicting labels against the source, or disclose/exclude all affected
  pairs. Do not fill missing scores with zero.
* For a conditional EC evaluation, restrict the panel to a verified EC and a
  consistent assay endpoint. Do not assign a family's EC range to each protein.
  Evaluate a single-class test subgroup with a previously locked threshold via
  `binary_summary`; never fit the threshold to that subgroup.

The validation cutoff maximizes F1, preferring the larger cutoff on ties.
The fixed threshold is inclusive. Both classes are required in validation.
Test reports contain TP, FP, TN, FN, precision, recall, specificity, F1 and
Matthews correlation coefficient (MCC). Undefined denominators produce JSON
`null`. All-negative test panels remain visible. For paper parity report
AUROC and average precision on original rows separately; these are not
classification acceptance criteria. A measured substrate label does not
establish a specific chemical product or a complete reaction.
