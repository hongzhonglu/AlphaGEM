# AGD structures and EZSpecificity

These commands inspect the AGD v2.7 reaction catalogue, run a registered
EZSpecificity example and diagnose target feature coverage. They do not
make reaction or GPR assignments, alter a reconstruction, or change the
default annotation backend. The separate [writer](agd-insertion.md)
requires resolved target decisions. The older `annotation.sqlite` schema
is not interchangeable with AGD.

Run from the repository root. Use the AlphaGEM environment and a new
output path for each command. Set `EZ_ROOT` to the trusted local
`enzyme_specificity_public` checkout. Data, models and runtime source are
external to AlphaGEM. The registered example is the older public
`data/small_family/halogenase` snapshot and the general
`saved_model/complete-full-random-all-0-complex/run_0` checkpoint, not a
family-specific model. A differently packaged release is not a substitute.

## Build a derived SQLite index

```bash
conda run -n AlphaGEM python -m src.agd_specificity index \
  --db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --output working/agd-ez.sqlite
```

Keep the master and the native template hashes unchanged. The index
retains all EC links. `catalogue.status` distinguishes annotation-only rows,
closed intervals, open transport and open metabolic reactions. For the
last category, `term` retains both sides (including the exact signed
coefficient, slot and positional role). A role is not a target compartment.
`compound` retains the representative ID and its own SMILES, not a union
of external aliases. RDKit 2024.03.6 checks formula, formal charge,
connectivity and wildcard atoms before emitting an isomeric SMILES.
Missing stereochemistry stays unspecified. Do not infer a substrate,
direction or model eligibility from that string.

Use `src.agd_specificity.open_index(path)` as a context manager for
verified, read-only queries. For example, bind the EC to the parameter:

```sql
SELECT e.reaction_id, r.status, t.slot, t.coefficient, t.role,
       t.metabolite_id, c.status AS graph_status, c.smiles
FROM ec_link e JOIN catalogue r USING(reaction_id)
LEFT JOIN term t USING(reaction_id)
LEFT JOIN compound c USING(metabolite_id)
WHERE e.ec = ? ORDER BY e.reaction_id, t.slot;
```

## Score the public overlap

```bash
OMP_NUM_THREADS=4 conda run -n AlphaGEM python -m src.agd_specificity score-public \
  --index working/agd-ez.sqlite --ez-root "$EZ_ROOT" --output working/agd-public.json
```

Inference uses the external SS code and serialized public features. The
tested optional CPU runtime uses torch 2.9.0, torch-geometric 2.7.0,
torch-scatter 2.1.2, torch-cluster 1.6.3, pytorch-lightning 2.5.0.post0,
ray 2.40.0, easydict 1.13, lmdb 1.7.5 and PyYAML 6.0.2. Use matching PyG
binaries for the installed torch build. The other commands do not load
this runtime.

Use the original fold-0 test rows whose CSV substrate graph occurs in
an EC-linked open AGD metabolic reaction. The upstream field `reaction`
is an index into the substrate features, **not** an AGD reaction ID.
Bind each row to its complete protein sequence, isomeric graph and
structure index; check the stored complex and prohibit silent filtering,
reordering and ligand-only fallback. Report the raw logit and uncalibrated
sigmoid. An SDF marked `isomeric_smiles_differ` matches connectivity only.
Shared EC and graph hits are diagnostic. Neither proves a transformation.
Some chemical pairs recur across the original random splits; this is a
runtime check, not an independent generalization benchmark.

## Check an archived target

```bash
conda run -n AlphaGEM python -m src.agd_specificity audit-target \
  --index working/agd-ez.sqlite --ez-root "$EZ_ROOT" \
  --work-dir working/pichi_plm_copt_20261206 --output working/agd-pichi-coverage.json
```

This diagnostic reads the archived target FASTA, CLEAN, eggNOG and DeepEC
outputs without running a search. It preserves all EC alternatives and
compares the target sequences and chemical graphs to registered example
metadata. Non-substrate terms do not have to be scored. No overlap writes
a blocked report and returns 2. Even a match is a metadata observation:
no public labels or scores are transferred to targets. Target inference
requires its own validated residue features, substrate features and paired
complexes. The current commands cannot generate them from FASTA.
