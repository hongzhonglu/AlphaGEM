# Direct PLMSearch EC calls

Run from the checkout after installing PLMSearch resources and building
the versioned EC reference. An archived work directory `target` must
contain target.fasta, target_homoleft.fasta, target_embedding.pkl and
target_embedding.manifest.json. Only use trusted local embedding caches.

```bash
conda run -n AlphaGEM python -m src.use_plmsearch_ec \
    --work-dir working/target --output-dir working/target/ec-search \
    --ec-reference data_available/ec_reference/uniprot_2026_04
```

The complete target cache is checked against the normalized FASTA and
the ESM checkpoint and pooling recipe. Only the submitted protein subset
is searched. No reference model or Rhea accessions are used. The original
PLMSearch rounded cosine/product rule applies, with a separate strict
`--plm-ec-threshold` (default 0.9). This does not alter homolog transfer.

The new directory contains plmsearch_ec_hits.tsv (per target, reference
accession and EC, with full-sequence, truncated-input and accession
identity flags), plmsearch_ec.tsv (one call per target and complete EC,
best score, distinct reference count), and plmsearch_ec_manifest.json
(input and table fingerprints). Counts and similarity are not extra votes.
Use `--exclude-self` to filter identical accessions, sequences and effective
model inputs before aggregating; this only decontaminates PLMSearch,
not the other tools' training data.
