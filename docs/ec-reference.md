# EC-labelled Swiss-Prot reference for PLMSearch

This is the direct EC annotation database. It does not contain Rhea identifiers
and is independent of the template search used in homolog transfer. The
[UniProtKB](https://www.uniprot.org/uniprotkb?query=reviewed%3Atrue%20AND%20ec%3A%2A)
query is `reviewed:true AND ec:*`, release **2026_04**, with attribution to
the [UniProt Consortium](https://www.uniprot.org/help/license) (CC BY 4.0).

## Create or resume a local reference

Run from the checkout in the AlphaGEM environment. Use a directory specific
to this release. Never put downloaded source data or model files into Git.

```bash
conda run --no-capture-output -n AlphaGEM python -m src.ec_reference \
  data_available/ec_reference/uniprot_2026_04 --download --catalogue-only

conda run --no-capture-output -n AlphaGEM python -m src.ec_reference \
  data_available/ec_reference/uniprot_2026_04 --shard-size 1024 --token-budget 4096
```

The first command only retrieves and verifies source data and exports the
lookup catalogue. The second also builds vectors. These can be combined by
omitting `--catalogue-only` on the first command. For offline setup copy the
exact archived `source.tsv.gz` and `taxa.tsv.gz` into that directory and
omit `--download`. Both downloads check the UniProt release. The module
verifies both uncompressed content digests, entry counts and the complete
accession join, even offline. A new upstream release requires a separately
reviewed snapshot and a new directory. Never relabel a newer download.

The local ESM1b checkpoint `esm1b_t33_650M_UR50S.pt` must match the pinned
AlphaGEM model. The default uses resident FP32 on CUDA if available or CPU
otherwise. Set `ALPHAGEM_ESM_STREAM_GPU=1` for AlphaGEM's layer streaming
on a smaller GPU. Keep the execution mode, token budget and shard size
unchanged on resume. A single writer lock protects the vector build. Repeat
the second command to validate every committed shard and resume the rest.

On a snapshot update, pass `--previous-reference /path/to/previous-release`
to the second command. Supply a separate trusted, completed EC directory
with its original sources, manifest and vector shards. The builder checks
the old snapshot against its own digests, re-derives its full-sequence keys
and verifies the checkpoint, pooling recipe and every shard. Matching vectors
are reused before looking in `--cache-root`. Each receiving shard records
the donor release, fingerprint and reuse count. Only missing full sequences
are embedded. The new source alone supplies accessions, taxa and EC labels.
Search still accepts only the currently pinned release.

Optional `--cache-root working` is only for **trusted local** AlphaGEM
embedding caches (legacy Python pickle). Reuse requires matching model,
layer, truncation, pooling, FASTA and vector file digests and an exact match
of the full sequence. Accessions and old Rhea vector IDs are never cache keys.
Input truncation is 1,022 residues; the query and reference use the same
legacy ESM1b layer-33 averaging, including the legacy end token for longer
sequences. Keep full-sequence identity distinct from equal truncated inputs.

## Data and verification

The pinned source contains 279,887 entries. It retains 238,477 proteins with
at least one complete numeric EC (14,910 with multiple ECs), 256,968 unique
accession–EC pairs, 5,821 ECs and 202,248 unique full sequences. The 41,410
entries with only partial or provisional labels remain in the source archive.
A reviewed record does not imply experimental validation of every annotation.
EC aliases and AGD coverage are checked downstream, not in this archive.

| File | Meaning |
| --- | --- |
| `source.tsv.gz`, `taxa.tsv.gz` | UniProt streams: sequences and raw EC labels; taxon IDs and names. Joined by accession. |
| `proteins.fasta` | One full sequence per SHA-256 header. |
| `protein_ec.tsv` | One accession and EC pair per row; includes sequence and model input digests, length, taxon ID/name and release. |
| `ec_reference.sqlite` | Indexed `sequence`, `protein`, `protein_ec` and `meta` tables. |
| `catalogue.json` | Hashes of the three exported catalogue files. Its presence alone never enables search. |
| `embeddings/*.npz` | Zero-copy hard links to the numbered root shards; keys and FP32 values are usable without pickle. |
| `manifest.json` | Atomic build state, source and model identities, shard hashes, cache provenance and complete reference digest. |

A shared sequence is searched once; all its accession-specific EC lists and
taxa remain available. Different proteins can share an input digest after
truncation. Never treat matching accession, sequence or truncation hashes
as independent tool votes.

```python
from src.ec_reference import ECReference

reference = ECReference("data_available/ec_reference/uniprot_2026_04")
for shard_id, vectors in reference.iter_shards():
    for sequence_sha256, embedding in vectors.items():
        records = reference.records(sequence_sha256)
        # Each record contains accession, ecs, organism_id, organism_name,
        # sequence_sha256, input_sha256 and length.
```

`ECReference` rejects unfinished releases, inconsistent source metadata and
missing or corrupted shards. Iterate without concatenating all matrices;
each dictionary maps sequence SHA-256 to a CPU tensor of width 1,280.
Only a completed build has `reference_sha256`. Use it to bind a search run
to the complete set of upstream labels, model parameters and shards.
