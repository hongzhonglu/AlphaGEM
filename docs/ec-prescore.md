# Direct EC annotation before AGD lookup

The four sources vote once per target protein and complete EC. This stage does
not resolve reactions, assign GPRs, choose substrates, invoke EZSpecificity or
modify a draft. Use the AGD prepare-only entry point to run the full handoff.
The legacy Rhea workbooks are not inputs to EC scoring.

## Source archives

`src.ec_fasta.prepare_fasta(fasta, work, root)` takes a protein FASTA, an unused
directory and the AlphaGEM runtime resource root. It normalizes IDs, rejects
duplicates and empty or internally stopped sequences, and submits **all**
proteins without choosing a species template. It stores the normalized sequence
file twice (`<name>.fasta` and `<name>_homoleft.fasta`) to declare this worklist.
For archives from ordinary homolog transfer, use the existing reduced worklist.

The fresh route requires the AlphaGEM environment, ESM1b, the installed CLEAN
application, [DeepProZyme](RESOURCE_INSTALLATION.md#deepec-runtime), DIAMOND, and
eggNOG-mapper with the full `eggnog_proteins.dmnd` and annotation databases.
The bundled tools are run in separate temporary directories. CLEAN uses the
same ESM1b layer 33 mean as the PLM query cache up to 1022 residues; beyond
that it uses its own extraction to preserve its truncation and pooling rules.
DeepEC checks the optional DIAMOND fallback exit code. eggNOG uses automatic
taxonomic scope and reads the named EC column. No installed tool is patched on
disk. The completed directory contains the three outputs, raw eggNOG records,
tool logs, the target cache, and `ec_fasta_manifest.json` with file checksums.

## Voting and audit

Use `src.function_prescore.prescore(work, plm_dir, output, targets=ids,
normalize=normalizer, reference_sha256=expected, plm_threshold=threshold)`.
Paths name the archive, a completed EC reference search and an unused output
directory. Supply canonical target IDs as a set. The index-bound normalizer
returns either a full EC or None, optionally paired with a reason; the audit
retains the input EC and the normalization decision. With no normalizer this
function only checks numeric EC format.

| Tool | Input | Vote |
| --- | --- | ---: |
| CLEAN | `<name>_homoleft_maxsep.csv`, confidence strictly above 0.7 | 0.2 |
| DeepEC | `<name>_deepec_result/DeepECv2_result.txt` | 0.2 |
| eggNOG | `eggec2<name>.xlsx`, backed by the raw KO if EC is absent; no KEGG reaction votes | 0.3 |
| PLMSearch | `plmsearch_ec.tsv` checked against `plmsearch_ec_hits.tsv` | 0.1 |

A source cannot vote twice via aliases, repeated calls or multiple reference
proteins. Distinct ECs on a multifunctional enzyme are independent. Only
scores **at least 0.4** are returned as a sorted list of records containing
`gene_id`, `ec`, `sources` and `score`. These are evidence weights, not
calibrated probabilities. A threshold miss is not a negative activity label.

- `function_scores.xlsx` and `function_scores.tsv`: each gene/EC with at
  least one valid vote, source contributions, sum and pass flag.
- `protein_ec_evidence.tsv`: raw EC fields, normalization, source scores,
  counted weights and exclusions, including tools with no EC. PLM rows contain
  reference and identical-sequence counts; the search's hit file preserves IDs.
- `report.json`: source fingerprints, policies, counts, file checksums and
  status. A verified empty worklist is valid and returns an empty list.

CLEAN and DeepEC must account for every submitted gene; eggNOG and PLMSearch
can have sparse results. Structural errors, absent files, mixed releases,
inconsistent per-reference counts or scores, and stale sequence fingerprints
stop publication. The search manifest is required; `allow_unbound=True` is
only for tests with isolated tables and is never enabled by the production
entry point. New FASTA archives are verified against their own manifest.

## R36 preparation

Install the KO table below, the [Swiss-Prot alignment index](ec-refresh.md)
and the [activity index](agd-activity.md) before preparing a new FASTA.
Existing prepared bundles are replayed with their recorded evidence.
Only if a gene has no usable complete DeepEC call, a consensus among close
alignments can fill its 0.2 slot. This cannot add a CLEAN vote or overwrite
an existing DeepEC call. See `alignment_consensus` in the evidence table,
`ec_refresh.tsv` for decisions and `ec_refresh.json` for parameters and hashes.
PLMSearch and this fallback can share references. Their weights measure
support under this rule, not independent probabilities. The 0.4 threshold
is applied before any activity lookup. Activity evidence supplies equations,
never EC votes.

## eggNOG KO supplement

Install a local copy of the [KEGG KO→EC table](https://rest.kegg.jp/link/enzyme/ko)
from 2026-12-23, 10,157 links. The installer validates SHA-256
`08d4b7b35fe76a8178d7d991ce77f7c51fb6063bc4ba6d684e1ab7cd15ca1894`.
The online resource can change; a different snapshot requires a reviewed
version update, not a silent replacement.

```bash
conda run -n AlphaGEM python -m src.eggnog_ko /path/to/ko_ec.tsv --resource-root .
```

The AGD EC handoff uses `data_available/ec_reference/ko_ec.tsv` under
`--resource-root`. It reads the original `test<name>.emapper.annotations`
on the same worklist as the workbook, including KO-only hits excluded from
older workbooks. Fresh FASTA runs bind the raw table to their input manifest.
A historical workbook without the raw file keeps its direct calls and reports
`ko_supplement: legacy_no_raw` in `coverage_report.json`. Empty worklists
report `no_targets`. With raw data, a missing or altered crosswalk, incomplete
identity flags, or conflicting EC presence stops the handoff.

Python callers can enable this via `prescore(..., ko_index=path, normalize=...)`
with the AGD normalizer. One eggNOG vote is added only when all conditions hold:

- The raw EC field is empty or `-`, and there is no workbook EC.
- Exactly one KO maps to exactly one complete EC that is current in AGD.
- PLMSearch found the same EC above 0.9 from a different accession,
  sequence and model input. An identical hit alone cannot trigger recovery.

The KO is not an extra tool. The ordinary 0.3 eggNOG and 0.1 PLMSearch
weights reach 0.4 jointly; this is not independent experimental support.
`eggnog_ko.tsv` records raw fields, options, qualifying hit counts and
decisions for each target. Recovered `protein_ec_evidence.tsv` rows use
`ko_unique_current`, a blank raw EC, the supporting KO as reference in
the `release` field, and the non-self hit count. The report binds input
and audit hashes, and the handoff includes the KO audit in its prescore digest.
