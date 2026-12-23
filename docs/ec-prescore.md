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
| eggNOG | `eggec2<name>.xlsx`, EC only, never the KEGG reaction column | 0.3 |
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
