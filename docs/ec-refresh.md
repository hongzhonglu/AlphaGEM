# Missing-EC fallback using the current Swiss-Prot catalogue

This alternative to fitting new neural weights supplements the homolog search
inside the DeepEC slot. It cannot count as both DeepEC and CLEAN. It cannot
increase a protein's existing complete DeepEC assignment, alter a reaction
record or bypass the four-tool gate.

From the AlphaGEM environment, with the existing 2026_04 EC catalogue, AGD
R36 and DIAMOND 2.1.10 installed, use a fresh destination:

```sh
conda run -n AlphaGEM python -m src.ec_refresh --resource-root .
```

The index lives under `data_available/ec_reference/uniprot_2026_04/refresh`.
The builder checks the pinned catalogue, sequence files and R36 registry,
maps only resolved current ECs and publishes DIAMOND, sequence labels and
checksums together. Each distinct sequence is indexed once. All accessions
and their complete label sets remain available.

`refresh_calls(sequences, existing, index, output)` in `src.ec_refresh` accepts
a mapping of normalized target IDs to full sequences, a mapping of those IDs
to their original complete DeepEC calls (omit targets with none), the index
directory, and a private staging directory. It returns additional
`(gene, ec)` pairs. The caller should count each pair only once as DeepEC and
publish the audit with its normal outputs. The scorer never uses PLM hits or
the target labels to decide which EC wins. The two searches can share
reference proteins; they are not independent biological confirmation.

## Decision procedure

1. Skip targets already assigned a complete EC in this slot.
2. Require a single DIAMOND alignment with at least 65% identity, 90%
   coverage of each sequence and E-value ≤ 1e-20. No top-k cutoff.
3. Reject any reference matching the query accession, sequence, or first
   1,022 residues (the legacy model input). Only then find the highest
   bit score and retain all remaining hits scoring at least 95% of it.
4. Require identical complete EC sets across all retained accessions.
   Multiple ECs additionally require at least two distinct supporting
   sequences. Conflicting or unsupported evidence supplies no vote.
5. Record all attempted targets and outcomes in `ec_refresh.tsv` and the
   recipe, index fingerprints, input digest and counters in `ec_refresh.json`.
   Process failures and incomplete reference labels raise errors.

## Retrospective regression

```sh
conda run -n AlphaGEM python -m scripts.validate_ec_refresh \
  --resource-root . --out working/ec-refresh-evaluation
```

Use the original 18 worklists, the frozen EC scores under
`outputs/ec-v2-20261216/full/archives`, archived UniProt catalytic activity
records from the Rhea recall study, and a new output directory. The script
compares the baseline of each tool to giving that tool the exclusive fallback
instead; these are **alternatives**, never two votes for one alignment.
The 0.7 CLEAN score threshold is inherited from the archived scores.

There are 98,351 targets including one empty archive. Metrics on exact
Swiss-Prot accession and sequence matches cover 2,875 targets and 3,083
EC assignments. Precision denotes agreement with these labels, recall
denotes recovery of them, and F1 is their harmonic mean. Unknown targets
are counted separately from scored labels. The cited subset additionally
requires a catalytic activity with the same explicit EC and a PubMed
ECO:0000269 assertion. It measures retrieval, not substrate specificity.

| Setting | Label agreement | Recall | F1 | Cited ECs found / 262 |
|---|---:|---:|---:|---:|
| Archived DeepEC | 84.97% | 79.37% | 82.07% | 172 |
| DeepEC + fallback | 85.66% | 83.88% | 84.76% | 185 |
| Archived CLEAN | 92.24% | 64.39% | 75.84% | 172 |
| CLEAN + fallback, alternative only | 93.74% | 81.12% | 86.98% | 195 |

The enhanced rows above exclude **all** 18 worklists' accessions and model
inputs from the new search (`panel_holdout`), including other species.
The DeepEC fallback adds 219 calls across labelled and unlabelled targets
(139 labelled). With ordinary per-target exclusions it adds 231 calls
(139 labelled). No per-archive metric with a defined baseline dropped in
the final replay. This is a development comparison: the first nine archives
in the inventory informed the 65% identity floor. A preliminary intersection
of conflicting multifunctional EC sets produced a mismatch in the remaining
archives, so the final rule requires full agreement. The benchmark therefore
is not a blind test. Labels, related sequences, indirect annotations and
training sets may overlap. The holdout applies only to the new search, not
to the archived models. Fresh independent data is needed to quantify
generalization, especially for proteins without reviewed EC labels.
