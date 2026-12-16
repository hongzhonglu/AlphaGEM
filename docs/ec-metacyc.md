# MetaCyc cross-check of EC gaps

This read-only audit compares the original 2,038 AGD gaps with **MetaCyc
records archived by ModelSEED**. It uses the [frozen provenance table](https://api.github.com/repos/ModelSEED/ModelSEEDDatabase/git/blobs/f803157b3fd294962acb71f6fdb1ab1686de38f0),
not a live MetaCyc release or an independent experimental label set.
The 20,173 source reactions are checked against the pinned Git tree,
blob and SHA-256 before the audit. AGD v2.7 and the coverage projection
must pass their existing integrity checks.

```bash
conda run --no-capture-output -n AlphaGEM python -m scripts.audit_ec_metacyc \
  --resource-root . --index outputs/ec-v2-20261216/coverage/ec.sqlite \
  --output-dir outputs/ec-v2-20261216/metacyc
```

Use an unused output directory. The tool reads the two existing local files
`modelseed-2026/raw/github-tree.json` and
`full/modelseed-metacyc-independent-review/MetaCyc_reactions.tsv` under
`var/reaction-integration/`. It does not download, modify the index or update models.

- `gaps.tsv` retains every original EC, even when several numbers transfer to
  one successor. `exact_raw_ids` counts literal source labels. `normalized_ids`
  counts distinct source reactions after applying the same EC normalization on
  both sides. Split, deleted and invalid labels cannot support a lookup.
- `matches.tsv` records each normalized gap–MetaCyc pair once. Direct IDs
  are AGD `reaction_accession` links; citation IDs come from EC-matched
  `reaction_ec_evidence` rows naming the MetaCyc source. A citation does not
  establish reaction identity. `master_*` and `index_*` compare the directly
  linked targets to AGD and the specific-equation index; `citation_index_*`
  checks cited targets separately. Another EC is a discrepancy only if
  **none** of a target's normalized ECs agree. Missing labels do not count as
  discrepancies. Nonempty but disjoint direct and citation sets are flagged
  separately from multiple possible targets.
- `summary.json` binds the files to their sources. `scope` partitions the
  original gaps, giving direct links precedence over citations. Other counts
  are overlapping counts of original gaps with at least one such observation.

The frozen snapshot has 1,829 literal matches and 1,929 normalized matches
(1,854 unique successor ECs). Of the latter, 86 have direct AGD links, 1,835
have citations only, and 8 have neither. Another 74 have no normalized source
match and 35 lack a usable EC. Direct and citation targets are disjoint for
at least one accession in 25 gaps. These are identifier-level discrepancies,
not evidence of a chemical contradiction. A textual equation and an EC label
do not validate every signed participant against AGD; the audit cannot add
any reaction or EC link.
