# EC-first AGD lookup

This optional index is a read-only lookup layer for saved EC calls. It preserves the
AGD v2.7 master and the complete [previous EC projection](agd-specificity.md).
A hit identifies an equation to inspect, not the enzyme's substrate, a direction,
a GPR, or a reason to open a closed reaction. A transferred identifier may describe
a translocase; a soluble equation linked to its historical number does not establish
transport topology.

## Rebuild and audit

Use the AlphaGEM environment (RDKit 2024.03.6). Supply the original verified
`ec.sqlite` from the previous projection, the AGD master and these pinned inputs:

- [ENZYME enzyme.dat](https://ftp.expasy.org/databases/enzyme/enzyme.dat),
  04-Nov-2026, SIB Swiss Institute of Bioinformatics, CC BY 4.0.
- [KEGG EC to reaction links](https://rest.kegg.jp/link/reaction/enzyme) as downloaded
  2026-12-16; the input is the original TSV with EC in column one.
- Swiss-Prot 2026_04, `reviewed:true AND ec:*`, TSV gzip with `Entry`, `EC number`
  and `Sequence`. Only the per-code counts are used and pinned here; the search
  reference is independently versioned. Presence in Swiss-Prot is not reaction evidence.
- Under the supplied resource root: the existing Rhea 143 whole-equation audit,
  MNXref 4.5 reaction properties and ModelSEED snapshot
  `fb980c79c119f7e29ccfdd7ce88e01a42d2650cc` (including its reaction TSV files).
  See `_PINS` in `src/agd_ec_coverage.py` for paths and SHA-256 values.

```bash
conda run --no-capture-output -n AlphaGEM python -m src.agd_ec_coverage build \
  --resource-root . \
  --db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --index working/ec.sqlite --enzyme working/enzyme.dat \
  --reviewed working/reviewed.tsv.gz --kegg working/kegg-ec-reaction.tsv \
  --output working/ec-coverage.sqlite
conda run --no-capture-output -n AlphaGEM python -m src.agd_ec_coverage audit \
  --index working/ec-coverage.sqlite --gaps-csv working/ec-gaps.csv
```

Use unused output paths. Downloads are not implicit. If any source has been
replaced with a new version, obtain the matching snapshot. Updating pins requires
a new audit, including the raw denominators and evidence for additions. The database
is published after SQLite integrity, foreign key, and release digest checks.

## Consumer contract

```python
from src.agd_ec_coverage import open_coverage, normalize_ec_reason

with open_coverage("working/ec-coverage.sqlite") as db:
    ec, reason = normalize_ec_reason(db, "EC:4.4.1.8")
    if ec is not None:
        links = db.execute(
            "SELECT reaction_id, basis FROM ec_specific WHERE ec=? ORDER BY reaction_id",
            (ec,),
        ).fetchall()
```

Normalize before grouping tool votes. Only four positive numeric fields count.
Follow single-destination transfers through to a current entry; reject deleted,
split, missing-destination or incomplete identifiers. Unlisted complete identifiers
retain their exact number with `unverified` status, never a guessed alias.
`normalize_ec(db, raw)` returns just the code or `None`.

- `ec_specific` is unique on canonical EC and AGD reaction. `ec_origin` retains
  every route, including coalesced aliases. An unmodified direct mapping takes
  precedence over an alias. No extra vote follows from multiple origins.
- `ec_specific_baseline` contains all 18,522 original pairs, including those now
  deleted or split. Original `ec_link`, `ec_trace`, `catalogue`, `compound` and
  `term` retain their original semantics. Use `open_coverage` for the new index;
  legacy consumers must keep using their matching original index.
- `ec_gap` covers the 2,038 native codes previously absent from the specific
  projection. Assign an original reason in this order: open but chemically excluded,
  open transport only, closed without open equations, annotation only. An outcome
  is recorded for each original code. Source inventory in `ec_gap_source` uses
  the canonical code when available, otherwise the raw code for diagnostics.
  A zero source count means no matching entry in that pinned lookup, not that no
  reaction exists. Missing resources fail the build.

## Evidence and release results

Only existing, eligible AGD equations can be added to this lookup. KEGG, MNXref,
ModelSEED IDs and annotation families are cross-checks, not whole-equation proofs.
The two admissible additional sources are approved, verified Rhea equations and
existing v2.7 ModelSEED intake proofs with a consistent EC. The latter are checked
against their signed coefficients, fixed-H keys, relative role, stored two-way
form edits and proton accounting. Conflicting assignments cannot overwrite the
original EC or be resolved by input order. No chemistry or model files are revised.

Of the 2,038 gaps, 159 resolve by name transfer and three by additional witnesses
covering five AGD equations. Nine original codes are deleted, 22 split and four
end in a zero placeholder. Another 1,841 have no verified specific mapping in
these sources. This is a negative lookup result, not a biological negative.
The [MetaCyc cross-check](ec-metacyc.md) compares the original gaps with
archived labels and flags disagreements between direct links and citations.

The normalized projection contains 5,103 ECs and 18,091 links. Of the old links,
17,640 retain their EC, 739 migrate (293 collapse onto an equivalent link),
70 are deleted and 73 split. The five new links are counted after deduplication.
The audit prints both denominators and per-source counts. No EZSpecificity features
or Rhea service are needed to read a published index.
