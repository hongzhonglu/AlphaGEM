# AGD: closed R-derived annotations

The v2.7 chemical formula field stores countable elements, not substituents.
The release builder follows each missing formula to the selected source reaction,
its compound links and the pinned ModelSEED commit; no species model is built.
It creates a new, self-contained AGD SQLite snapshot. Use a **new** directory:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_formula_release \
    --resource-root . --output outputs/agd-r-release --threads 6
```

This is a database maintenance command. The source checkout needs the local
curation archive, not just the ordinary AlphaGEM user download. Under
`var/reaction-integration/` it reads `modelseed-2026/raw` and, inside `full/`,
`alphagem-agd-id-v2.7`, `curation-v76-release`, `v75-full-register`,
`modelseed-v11-full-source-inventory` and `identity-first-full`.
The builder verifies manifests and historic model receipts. Receipts establish
source search priorities only, never chemical identity. Missing inputs and
unexplained discrepancies stop publication. The output directory is renamed
into place only after SQLite and COBRA readback checks.

## Inclusion rules

- Keep the original formula, including R, X and blank values, in the source
  ledger. Mark parents with R in any missing slot, including mixed gaps.
  Instantiate only parents whose missing slots are exclusively R and whose
  original graphs, elements, R counts, charges and exact coefficients agree.
- Search all AGD concrete representative structures, not only those in open
  metabolism. Exclude absent, invalid, disconnected, wildcard, composition
  conflicting, isotope-labelled, atom-mapped, radical and stereo-ambiguous
  structures. One isomeric graph may have multiple identifiers: the inventory
  preserves every ID, and a new variable slot uses the lowest ID for that graph.
- A terminal single-bond wildcard must have a real core. Cut every matching
  structure at the attachments; the recovered core must equal the original
  isomeric graph. Join on the same attached fragments with rational
  multiplicities. Paired multi-R cores must preserve site environments and
  inter-site distances. Parallel one-R changes require distinguishable
  attachment environments. Reject unresolved swaps, cancelled slots and
  conflicting representations. No new metabolites or inferred protons.
- Class vetoes are necessary conditions, not a complete ontology. For example,
  a phosphate hydroxyl is not an alcohol, and a free molecule does not prove
  protein or RNA context. As a conservative scope restriction for explicit
  long-chain and lipid hydroperoxide classes, require a non-ring aliphatic
  path of 13 carbons (the explicit core of ModelSEED cpd36885). The relevant
  ketone or hydroperoxide position must lie on that path. This can miss shorter
  or cyclic lipids. Unknown class qualifiers have no positive evidentiary weight.
- Recheck the complete equation. Compare relative compartments under every
  permutation, whole-equation reversal and scaling. Reuse a unique existing
  reaction. Ambiguous existing matches are withheld. New entries have no GPR,
  zero bounds, `generic_derived=true` and `annotation_only=true`. A structural
  derivation does not establish a biological substrate, direction or activity.

## Query and inspect

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("outputs/agd-r-release/alphagem_master.sqlite") as agd:
    links = agd.find_generic_instances(ec="3.5.5.1")
    family = agd.find_generic_instances(parent_id="AGDr_0039383")
    for link in family:
        print(link["child_id"], link["ec"], link["origin"])
```

`formula_decision` and `decisions.tsv` cover all affected equations.
`generic_instance` records a parent and child once, including cut proof and
signed scale/site alignment. `generic_ec` stores the original parent labels
without canonicalization or additional votes. `generic_lookup` is their
left join, including null EC for a parent without an EC. A child can have
multiple parents. New equations are also searchable via `find_by_ec`; reused
equations retain native ECs and bounds, with inherited annotations available
only through the generic layer. Keep this snapshot separate from pinned
production EC indexes. The loader's annotation-only guard blocks insertion.

`trace/` stores source rows; `route/` stores receipt checks. `molecules.tsv`
and `cuts.tsv` cover structures and cut proofs. `instances.tsv` and
`derived_catalogue/` give parent links and separate metabolic and transport
exports for new equations. `summary.json` includes counts, provenance,
checksums and independent verification results.
