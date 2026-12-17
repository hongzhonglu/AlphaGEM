# AGD: closed R-derived annotations

## R4: find independently open equations for unresolved originals

Use the frozen R3 release and unchanged v2.7 inputs, including the archived
EC scores from all 18 workspaces and the pilot. Write to a new directory:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_evidence_rescue \
    --resource-root . --base outputs/agd-formula-recovery-20261217/AGD-v2.7-R3 \
    --output outputs/agd-evidence-rescue-20261217/AGD-v2.7-R4
```

The cohort is the intersection of the 18,062 original missing-composition
reactions with R3 records lacking children. This excludes unrelated hidden R
cases. The builder verifies the R3 manifest, original source trace and archived
local-model routing receipts. These receipts describe original search priorities;
they are not biological evidence for any substitution.

- `rescue_decision` gives one result per original. `rescue_check` preserves
  success and failure details for each search. `rescue_link` deduplicates
  (original, target), keeping all proofs in `rescue_evidence`. Original
  reactions, closure, EC evidence, R3 relationships and the production EC
  index remain intact. Existing AGD IDs are reused.
- Only an approved Rhea parent/child edge with a complete equation, a verified
  source projection and ChEBI class paths is an `authority_instance`.
  This is a chemical family relation, not permission to assign the parent EC.
  Fixed-slot, signed acyl-fragment, or curated redox-pair matches and ChEBI
  transport specializations are independent alternatives. A new electron
  carrier can change energy coupling. Do not substitute it in a species model
  on the strength of the link alone.
- The archive search checks MNX 4.5 and archived KEGG/MetaCyc equations,
  flagging the same upstream source. Exact coefficients and relative
  compartments are compared up to whole-column scaling and reversal.
  A missing stereo designation may be narrowed in an independently supported
  alternative, never reversed. No missing acyl chain is synthesized. An
  ACP abbreviation can supply its explicit sulfur-bound fragment, but no
  formula or activity is inferred for the carrier itself.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("outputs/agd-evidence-rescue-20261217/AGD-v2.7-R4/alphagem_master.sqlite") as db:
    family = db.find_rescues("AGDr_0040161")
    all_links = db.find_rescues("AGDr_0040161", include_alternatives=True)
    for hit in all_links:
        print(hit["relation"], hit["methods"], hit["reaction_id"], hit["ec"])
```

Use the target ID with `prepare_for_model` only after assigning actual model
sites and establishing the target's own evidence. An empty list means no
match under the requested filter. An unknown parent raises `KeyError`.
`open_catalogue/` contains separate metabolic and transport COBRA JSON/TXT
catalogues of distinct open targets. Each target passes add and reuse with
one connected participant, structure, balance, duplicate and reload checks.
These catalogues have abstract sites, no assigned genes or organism objective.
`archives.csv` and `pilot100.csv` measure which targets the **unchanged**
production EC index already retrieved. They do not assess growth or EZS.

## R3: recover and audit the R2 backlog

Run the recovery command on the frozen R2 release (built at `4a71c3c`).
Do not regenerate the R2 input with newer chemistry rules. Supply an empty
destination **path that does not yet exist**:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_formula_recovery \
    --resource-root . --base outputs/agd-generic-ec-20261217/AGD-v2.7-R2 \
    --output outputs/agd-formula-recovery-20261217/AGD-v2.7-R3 --threads 6
```

In addition to the archives below, the audit uses the pinned ModelSEED Git
tree and structure reports, MetaNetX 4.5, Rhea 143, ChEBI, and the frozen
`outputs/ec-v2-20261216/coverage/ec.sqlite` to check existing coverage.
The earlier local model receipts are replayed for source search priority,
not reused as verdicts about structures. New checks use deterministic
evidence; the release requires no new embeddings, model build or EZS run.

- The original 18,062 composition gaps are retained as a fixed cohort.
  Search for hidden R slots even when the adopted formula is nonempty.
  Reuse frozen cuts; search newly recovered graphs and templates exhaustively.
  Never replace a missing chemical identity on a name or formula alone.
- A terminal, unlabelled =O and [O-] related by resonance do not define a
  stereocenter at tetrahedral P(V) or S(VI). Other missing stereochemistry
  still blocks the molecule. An explicit optional phosphate requires both
  the phosphorylated and free forms in AGD. A hydrogen cannot fill a
  wildcard by default. Keep equivalent carbon anchors through aromaticity
  changes only with all fragment identities and inter-site distances intact.
- A local proton adjustment requires signed source conservation and reversible
  atom edits at the same site. A net residual is never enough. Recheck fixed
  molecular forms and class restrictions, including whole-residue membership
  for the standard 20 amino acids, unconjugated nucleotide phosphate chains,
  and a conservative C1–C6 acyclic monohydric range for short-chain fatty
  alcohols. These restrictions can miss borderline or underspecified cases.
- `formula_alternative` records an independently supported complete equation
  without merging the source or transferring its EC. `generic_retraction`
  records withdrawn R2 evidence. Preserve surviving IDs and retire IDs
  without surviving support. The independent lineage reader reconstructs
  every substitution, local proton change, signed scale and role permutation.
- `来源与处理逐条对照.csv` covers the 25,809 selected intake representatives.
  `usability/反应可用性逐条审计.csv` covers the entire resulting master.
  It distinguishes stoichiometry, bounds, transport, evidence and eligibility
  in the **original** EC index. The derived layer is closed. An open reaction
  in the catalogue need not carry flux in any particular organism.

## Original projection and resources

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
