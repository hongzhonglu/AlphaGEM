# AGD: closed R-derived annotations

## R27: paired prenyl and methylene series

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_series_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R27
```

Start from R26 with the Rhea and ChEBI snapshots, plus the
`member-check/`, `repeat/` and `clauses/` receipts under
`outputs/agd-structural-series-20261221/`. Audit the complete Rhea
polymer inventory in `series_source.csv`. After accounting for R25 and
the nonstandard source forms, 243 two-slot equations remain. Match
independent fixed molecules on both sides at the same length; check
the tail geometry, head group, oxidation-state change where applicable,
the other reactants, signed stoichiometry and charge. Retain a conflicting
legacy formula beside the independently checked registry and publication.
Never use a common ancestor alone to expand the EC scope.

Use `paired_instances` and `paired_review` as in R25. There are 222
strict structural instances from 43 originals; 170 reuse a column,
52 are newly closed, including 20 with no source EC. Chemical reuse
does not confirm a new activity. `series_label.csv` records each of the
35 newly supported retrieval links with its own proof. Three links
refer to existing equations, of which two previously lacked an EC.
The inherited labels do not assert activity for any particular length,
species or substrate. Transport evidence stays separate.

## R26: document alternatives on existing EC links

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_alternative_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R26
```

Use the R25 snapshot and the pinned `sabio/`, `literature/` and
`non-sabio/` receipts in `outputs/agd-global-forms-20261221/`. Select the
21 equations with unconfirmed specific scope (25 EC links). An alternative
requires a current direct link, an independently balanced whole column
with reversible ion edits, an explicit chemical relation, a matching
positive publication statement, and available materials on the current
signed sides. An alias, an abstract keyword, a main reaction or a shared
citation alone is insufficient. The statement inventory is curated; the
software replays its evidence and does not claim general text extraction.

Inspect `alternative_review.csv`, `annotation_decision(id)` or
`find_source_annotations("SABIO-RK", accession)`. Only the two fully
documented pairs enter preparation. For 11533 the independently recorded
protonated amine, not the unmodified SABIO form, closes the equation;
the EC comes from the MEDLINE index. For 8131 the EC is explicit in the
publication and the substrate is an analogue. Neither approval applies
to all class members. The original source identity, chemistry, bounds,
gene rules and EC labels are unchanged.

## R25: source-indexed structural instances and linkage corrections

Use the pinned R24 snapshot and upstream files, and the structural, name
and activity receipts in `outputs/agd-paired-instances-20261221/`:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_paired_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R25
```

The 19 original Rhea equations are identified by paired repeat slots.
Each chain length needs a fixed structure for both states. Eight matched
lengths are documented; an elongation from n to n+1 needs both lengths.
Additional class reactants must match verified ChEBI members on both
sides. Local graph edits must reproduce the complete partner, including
stereochemistry outside the edited centre. Name checks compare PubChem
structures and parsed chemical names. A proton must never bind to a PMF
placeholder. Verify independent signed balance, then reuse only an exact
column. Keep distinct ionic drawings separate but retrieve just one
eligible representative per EC. No new flux or GPR is assigned.

Use `find_source_annotations("Rhea", accession)`. The `paired_review`,
`paired_instances` and `paired_hypotheses` keys retain the original
decision, the proven chemical columns (including those without EC), and
the unconfirmed alternatives, respectively. Instances are not synonyms.
The 16 stereochemical hypotheses have independent IDs but no EC or model
registration. A protein class without a defined pair is not a molecule.
In the 247 verified columns there are 7 exact reuses, 240 new closed
equations, 224 new member labels and 216 new retrieval pairs. The latter
indicate input eligibility, not measured activity or substrate direction.

R24 correction: two deposited drawings agreed but contradicted the
required terminal alpha bond. Trace glutamyl carbonyls, check the
specified bond against the current EC clause and independently reproduce
the conflicting structure. Preserve all original EC evidence and
withdraw only 4 contradicted pairs (1 previously retrieved). Review
`paired_linkage.csv`, `paired_withheld.csv`, `paired_prior_outcome.csv`
and `paired_display.csv`. Historical clause and ion tables do not express
current eligibility: consult `current_ec_pairs.csv`, `annotation_inventory`
or the paired EC index. Do not infer activity from `lookup_ec`.

## R24: catalytic clauses

Re-evaluate all 160 R22/R23 ionic children, including those whose parents
have no EC. Start from the pinned R23 release, its source snapshots and
`outputs/agd-primary-clauses-20261221/` (including `classes/` and
`repeat/`). Use an empty destination:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_clause_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R24
```

The signed heavy-element column only filters comparisons. Whole graphs must
match in both directions after the recorded H and formal charge edits; both
equations must balance independently. A changed InChIKey prefix alone neither
proves nor disproves a conjugate. Matched polymer pairs require the same
verified length on opposite sides. A KEGG class member requires a reciprocal
hierarchy, a current catalytic clause and a verified chemical operation.
Partial steps and entries in the other-activity list do not inherit the
overall EC.

- `clause_kegg.csv`: 95 source equations, including partial and absent ECs.
  Both KEGG child checks and their chemical proofs are in this table.
  `clause_trial.csv` records 95 primary clause comparisons and the supported
  KEGG child. `ionic_scope.csv` covers all
  160 children. Earlier class evidence is retained independently.
- `clause_grant.csv`: 16 new pairs. Seven have an existing equivalent ion;
  eight verified repeat members and one KEGG class member are newly
  retrievable. The 16 labels change neither GPR nor reaction bounds.
- `find_source_annotations("KEGG", "R00139")["clause_reviews"]` on the R24
  master shows the source decision separately from a synonym claim.
  Pair the master with its own `ec.sqlite`. These are retrieval results,
  not EZ predictions.

## R23: primary molecule evidence

Recheck the 128 R22 equations whose only remaining barrier was the original
phosphate drawing. Use the unchanged R22 release, the existing ChEBI,
ModelSEED/MetaCyc and MNX snapshots, and the pinned raw directories
`outputs/agd-primary-{kegg,sabio,vmh}-20261221/` (including SABIO's
PubChem supplement). Use a fresh destination:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_primary_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R23
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R23/alphagem_master.sqlite") as db:
    confirmed = db.annotation_decision("AGDr_0020949")["primary_review"]
    rejected = db.annotation_decision("AGDr_0021695")["primary_review"]
    instances = db.find_structural_instances("AGDr_0020949")
```

Every slot is tied to its original parent and metabolite. A variable
repeat cannot inherit a fixed length from another compound with the
same representative graph. A standard InChI alone cannot resolve a
mobile hydrogen. Multiple sources for the same slot are retained together.
The separate model composition, literal acid drawing and projected ion
must each pass their own checks.

`primary_slot.csv` has 169 decisions (153 supported); `primary_review.csv`
has 115 complete equations and 13 refusals. `primary_prior_*.csv` preserves
the pre-review evidence, and `primary_recovered.csv` is the delta.
The R22 `acid_*` tables now contain both releases' ions; their IDs remain
content-based. `acid_equation.ez_ready` describes chemistry only. Read
`annotation_lookup`, `annotation_decision` and the matching EC index for
actual handoff eligibility. None of the 115 gains inherited an EC, GPR
or nonzero flux; the R23 primary catalytic review added no EC pairs.

## R22: phosphate ions

Use the pinned R21 master, EC index and raw chemical archives, including
the ChEBI structure and relation snapshots. Keep each release in a new
directory. To reproduce the evidence and retrieval checks:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_acid_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R22
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R22/alphagem_master.sqlite") as db:
    link, = db.find_structural_instances("AGDr_0021451")
    child = link["equation"]
    origin = db.annotation_decision("AGDr_0021451")
    status = db.annotation_decision(child["id"])
    sides = db.annotation_sides(child["id"])
    members = db.find_source_annotations("Rhea", "16301")["related_ionic_members"]
```

- `original.csv` records all 202 source decisions. `added.csv` links 45
  independently addressed ionic projections to their parents. Of these,
  42 rely on a published acid graph and a reversible local proton edit;
  three use a published ion graph. No source equation is overwritten.
- The 45 new equations and 22 new compounds are in `acid_equation` and
  `acid_compound`. Read current reactions via `replay_equation`,
  `acid_active_term`, `acid_active_compound`, and `acid_active_side` or use
  the API. The original tables are historical. Use `annotation_lookup`
  and the matching EC index for eligibility, not raw material readiness.
- The closed export gives every new equation zero bounds and no GPR.
  Only four EC links across three equations pass the primary-activity
  review. These are class members, not proof of anomer preference. The
  NAD hydrolysis member has a product-side ligand only after currency
  filtering. No signed side is implied to be the biological substrate.
  The one additional CHO retrieval is not an EZ prediction.

## R21: structural alternatives

Build from the pinned R20 release and its archived primary sources. The
builder checks all 28,607 previously unlabelled strict equations and replays
new source columns against 449 large address spaces. The first build caches
the additional molecular checks under `outputs/agd-broad-audit-20261221/axis/`.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_broad_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R21
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R21/alphagem_master.sqlite") as db:
    exact = db.get_structure_address("R11:AGDr_0021988@16383")
    other = db.get_structure_address("R11:AGDr_0021988@16382")
    origins = db.get_structure_assignment(exact["assignment_id"])["origins"]
    prior = db.find_source_annotations("ModelSEED", "rxn09040")
    sample = db.screened_addresses("AGDr_0021234", start=0, limit=2)
```

- `structure_variants.csv` contains one row per stored signed chemical
  graph (174,098). `structure_addresses.csv` maps 209,678 materialized
  addresses to those graphs or explicit rejections. Its EC field belongs
  to the parent only. Registration applies to specific origins. Canonical
  graph orientation never sets substrate direction. Historical `drawing.csv`
  and `origin.csv` remain available as baseline ledgers.
- Preserve ordinal strings at full precision. `broad_domain.csv` and
  `broad_inverse.csv` describe the updated ranges, known exclusions and
  independent source checks. Each of the 449 domains has three distinct
  stored examples. Other addresses can be replayed individually. Of these
  domains 106 still need per-address screening. There is no exhaustive
  enumeration claim for the enormous Cartesian products.
- The 3 restored originals and 6 additional links in `recovered_parents.csv`
  do not create flux. `broad_form.csv` keeps salt-name conflicts, and
  `cargo.csv` distinguishes abstract PMF from actual proton transport.
  Neither relationship equates the two original records.
- `gap.csv` covers all reviewed strict unlabelled equations. `scope.csv`
  contains all 963 signed-column comparisons. Four verified EC pairs
  remain, two already represented by equivalent ions. The two new pairs
  are distinct anomer members; class membership does not prove specificity.

## R20: original structures and ECs

Build against the pinned R19 release, original BiGG XML and TSV, Human-GEM,
the prior chemical and EC snapshots, and the checked ChEBI repeat records
in `outputs/agd-direct-scope-20261221/` (receipt.json and four JSON records).
The builder verifies the source hashes before publishing a new directory.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_direct_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R20
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R20/alphagem_master.sqlite") as db:
    source = db.find_source_annotations("BiGG", "PLIPA1E160")
    recorded = source["recovery"]["terms"]
    replayed = source["recovery"]["replay_terms"]
    human = db.find_source_annotations("Human-GEM", "MAR01991")
    status = db.annotation_decision("AGDr_0028418")
```

- `outcome.csv` covers 70,333 equations. `xml.csv` rechecks 18,497 BiGG
  source records. Of these, 197 resolve to 142 existing equations.
  `recovered_parents.csv` distinguishes eight original structures from
  two additional mappings to already counted structures. A VMH projection
  is a related record, not independent evidence.
- `repair.csv` supplies the drawing **only for the indicated equation**.
  The published zwitterion and replayed phosphate can have distinct keys
  and different explicit proton coefficients. A verified ionic correspondence
  does not verify the replayed drawing as the original.
- `scope.csv` preserves all 2,804 label decisions. `label.csv` has seven
  verified pairs. Six have an existing ionic counterpart. One adds a
  preparation target. A class member does not establish substrate preference.
  Use the matching master and EC index. No direction, GPR, activity or flux
  follows from these records. The 18 archives and both 100-case runs use
  frozen calls; none of the three affected ECs passed in those runs.

## R19: independent source checks

The builder requires the immutable R18 directory, raw BiGG XML and TSV,
the previously pinned source snapshots, and the checked activity files
`outputs/agd-cross-transport-20261221/swiss.{tsv,json}`. The activity
file contains reference assertions; it is not a training set.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_cross_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R19
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R19/alphagem_master.sqlite") as db:
    exact = db.find_source_annotations("BiGG", "P4508B11r")
    drawing = db.find_source_annotations("BiGG", "OMMBLHX")["drawing"]
    review = db.find_source_annotations("Rhea", "35027")["relative_transport"]
```

- `cross_outcome` and `outcome.csv` cover all equations. `source_recovery.csv`
  gives 281 newly resolved source identifiers, their previous targets and
  205 distinct existing strict equations. A resolved identifier cannot
  convey its historical ECs or model bounds.
- `source_drawings.csv` keeps 22 unregistered signed equations under 15
  distinct graph keys. `drawing.id` identifies a source structure, not
  an AGD reaction; no independent whole-equation support was found.
- `added.csv` contains 30 verified structural links from nine parents
  without EC numbers. The whole acyl chain determines length and unsaturation;
  parts already drawn in a generic head cannot be omitted.
- `transport.csv` records all 49 relative-role decisions. Only 46 pairs
  (44 previously unlabelled equations) enter the transport lookup.
  `In` and `Out` are relative roles, and role 2 means unspecified.
  A role is never an extra physical compartment. A current, complete EC
  and the original signed transport must both pass. An explicit conflict
  in cargo identity or direction blocks registration. The annotation-only
  transport export changes only EC metadata. EZ preparation is unchanged.

## R18: original structures and indexed alternatives

Build from the pinned R17 master, original archives, ChEBI, Rhea and the
archived ModelSEED provenance files under
`outputs/agd-source-domains-20261221/missing/` (paths and SHA-256 values
in `src/agd_finite_missing.py`). Supply `--digits /path/to/digits.jsonl`
to reuse only the exact pinned molecular replays. Without this option the
builder regenerates the 1,449,984 replays using 24 local workers.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_finite_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R18
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R18/alphagem_master.sqlite") as db:
    original = db.find_source_annotations("ModelSEED", "rxn04625")
    decision = db.annotation_decision(original["equation"]["id"])
    instances = db.find_structural_instances("AGDr_0037206")
    domain = db.structural_domain("AGDr_0022086")
    page = db.screened_addresses("AGDr_0022086", start=0, limit=5)
    raw = db.get_structure_address(page["items"][0]["id"])
```

- `finite_outcome` and `outcome.csv` give current decisions. The 32 new
  links in `added.csv` reuse strict registered forms for 17 parents.
  `original.csv` and `repair.csv` describe one restored signed column and
  its single molecular repair. The EC is already represented by a checked
  ionic form. No new EC, model permission or gene association is granted.
- `recovery` identifies a verified original and its structural receipt;
  `related_recoveries` only locates related evidence. Non-unique or
  rejected trials cannot redirect source IDs. A source's historical
  assignment continues to take precedence.
- `domain.csv` partitions the 498 indexed parents by structural screen:
  316 countable nonempty, 31 excluded and 151 requiring individual replay.
  `retained` means the address was not excluded in advance. In an
  `on_demand` domain, `passed` counts only checked addresses and
  `undetermined` counts the rest. Read each returned decision, including
  proton coupling and rejection. Ranks skip known exclusions; the original
  R11 addresses and their order are preserved. Counts are arbitrary-size
  integers stored as decimal strings. Addresses are neither distinct graphs
  nor evidence of biological activity.
- `inverse_match.csv` documents whole-column comparisons with finite
  reference sources. `legacy.csv` rechecks old generic links. Only exact
  records with independently verified supporting evidence can be registered.
  For EZ preparation use the matched R18 master and EC index; signed sides
  are not a substrate-direction decision.

## R17: original forms and product positions

Run against the pinned R16 database, ENZYME and original benchmark inputs.
This does not run model reconstruction or specificity inference.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_original_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R17
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R17/alphagem_master.sqlite") as db:
    record = db.get_structure_address("R11:AGDr_0048430@1")
    registered = db.get_annotation_equation(record["registered_form_child"])
    checked_ec = db.annotation_decision(registered["id"])["detail"]["handoff_ec"]
```

The original drawing can be represented at a different charge from its
already registered counterpart. A match needs the original signed column,
the explicit publisher refinement, a second complete equation and a
reversible atom mapping with a separate local proton balance. The stored
assignment ID and historical source pointers do not change. For the 23
addresses reviewed, `form.csv` contains the accepted and rejected comparisons.
`registered_form_child` indicates the accepted alternative form; it differs
from `verified_child` (exact drawing). See `form_review` on the address or
its materialized origin for the atom mapping and source evidence.

`original_outcome` and `outcome.csv` give current decisions. `locant.csv`
checks the explicitly numbered myo-inositol glycosides in ENZYME and
named fucopyranoside stereochemistry. `withheld.csv` lists eight previously
eligible pairs where the specified position or product identity conflicts
with the stored graph. These labels are still searchable for audit.
Use `detail.handoff_ec` or `ec_specific` for preparation. A conflict with
one numbered activity does not disqualify an unrelated EC. No gene, EC,
flux or reaction direction is transferred from a parent to a child.

## R16: structural domains and source coverage

Use the unmodified R15 catalogue and the original snapshot tree. Besides R15
inputs this requires the R14 `source-review` archive and the R16
`cc-extra` and `source-audit/authority_manifest.json` bundles under
`outputs/agd-structure-domains-20261220`. The builder checks the frozen
inputs, keeps the signed columns and flux permissions and replays the
18 archives and both 100-case evaluation modes.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_domain_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R16
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R16/alphagem_master.sqlite") as db:
    parent = "AGDr_0038397"
    decision = db.annotation_decision(parent)
    space = db.structural_domain(parent)
    for ordinal, child in space["exact_children"].items():
        item = db.get_structure_address(f"R11:{parent}@{ordinal}")
        assert item["verified_child"] == child
        graph = db.get_structure_assignment(item["assignment_id"])
    source = db.find_source_annotations("MNX", "MNXR108587")
    sides = db.annotation_sides(source["equation"]["id"])
```

`outcome.csv` and `domain_outcome` cover **all** equations. A label is
unnecessary for AGD ID and verified original lookup. `verified_equation`
identifies an existing original, including addresses duplicated by
symmetry. `verified_child` is a separately registered structure. A
parent–child link records evidence; it does not copy ECs, gene assignments,
directions or bounds. The 33 repaired originals, 12 positional links and
13 component links do not increase the catalogue size. The original raw
tables and R15 ledgers remain historical snapshots.

`drawing.csv` contains the 172,761 stored, normalized signatures. Its
`origin.csv` contains all 208,326 explicit addresses and five independently
verified large-space addresses. A bare signature does not encode a parent
or certify its provenance. Use `get_structure_address` with the returned
`R11:` ID for on-demand addresses, including rejected choices. Only stored
signatures support `get_structure_assignment`. Address ordinals are
zero-based; use integers or decimal strings, never floating point.

`factor.csv` records the 498 indexed spaces, including those with registered
children. A digit denotes a distinct choice on a single molecular axis,
shared by all occurrences of that solute. R16 screens axes up to 4,096
choices, retaining the original R11 indexing boundary of 1,024. Counts
refer to **addresses**, not unique structures. They account for fixed
participants, repeated molecules, same-site collisions, corrected labels
and published members. A screen pass does not resolve proton coupling or
provide joint source evidence. For a partial screen, `passed=null` and
`undetermined` bounds the remaining space prior to inverse lookup.
`detail.factor.remaining_after_witnesses`, when present in the outcome,
removes exact addresses proven separately. `space.csv` describes the earlier
replay-form witnesses, not the entire external source inventory.

Use `pair.csv` to inspect the 12 existing EC links on repaired originals,
`authority.csv` and `supplement.csv` for the independent IUBMB and KEGG
checks, and `reference.csv` and `block.csv` for the Swiss-Prot activity
review. The IUBMB addition supplements the immutable ExPASy alias list.
It verifies an enzyme class; the concrete member comes from a separate
KEGG equation. Neither a protein-wide EC nor a second activity in the
same record counts as evidence for another reaction. Only the per-equation
`detail.handoff_ec` and paired `ec.sqlite` view `ec_specific` indicate
eligibility for request preparation. Keep the master, EC index and
`summary.json` together. No assay direction, inference or flux is assigned.

For this release, `weak.csv` measures change against R15's weak parents.
Use `without_strict_instance.csv` and `without_ec.csv` for current gaps.
These lists overlap.

## R15: molecular evidence and alternatives

R15 reads the frozen R14 master, registration receipts, original chemistry
snapshots and previous regression inputs. It does not rebuild species models.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_witness_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R15
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R15/alphagem_master.sqlite") as db:
    source = db.find_source_annotations("MetaCyc", "OAHTHAUERA-RXN")
    current = db.annotation_decision(source["equation"]["id"])
    page = db.structural_assignments("AGDr_0018354", start=0, limit=2)
    for item in page["items"]:
        if item["assignment_id"]:
            drawing = db.get_structure_assignment(item["assignment_id"])
            print(drawing["id"], drawing["origins"])
```

The pinned R11 ordinals are unchanged. The R12 address reader reports
`review=R15` for explicit spaces. Read `drawing.csv` for one row per
explicit signed chemical signature (direction and scale normalized).
`origin.csv` records every explicit address, including rejections.
`get_structure_assignment` returns both the normalized drawing and the
original signed terms of each contributing address. A matching graph or
one verified origin cannot authorize any other parent. Only
`resolution=registered` links an address to a verified child. The remaining
large Cartesian products retain indexed, on-demand access.

`name.csv` preserves independently confirmed display corrections. The
original names and graph keys remain in the R14 tables. `label.csv` and
`retry.csv` distinguish notation such as a lipid chain length from isotope
labels; names alone cannot assign anomeric or absolute stereochemistry.
Equations with only changed proton coupling remain explicitly blocked.

`recovered_parents.csv` contains newly verified parent–child links.
New structures require complete source columns and independent molecule
evidence. The `r15_member` label additionally requires a shared current
EC on the parent and original record, a unique approved reference equation
matching an ENZYME clause, and a single verified refinement of that class.
The original member drawing supplies its stereochemistry. Neither a
partial EC nor another EC on the same parent qualifies automatically.
Use `witness_outcome` or `annotation_decision` for the latest state;
`boundary_outcome` remains the R14 snapshot. The paired EC index is for
preparation, not a specificity measurement.

## R14: structure and evidence decisions

The builder reads the frozen R13 folder under `outputs/agd-structure-recovery-20261220`,
the pinned ChEBI, ENZYME and MNX snapshots, and the original regression inputs.
Keep the new master, `ec.sqlite` and `summary.json` together.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_boundary_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R14
```

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R14/alphagem_master.sqlite") as db:
    item = db.find_source_annotations("MNX", "MNXR133411")
    decision = db.annotation_decision(item["equation"]["id"])
    print(decision["structure"], decision["detail"]["handoff_ec"])
```

Each row of `outcome.csv` corresponds to one equation. The broad EC field
preserves the prior inventory. For a particular EC, use `detail.handoff_ec`,
`find_annotation_equations(ec, ez_only=True)` or the index's `ec_specific`.
The row-level flag means **at least one** EC passed. A graph alone cannot
validate another EC on the same equation. `without_ec.csv` gives the
evidence for gaps and `without_strict_instance.csv` lists equations
with neither a strict graph nor a registered strict child. The two lists
overlap. `weak.csv` still uses the preceding release's denominator.

- `coordination.csv` checks all six equivalent monodentate ligands,
  source identity and the full balanced column. `pair.csv` checks the
  original EC and exact active clause or explicit, unambiguous replacement.
  These are graph and retrieval decisions, not measured specificity.
- `identity.csv` preserves independently corroborated nonstandard chemical
  states separately. No proxy structures enter the index.
- `pmf_trial.csv` records independent transport equations with matching
  cargo and relative compartment stoichiometry. The PMF marker is not a free
  proton. Links do not transfer EC labels, bounds or assay directions.

Use `replay_equation`, `annotation_lookup`, `boundary_active_side` and
`replay_active_instance` for current records. The original tables and R12
alternative addresses are historical. Both signs are reported independently;
preparation does not determine assay direction or run EZSpecificity.
No open or closed model columns are added by R14.

## R13: source recovery

Use the frozen R12 release, R5 and original evaluation inputs, and pinned
ChEBI, MNX, ModelSEED and ENZYME resources. The R11 routing receipts and
R12 address space remain unchanged.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_structure_recovery \
    --resource-root . --output /path/to/new/AGD-v2.7-R13
```

The new `instance.csv` records only the current changes; `active_instance.csv`
lists all current parent–child relationships. A ligand cross-reference,
formula, unassigned stereo centre or optical sign cannot determine a graph.
Use `label.csv`, `centre_trial.csv`, `inverse.csv` and `missing_parent.csv`
to inspect rejected as well as accepted records. Nonblocking structure
combinations still use R12 pagination; parent-specific source recoveries
are accessible through `find_structural_instances` even for blocked spaces.

`registration.csv` identifies newly registered structural forms of original
closed equations. Before registration, require the same compound accession,
an independently recorded matching graph, exact InChI round trip, signed
stoichiometry and balance; check the existing catalogue for exact and
proton-equivalent duplicates. A number in the parent does not transfer
automatically. `r13_current` requires a current original classification and
an exact ENZYME main equation. Otherwise the strict form is available by
source ID without an EC.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R13/alphagem_master.sqlite") as db:
    r = db.find_source_annotations("Rhea", "86815")
    sides = db.annotation_sides(r["equation"]["id"])
```

The reference pool, original records and all earlier EC evidence remain
available. `regression/r12*_changes.csv` compares all four R12 retrieval
scopes using the same frozen calls. Counts do not measure enzyme activity.

## R12: positions and transport

Use the frozen R11 release, its R5 evaluation inputs, normalizer and the
original ENZYME and ChEBI records. The R11 routing receipts are reused.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_position_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R12
```

R11 ordinal IDs remain stable. The same assignment readers now report
position checks. A contradiction returns `position_conflict` with the
historical signature in `prior_assignment`, not a current assignment.
Explicit origins are checked during publication, larger spaces per page.
`active_assignment.csv` holds distinct structural hypotheses. `match.csv`
records label and full-column checks for existing strict targets. Neither
result transfers an EC or implies direction. For comparisons, use the R11
and R12 `weak.csv` files; their EC column is the preceding version's label.

For an EC 7 source with missing site assignments, each candidate must match
the complete signed column, including local proton accounting. A separate
publisher must support cargo and ATP on the same relative sides.
`r12_transport_member` indicates a particular graph under a documented
parent class; `r12_transport` is direct evidence. Transport remains excluded
from EZSpecificity. No bounds or gene rules change.

Use `scope_changes.csv` to distinguish new labels from legacy number
transfers contradicted by the actual cargo. The original evidence remains
queryable. For effective annotations require both `scope_conflict=0` and
`unverified_only=0`; `annotation_inventory.verified_scope_ec` already does
this. The audit retains known broader substrate scopes, such as maltose
oligosaccharides. Same composition alone cannot prove sugar identity.

The four `regression/r11*_changes.csv` families compare R11 and R12 under
strict EZ, metabolic, all (including conflicted labels) and effective
(including transport, excluding conflicts and unverified-only labels)
retrieval. Pilot results for both exclusion settings are separate.

## R11: structure and EC replay

Use the unmodified R10 directory under `outputs/agd-ion-stereo-20261220`,
the original R5 and R10 evaluation inputs, public chemistry snapshots,
local Qwen3-8B files and the frozen v2.7 normalizer. From the repository
root, in the AlphaGEM environment, prepare the separate CCD cache once:

```python
import sqlite3
from pathlib import Path
from contextlib import closing
from src.agd_replay_ccd import fetch, RECEIPT
from src.agd_replay_inventory import _R10

root = Path.cwd()
master = root / _R10 / "alphagem_master.sqlite"
with closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db:
    receipt = fetch(root, db, root / "working/agd-replay/ccd")
    assert receipt == RECEIPT
```

Reusing the pinned cache is preferable: an updated public CCD file requires
a separate review. The model orders evidence checks only. No structure,
label, reaction direction or flux bound is predicted by the model.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_evidence_replay \
    --resource-root . --work working/agd-replay --output /path/to/new/AGD-v2.7-R11
```

Keep `ec.sqlite`, `alphagem_master.sqlite` and `summary.json` together.
The frozen R10 tables and open model pool are retained. For recovered rows
the public reader and the closed export display the publisher's clause;
the exact registered terms, not the title, define the specific molecule.
Only `r11_current` (primary) and `r11_member` (inherited, a checked ChEBI
member of a publisher class) can add EC evidence. Both are retrieval
associations, **not** evidence of protein activity. See `ec_gap.csv` for
each formerly unlabelled equation and `ec.csv` for all comparisons.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R11/alphagem_master.sqlite") as db:
    current = db.alternative_assignments("AGDr_0040649", start=0, limit=2)
    instances = db.find_structural_instances("AGDr_0040649")
    old = db.alternative_assignments("AGDr_0040649", historical=True)
```

For the 11,218 replayed parents both assignment readers use `R11:parent@ordinal`.
`historical=True` restores the prior address space; ordinals are **not**
interchangeable. Chemical signatures keep the prior `IA10_` namespace.
Repeated solutes share a choice, including across compartments. Each changed
terminal phosphate oxygen has a reversible H/charge edit and a local proton
ledger. A change in transport coupling is never a registered link.

- `space.csv`: every parent, its evidence route, drawing recipe and blockers.
  Up to 1,024 combinations, `trial.csv` contains every address including
  rejections. Larger products are addressed on demand, with both endpoints
  checked at build time. An address count is not a count of valid molecules.
- `assignment.csv` and `origin.csv`: unique complete drawings and their source
  terms. A drawing, including one matching a CCD ligand, carries no EC,
  direction, activity, GPR or flux. Do not add this count to the catalogue.
- `match.csv`: signed whole-column checks against existing strict structures.
  `active_instance.csv` excludes contradicted links without deleting original
  R10 evidence. `link_audit.csv` and `origin_audit.csv` preserve the vetoes.
- `regression/r10_changes.csv` and `r10_pilot_changes.csv` in that directory
  compare the frozen annotations and strict retrievals, not model growth or
  actual EZSpecificity scores.

## R10: ionic and structural alternatives

Use the complete frozen R9 directory at
`outputs/agd-source-reconciliation-20261220/AGD-v2.7-R9`, the same v2.7
normalizer, R5 baseline and original archive/pilot inputs. Use a new output
directory. The R9 source-routing receipts are reused; no new inference or
model construction is needed.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_ionic_resolution \
    --resource-root . --output /path/to/new/AGD-v2.7-R10
```

Every R9 parent still lacking a strict child has a decision. An InChI
connectivity block only locates possible registered equations. Replay the
signed scale, molecule graph, fixed stereochemistry, individual H/charge
edits, and local proton count; do not change transport coupling. A compatible
column in `trial.csv` links to the existing structure in `instances.csv`.
This relationship does not transfer the parent EC, gene or direction.
The paired index must reproduce every R9 EC row, term and molecular input.
The CLI uses the R10 `ec.sqlite` alongside its master and summary.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R10/alphagem_master.sqlite") as db:
    audit = db.ionic_reconciliation("AGDr_0018370")
    existing = db.find_structural_instances(audit["parent"])
    normalization = db.ionic_reconciliation("AGDr_0038403")["phosphate"]
    page = db.alternative_assignments("AGDr_0021400", start=0, limit=10)
    print(page["items"], page["next"], page["additional_origins"])
```

- `phosphate.csv`: separate reversible terminal oxygen edits. A verified
  acid column is evidence for the starting state. Its computed ionic form
  remains a formal representation, not an independent reaction. In
  particular, inspect the compartment ledger before interpreting transport.
- `assignment.csv`: one `IA10_` ID per distinct explicit admissible
  **hypothesis**. `assignment_origin.csv` preserves all sources, signed
  orientation, relative sites and original scale. No EC, GPR or flux claim.
  A signature can already exist in the strict catalogue; never add the counts.
- `alternative_assignments` pages the frozen R8 address space and applies
  R9 evidence and current structure vetoes. Explicit R9-only origins are
  outside that range and returned separately. On large products, the count
  is the number of addresses, not verified assignments. Pages include
  explicit refusals, so two successive pages need not have the same number
  of usable rows. A zero-size R8 space can still have later evidence.

## R9: source reconciliation

Use the frozen R8 database under
`outputs/agd-variant-resolution-20261220/AGD-v2.7-R8`, its original archives,
the R5 release, local Qwen weights, and the source snapshots pinned in
`agd_reconcile_aliases`, `agd_reconcile_registry` and `agd_reconcile_stereo`.
The BioCyc compound export must be at
`outputs/agd-source-reconciliation-20261220/registry/metacyc.sdf` under the
resource root. No third-party archives or trained weights are distributed here.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_source_reconciliation \
    --resource-root . --work outputs/agd-source-reconciliation-20261220 \
    --output /path/to/new/AGD-v2.7-R9
```

The destination must be absent. Keep `summary.json`, `alphagem_master.sqlite`
and `ec.sqlite` together. Use the paired index with the same CLI preparation
flags as R8. Check `coverage` in the summary for equation counts, not numbers
of rows in the evidence tables. No model rebuild or specificity inference is
part of this command.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R9/alphagem_master.sqlite") as db:
    record = db.source_reconciliation("AGDr_0021959")
    for trial in record["trials"]:
        print(trial["decision"], trial["changes"], trial["child"])
    print(db.source_reconciliation("AGDr_0066180")["split_checks"])
```

- `decision.csv` covers every input. The model chooses check order only.
  `origin.csv` compares registered source equations. A PMF symbol cannot
  stand for a proton without independent explicit proton transport in the
  corresponding compartments. `alias.csv`, `stereo.csv`, `registry.csv` and
  `member.csv` record identity and class membership separately.
- `trial.csv` keeps each tested substitution, including failed combinations.
  For structural projections the detail has an assignment ID and signed
  graph slots. R8 random-access enumeration remains available. Inverse
  lookup also intersects large stereochemical spaces with registered R8
  equations without sampling. A matching child is a possible instance, not
  an identification of the whole parent. Multiple choices require independent
  whole-equation evidence. Only new unique columns get a `V9r_` ID. They
  remain closed and carry no inferred gene association.
- `inorganic.csv` and `inorganic_equation.csv` separate confirmed ion or
  radical chemistry from strict molecular input eligibility. Unsupported
  coordination, electron states and source conflicts remain explicit.
- `ec.csv` preserves original EC evidence. A different principal catalytic
  equation alone never suppresses a label. An explicit negative statement
  matched to the exact molecule, without competing primary evidence, affects
  that EC pair only. `split.csv` records each successor check. A class link
  requires complete fixed participants, signed stoichiometry, accepted
  functional groups and one common anchored isomeric fragment on both sides.
  Such links remain `inherited_only`; `activity.csv` distinguishes them from
  exact catalytic equations. `without_ec.csv` includes new unlabelled rows.
- `regression/r8_archives.csv`, `r8_changes.csv` and `r8_pilot.csv` compare
  strict retrieval with R8. Count archive, gene and equation once even when
  multiple ECs reach the same equation. The historical broad replay includes
  all metabolic labels for audit. Use `ec_specific` for strict handoff.

## R8: structural alternatives

Use the R7 release and its frozen dependencies, the R3 molecule ledger, the
v2.7 EC normalizer, local Qwen weights and original authority files. Supply the
additional [ChEBI](https://www.ebi.ac.uk/chebi) release 258 files (CC BY 4.0)
at the paths in `agd_variant_sources.PINS`, and the [KEGG REST](https://rest.kegg.jp/)
records listed in `agd_variant_ec._CURRENT` under
`outputs/agd-variant-resolution-20261220/kegg-r8/`. For each batch the path
is `records-<id>+<id>....txt`, corresponding to the GET request for those
IDs joined by plus signs. All files are checked against pinned hashes.

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_variant_resolution \
    --resource-root . --work outputs/agd-variant-resolution-20261220 \
    --output /path/to/new/AGD-v2.7-R8
```

The build checks every R7 row, keeps the open pool byte-for-byte and adds
separate metabolic and transport evidence exports. The CLI uses the paired
`ec.sqlite` with `--annotation-backend agd --ez-stage --prepare-only --index`.
The database is a lookup resource. Neither the evidence score nor an EC
relationship is an enzyme activity measurement.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R8/alphagem_master.sqlite") as db:
    children = db.find_structural_instances("AGDr_0036254")
    page = db.structural_assignments("AGDr_0036254", start=0, limit=100)
    for row in page["items"]:
        print(row["id"], row["decision"], row["terms"])
```

- `weak.csv` covers every R7 equation with structural issues. `trials.csv`
  records individual structure changes, charged forms, wildcard fragments and
  whole-equation comparisons. `instances.csv` includes old and new links.
  `new_equations.csv` counts unique new rows only. `V8r_` rows are closed,
  without gene associations. The structure does not establish direction.
- `axes.csv` and `assignments.csv` describe an independent audit. Published
  structures take precedence over the unconstrained stereochemistry of a
  parent. One nonempty original graph crossing a membrane uses one choice
  on both sides. An empty identifier never equates two unknown molecules.
  Each assignment holds [compound ID, relative site, signed coefficient,
  isomeric SMILES] for all slots; an address is not a unique molecule.
  Symmetry, unsupported stereochemistry, conflicting descriptors and collapsed
  slots can produce duplicates or rejected assignments. Never treat this
  enumeration as a physical feasibility or activity test.
- At most 64 binary assignments per molecule are cached, and at most 256
  assignments per parent are materialized in full. Larger spaces retain all
  axes without sampling: `assignments` is a decimal string; pass `next` as
  the next zero-based offset, or request any address directly. Only the
  endpoints are checked during the build for large products; the requested
  page is checked on read. `blocked` applies to the original structure axes;
  `verified_children` also includes alternative ionic and acyl projections.
  Unconfirmed assignments never feed the EC index or the COBRA exports.
- `fragments.csv`, `fragment_equations.csv`, `wildcards.csv`,
  `wildcard_equations.csv`, and `missing_structures.csv` preserve the source
  and blocking reasons. Decomposing a salt does not show ions move together.
  For acyl groups require a named ChEBI class path, an exact cut, matching
  fragments, compatible chain restrictions and a complete source equation.
- `ec_gaps.csv` tracks the 38,396 original gaps. All new equations go through
  the same check before inheritance. `kegg_versions.csv` shows why a label
  cannot be joined to an older column on the accession alone. Rhea family
  links are marked inherited. `catalytic_checks.csv` compares eligible parent
  labels to current ENZYME catalytic activities and approved full structures.
  Common parental scope is necessary but not sufficient. A translocation,
  unverified change of electron carrier or unknown joint identity cannot
  confer an EC. `without_ec.csv` includes unresolved *and* newly added
  equations without a scoped EC. Its size can grow despite fixing old gaps.

## R7: structural instances and missing EC

R7 builds from the frozen R6 database. It keeps the original equations and
does not alter the solver pool or the gene–EC threshold. To rebuild with
the archived local sources, the R3/R4/R5/R6 releases, the local model, and
the Swiss-Prot 2026_04 catalytic activity batches and receipts under
`outputs/agd-evidence-expansion-20261220/swiss-cc-2026_04/`:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_evidence_expansion \
    --resource-root . --work outputs/agd-evidence-expansion-20261220 \
    --output /path/to/new/AGD-v2.7-R7
```

1. Read each R6 parent and record a local Qwen routing receipt for its
   evidence profile. The prediction orders checks; it cannot supply SMILES,
   assign an EC or waive a gate. For missing structures, require the
   representative compound accession or an explicitly documented child.
   A common skeleton may locate an isomer, but cannot authorize one.
   Preserve formula, charge and all previously specified stereochemistry.
2. Reuse a verified full column (including validated proton changes) or write
   a distinct `V7r_` structural instance with zero flux and no GPR. Transport
   of a shared solute preserves the same identity on each side. Multiple
   independently ambiguous slots require a previously supported joint
   equation. Inspect `structures.csv`, `instances.csv` and `decisions.csv`.
3. Check missing ECs against complete source equations, official Rhea
   relationships, Swiss-Prot catalytic activity blocks, model records and
   current ENZYME definitions. `ec_gaps.csv` separates the first decision
   from the final lookup after instance linkage. `inheritance.csv` preserves
   blocked transfers. `without_ec.csv` retains every final unlabelled equation,
   including new instances. A verified source ID is a separate lookup path.
4. `sides.csv` reports materials on both signed sides independently. Neither
   a sign nor a structure specifies which substrate a protein acts on.
   `previously_blocked.csv` rechecks the 5,322 R6 metabolic parents with
   usable ECs but incomplete structures. The strict projection remains
   separate from these per-side results and from actual model inference.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R7/alphagem_master.sqlite") as db:
    record = db.find_source_annotations("Rhea", "11572")  # no EC required
    if record["equation"]:
        rid = record["equation"]["id"]
        children = db.find_structural_instances(rid)
        sides = db.annotation_sides(rid)
```

## R6: annotation catalogue

R6 adds a searchable evidence layer without changing any R5 reaction,
constraint, GPR or solver column. Run with the pinned upstream files, the
local Qwen3 8B weights/server and the frozen 18-archive and 100-case inputs:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_annotation_union \
    --resource-root . --r3 outputs/agd-formula-recovery-20261217/AGD-v2.7-R3 \
    --r5 outputs/agd-family-retention-20261217/AGD-v2.7-R5 \
    --work outputs/agd-annotation-union-20261220 --extract-missing \
    --output /path/to/new/AGD-v2.7-R6
conda run -n AlphaGEM python -m src.agd_union_review /path/to/new/AGD-v2.7-R6 /path/to/new/scope
```

The four source packages under `--work/inputs/` contain ordered sources and
compounds. The optional extraction flag reconstructs absent packages from
local archives, including the cached KEGG originals in
`outputs/agd-annotation-union-20261220/inputs/external-raw/`. Files are
version-locked, not downloaded on demand. The manifest describes MNX 4.5,
Rhea 143 (masters, not four counts per direction), ModelSEED, BiGG 1.6,
KEGG (2026-12-16 roster and historical items), archived MetaCyc, and
VMH/SABIO-RK via MNX cross-references. This is not a census of live sites.
The supplementary MNX projections, including 246 ModelSEED records absent
from the publisher packages and one BiGG sink, cannot create new equations.
One MetaCyc registration has no corresponding source equation. It remains
marked `registration_only`. R5 historical IDs are checked separately from
the chemical outcome of the corresponding source packets.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("/path/to/new/AGD-v2.7-R6/alphagem_master.sqlite") as db:
    evidence = db.find_annotation_equations("4.4.1.13")
    handoff = db.find_annotation_equations("4.4.1.13", ez_only=True)
    equation = db.get_annotation_equation(evidence[0]["equation_id"])
```

- `annotation_inventory` and `equations.csv` give one row per retained
  equation. Read `lookup_ec` for all labels and `verified_scope_ec` to exclude
  unverified IDs and EC 7 links without transport roles. Neither field
  establishes substrate specificity. `annotation_ec` records normalized and
  raw evidence; `annotation_lookup` collapses each EC/equation pair and flags
  inheritance. `annotation_alias` resolves every eligible R5 ID and chain
  instance, including those reusing open columns.
- `sources.csv` and `annotation_source` record one result per source ID.
  `annotation_origin` preserves historical registrations independently.
  `routing/` records real local model calls for each distinct evidence
  profile. These only order the checks. Unique molecular graphs, isotope
  and stereo checks, exact charge and composition, signed rational ratios
  and relative membrane sites govern admission. Reverse/scaled equations
  share an entry. A form change needs reversible site edits and per-role
  proton accounting. For a previous publisher link a same-charge tautomer
  also requires mutual explicit enumeration. Unproven variants remain
  separate forms; counts do not estimate distinct enzymatic activities.
- `open_pool/` is copied byte-for-byte. `annotation_pool/` contains
  zero-bound metabolic and transport exports with no GPR. The paired
  `ec.sqlite` is for [preparation only](ec-handoff.md). The regression
  directory compares metabolic lookup and strict handoff separately. The
  optional scope report includes transport. No model rebuilding, inference
  or automatic change of the production reference occurs.

## R5: model pool and family evidence

Build into a new directory with R3/R4 and their archived inputs available:

```sh
conda run --no-capture-output -n AlphaGEM python -m src.agd_family_retention \
    --resource-root . --r3 outputs/agd-formula-recovery-20261217/AGD-v2.7-R3 \
    --r4 outputs/agd-evidence-rescue-20261217/AGD-v2.7-R4 \
    --output outputs/agd-family-retention-20261217/AGD-v2.7-R5
```

The build checks the frozen releases, including every inherited table, the
old term ledger and constraints. It publishes a separate master and manifest
after reloading the exports. It uses the stored EC scores; no species model
or embeddings are regenerated. It does not switch the production database.

- **Selection:** `全库逐条去留.csv` and `retention` give a decision for each of
  the 84,620 input IDs. `retention_pool` selects open, balanced, nonzero
  equations with no repeated molecular graph at one role. Strict graph quality
  is separate: incomplete stereochemistry can suffice for stoichiometry, not
  for assigning a unique substrate. Missing composition, failed balance,
  annotation-only, closed, degenerate and ambiguous records stay out.
- **Export:** `pool_matrix` and `open_pool/` give 27,796 metabolic and 8,722
  transport columns. `pool_alias` preserves 17 other open IDs whose signed
  coefficients, metabolite IDs, roles and bounds are identical. Representatives
  prefer an indexed ID, then an ID with its own EC, then lexical order.
  EC lists remain specific to each ID. JSON and TXT are COBRA reaction pools
  with relative roles, not species compartments, GPRs, a medium or an objective.
- **Fatty chains:** `inventory/` includes documented free acids, their anions
  and derivatives. `fatty_compound` preserves structures and provenance. For
  the paired single-chain route, at least one slot must be a free acid or
  acyl-CoA template. Require a witnessed C4+ linear chain and both molecular
  endpoints, preserving double-bond positions and E/Z geometry. Operational
  short, medium, long, very long and ultra-long limits are C4–6, C7–12,
  C13–21, C22+ and C28+, respectively, subject to the original graph.
  Recheck both cuts, explicit spacers, acceptor stereochemistry, proton edits
  within the same role, and full rational stoichiometry. Transport cannot
  change the ionization of the transported acid. Complex transformations that
  fail the intact acceptor or phosphate-transfer check remain unsupported.
  No arbitrary chains are appended. Multi-chain and chain-changing chemistry
  are outside this expansion rule.
- **Evidence:** `脂肪酸具体实例.csv` and `fatty_lookup` link parent and child
  with separate EC fields. A link is a structural match, never an enzyme
  assignment. `FAr_` equations are outside the flux table. `fatty_collision`
  records reversible protonation differences with the corresponding native
  column and local protons. Use only independently open native equations with
  their own evidence. `direct_link` separately checks specific Rhea originals
  without requiring a generic parent edge, including ChEBI, stereochemistry
  and stoichiometric projection.
- **Protein states:** `protein/mean.json` records equal weighting of distinct
  standard sequences in the 2026_04 EC reference, as polymer residues plus
  terminal water. The display proxy is not a measured protein or holoenzyme.
  All 18,062 incomplete originals are screened. Only a matched carrier in one
  role with verified state differences and balanced fixed compounds passes.
  Unknown common charge and backbone cancel within that equation only. Exact
  rational means are checked alongside symbolic cancellation. See
  `蛋白状态条件保留.csv`, `protein_equation` and `protein_decision`.
- **Comparison:** `剩余缺口分类.csv` is restricted to the 15,083 unresolved R4
  rows. `regression/` compares existing EC retrieval by ID and by matrix column
  across the 18 archives and 100 cases. It does not assess enzyme activity,
  substrate specificity or growth.

```python
from src.agd_reaction_database import AGDReactionDatabase

with AGDReactionDatabase("outputs/agd-family-retention-20261217/AGD-v2.7-R5/alphagem_master.sqlite") as db:
    print(db.retention_status("AGDr_0039476"))
    for r in db.find_fatty_instances("AGDr_0039476", label="C18:1(9Z)"):
        print(r["equation_id"], r["kind"], r["source_ec"], r["own_ec"])
```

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
