# Apply resolved AGD assignments to one model

Run `python -m src.agd_insertion` in the AlphaGEM environment to switch the
**model insertion step only** to an AGD v2 master (tested with 2.7). This
standalone step does not rerun homology, infer protein functions or gapfill.
The default legacy CLI and experimental `database` backend are unchanged.
The AGD master is an external read-only resource. Never substitute an EC,
a database cross-reference or a catalogue side label for a resolved assignment.

For example, save the following array as `decisions.json` and check reuse
against the repository's iML1515 JSON:

```json
[{"reaction_id":"AGDr_0025891","role_to_site":{"0":"c"},"evidence_id":"iML1515:PGI"}]
```

```bash
conda run -n AlphaGEM python -m src.agd_insertion \
  --db var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite \
  --model models/iML1515.json --reference-model iML1515 \
  --decisions decisions.json --output-dir working/agd-checked
```

- The model input accepts JSON or SBML. Output must be a new directory.
  Success writes one re-read-checked `model.json` and `audit.json`. The audit
  records input hashes, each original assignment and each decision. With
  `--dry-run`, perform the same decisions on a copy and publish only the audit.
  A conflict returns exit 1 and publishes the reasons without a model; a
  malformed input file or failed export raises an error.
- Supply `--reference-model` only for an established reference namespace.
  Optionally give its actual model via `--template` when recovering a linked
  reaction missing from this draft. Only a verified whole equation can anchor
  the corresponding target metabolite IDs. Target sites, composition and
  identifiers are checked; no template gene or bound is copied.
- A reuse needs an explicit assignment of every AGD position to an existing
  model site, plus an evidence ID. Even with an identical equation, an
  incompatible GPR is a conflict. An existing GPR, flux interval, objective
  and signed equation remain unchanged; no OR branch is generated.
- A new enzymatic insertion also needs `"complete":true`, `"gpr"` (a complete
  target Boolean rule), `"bounds":[lower,upper]` (a finite nonempty interval
  containing zero, within catalogue limits), and `--target-fasta` containing
  normalized target protein IDs. These assertions must come from the
  upstream catalytic and localization decisions; this writer does not
  establish their biological validity. Rule genes are checked against the
  actual target FASTA, not inherited draft genes. Unconnected reactions,
  annotation-only entries, ambiguous matches, unresolved formula/site
  duplicates and collapsed transport positions cannot be added.
- Python: open `src.agd_reaction_database.AGDReactionDatabase(path)` as a
  context manager for lookups and read-only `prepare_for_model` inspection.
  Preparation and writing share the checks for internal reactions, unresolved
  duplicates and a connection to an existing metabolite. Equal formulae and
  charges at matching sites can block insertion as an unresolved overlap,
  even if no participant IDs match. They never establish equivalence.
  A shared Rhea accession alone does not permit reuse. An `add` preflight
  still requires separate catalytic evidence, target genes and bounds.
  `src.agd_insertion.apply_batch(model, db, decisions, reference_model=namespace,
  target_genes=ids, reference_template=template)` returns a copy and an audit
  list. No change to the input model is permitted. If any row has status
  `conflict`, additions are marked `rolled_back` and the returned copy is
  unchanged. Repeated submissions must use the same reference context.
