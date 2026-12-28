# Historical R36 experimental activity supplement

This optional companion file documents how older R36 preparations were
augmented. Current preparation and scoring do not use it. The historical
evidence is readable by the [offline audit](reaction-decisions.md) only.
Do not use these augmented candidate sets for independent validation.
The builder needs the pinned Swiss-Prot 2026_04 protein catalogue including
source.tsv.gz, Rhea 143 audit + reviewed crosswalk, and the following
[UniProt catalytic activity stream](https://rest.uniprot.org/uniprotkb/stream?compressed=true&fields=accession%2Ccc_catalytic_activity&format=tsv&query=%28reviewed%3Atrue%29%20AND%20%28ec%3A%2A%29) (save as activities.tsv.gz).
Later UniProt releases require a coordinated rebuild; the decompressed
stream must match the pinned digest and contain 279,887 distinct entries.

```bash
conda run -n AlphaGEM python -m src.agd_activity_build \
    --resource-root . --activities activities.tsv.gz \
    --index data_available/agd/AGD-v2.7-R36/ec.sqlite \
    --output data_available/agd/AGD-v2.7-R36/activity.sqlite
```

The activity table contains protein accession and sequence SHA-256, Rhea
master, AGD reaction ID, PMIDs, raw protein labels, lookup EC, basis and
R36 material status. Inspect with e.g. `SELECT * FROM activity WHERE
lookup_ec='3.6.1.77' AND accession='P11930'`. No EC cross-product is created.
A PMID with ECO:0000269 must refer to the exact catalytic activity, never
only a direction, a neighbouring clause or a similarity transfer. Only
verified, unlabelled, metabolic leaves qualify. Use a direct activity EC
first; otherwise use a protein's sole complete EC as a **search key** only
when any other labels are compatible prefixes. Conflicts and multiple ECs
without an explicit clause stay queryable by accession with an empty key.

The historical adapter verifies the master, index, leaf policy, reference and logical
record digest. A passing EC (at least 0.4) and a PLM hit for that EC above
0.9 are both required. Prefer identical full sequence and matching accession,
otherwise the highest scoring reference(s); do not skip a closer protein
because it has no citation. With --exclude-self no identical accession,
sequence or PLM input can supply evidence. Neither mode is an independent
activity benchmark: inherited labels and homologous evidence can overlap.
A sequence match is database retrieval. A transfer is a hypothesis.

See activity_evidence.tsv for references and experiment IDs. Strict rows
use full signed terms from the paired AGD master, and other rows retain
their original side status in the NC650 ledger. No score is added, no
bounds are opened, and no gene rule is written.
