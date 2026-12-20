"""R27: reconcile paired chain lengths in the remaining two-slot originals."""
import argparse
from pathlib import Path

from .agd_alternative_resolution import _artifacts as export_prior
from .agd_annotation_union import _table
from .agd_paired_resolution import publish
from .agd_series_register import project, register
from .agd_union_interface import _SERIES
from .agd_variant_resolution import check_previous_tables

_BASE = "outputs/agd-alternative-clauses-20261221/AGD-v2.7-R26"
_PIN = "fa451c95b64296ff28f31a9d47879e0a32773142b28ff933f9c0ea715db281ff"
_APPEND = ("paired_trial", "paired_source", "paired_equation", "paired_compound", "paired_term", "paired_side")


def _review(root, db, report):
    report["series"], report["delta"] = register(root, db)
    project(db)


def _validate(db, base):
    n = check_previous_tables(db, base, append=_APPEND, archives={"acid_outcome": "series_prior_outcome"})
    for sql in (
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT * FROM previous.replay_equation EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT * FROM series_prior_outcome EXCEPT SELECT * FROM previous.acid_outcome""",
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM series_label)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT equation_id,ec FROM main.annotation_lookup EXCEPT SELECT equation_id,ec FROM previous.annotation_lookup
           EXCEPT SELECT equation_id,ec FROM series_label""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT id FROM previous.replay_equation
           EXCEPT SELECT id FROM main.paired_equation""",
        """SELECT equation_id,chemical_key FROM main.paired_trial EXCEPT SELECT id,chemical_key
           FROM main.replay_equation WHERE partition='metabolic' AND strict_structure""",
        """SELECT id FROM main.paired_equation WHERE flux_id IS NOT NULL OR kind!='derived'
           OR partition!='metabolic' OR NOT strict_structure""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure GROUP BY 1 HAVING count(*)!=1""",
        """SELECT accession FROM main.annotation_source WHERE source='Rhea' AND packet LIKE '%POLYMER:%'
           EXCEPT SELECT accession FROM series_source""",
        """SELECT accession FROM series_source EXCEPT SELECT accession FROM main.annotation_source
           WHERE source='Rhea' AND packet LIKE '%POLYMER:%'""",
        """SELECT mid FROM main.paired_term EXCEPT SELECT id FROM main.acid_active_compound""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT equation_id FROM main.acid_active_side
           GROUP BY equation_id HAVING count(*)=2 AND count(DISTINCT side)=2""",
        """SELECT accession FROM main.paired_source s WHERE json_extract(s.detail,'$.instances')!=
           (SELECT count(*) FROM main.paired_trial t WHERE t.accession=s.accession)""",
        """SELECT id FROM main.acid_outcome WHERE handoff AND id NOT IN
           (SELECT id FROM previous.acid_outcome WHERE handoff) EXCEPT SELECT equation_id FROM series_label WHERE ready""",
    ):
        if row := db.execute(sql + " LIMIT 1").fetchone():
            raise ValueError("R27 consistency failure: " + sql + str(row))
    return n


def _artifacts(db, stage, base, hashes):
    for name in ("label", "slot", "source", "prior_outcome"):
        _table(db, stage / ("series_" + name + ".csv"), f"SELECT * FROM series_{name} ORDER BY 1,2")
    return export_prior(db, stage, base, hashes)


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_SERIES, previous="r26",
                   version="r27", review=_review, verify=_validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
