"""R25: audit bond assignments, then split paired repeat families by witnessed structures."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from . import agd_paired_authority as authority
from . import agd_paired_family as family
from . import agd_paired_linkage as linkage
from . import agd_paired_scope as scope
from .agd_acid_resolution import _export, copy_archives
from .agd_annotation_union import _MASTER, _table
from .agd_formula_trace import _check
from .agd_paired_overlay import overlay
from .agd_paired_register import register
from .agd_position_regression import regression
from .agd_union_export import export
from .agd_union_interface import _PAIRED, build_index
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-primary-clauses-20261221/AGD-v2.7-R24"
_PIN = "8f7b29bdf3f4d1e8e04c949e4e5c5abf0e26a4744cda577fc92356baca3b51d9"


def validate(db, base):
    n = check_previous_tables(db, base, archives={"acid_outcome": "paired_prior_outcome"})
    for old, new in (("previous.annotation_lookup", "paired_prior_annotation_lookup"),
                     ("previous.replay_equation", "paired_prior_replay_equation"),
                     ("previous.replay_active_instance", "main.replay_active_instance"),
                     ("previous.acid_outcome WHERE id IN (SELECT equation_id FROM paired_withheld)",
                      "paired_prior_outcome")):
        for a, b in ((old, new), (new, old)):
            if db.execute(f"SELECT * FROM {a} EXCEPT SELECT * FROM {b} LIMIT 1").fetchone():
                raise ValueError("Changed previous results: " + a)
    for query in (
        """SELECT * FROM previous.acid_outcome WHERE id NOT IN (SELECT equation_id FROM paired_withheld)
           EXCEPT SELECT * FROM main.acid_outcome""",
        """SELECT * FROM previous.annotation_lookup p WHERE NOT EXISTS
           (SELECT 1 FROM paired_withheld w WHERE w.equation_id=p.equation_id AND w.ec=p.ec)
           EXCEPT SELECT * FROM main.annotation_lookup""",
        """SELECT id,name,terms,partition,kind,strict_structure,flux_id,chemical_key FROM previous.replay_equation
           EXCEPT SELECT id,name,terms,partition,kind,strict_structure,flux_id,chemical_key FROM main.replay_equation""",
        """SELECT * FROM previous.replay_equation WHERE id NOT IN (SELECT equation_id FROM paired_withheld)
           EXCEPT SELECT * FROM main.replay_equation""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
           EXCEPT SELECT id,ec,handoff,strict_structure FROM main.acid_outcome""",
        """SELECT id,ec,handoff,strict_structure FROM main.acid_outcome
           EXCEPT SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT id FROM previous.replay_equation
           EXCEPT SELECT id FROM paired_equation""",
        """SELECT id FROM paired_equation INTERSECT SELECT id FROM previous.replay_equation""",
        """SELECT id FROM paired_compound INTERSECT SELECT id FROM previous.acid_active_compound""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure GROUP BY 1 HAVING count(*)!=1""",
        """SELECT equation_id,chemical_key FROM paired_trial EXCEPT SELECT id,chemical_key
           FROM main.replay_equation WHERE strict_structure AND partition='metabolic'""",
        """SELECT equation_id FROM paired_trial WHERE decision='reused' EXCEPT SELECT id FROM previous.replay_equation""",
        """SELECT mid FROM paired_term EXCEPT SELECT id FROM main.acid_active_compound""",
        """SELECT id FROM main.replay_equation EXCEPT SELECT equation_id FROM main.acid_active_side
           GROUP BY equation_id HAVING count(*)=2 AND count(DISTINCT side)=2""",
        """SELECT accession FROM paired_source s WHERE json_extract(s.detail,'$.instances')!=
           (SELECT count(*) FROM paired_trial t WHERE t.accession=s.accession)
           OR json_extract(s.detail,'$.hypotheses')!=(SELECT count(*) FROM paired_hypothesis h
           WHERE h.accession=s.accession)""",
        """SELECT json_extract(detail,'$.chemical_key') FROM paired_hypothesis
           INTERSECT SELECT chemical_key FROM main.replay_equation WHERE strict_structure""",
        """SELECT id,ez_ready FROM main.replay_equation WHERE id IN
           (SELECT id FROM paired_equation UNION SELECT equation_id FROM paired_withheld)
           EXCEPT SELECT id,handoff FROM main.acid_outcome""",
    ):
        if found := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R25 consistency error: " + query + repr(found))
    return n

def _artifacts(db, stage, base, hashes):
    # Keep historical decisions as receipts, not a competing live label table.
    for name, sha in hashes.items():
        if name.startswith("clause_") or name == "ionic_scope.csv":
            shutil.copyfile(_check(base / name, sha), stage / name)
    for name in ("source", "trial", "compound", "term", "side", "equation", "label", "hypothesis",
                 "withheld", "linkage", "prior_outcome", "display"):
        order = "1,2,3" if name == "trial" else "1,2"
        _table(db, stage / f"paired_{name}.csv", f"SELECT * FROM paired_{name} ORDER BY {order}")
    _table(db, stage / "current_ec_pairs.csv", """
        SELECT equation_id,ec,strict_structure,ez_ready,evidence,scope_conflict,unverified_only
        FROM main.annotation_lookup ORDER BY 1,2""")
    return _export(db, stage, current_scope=True)


def _review(root, db, report):
    ctx = scope.context(root)
    report["authority"] = authority.audit(root)
    report["activity_records"] = ctx["activities"]
    data = family.review(root, db)
    report["family"] = data["stats"]
    report["linkage"] = linkage.audit(db, ctx["clauses"], report["authority"]["alpha_conflict"])
    report["delta"] = register(db, data, ctx)
    overlay(db)


def publish(root, output, *, base_dir, pin, release, previous, version, review, verify, artifacts):
    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / base_dir
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prior = json.loads(_check(base / "summary.json", pin).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=release, previous_master=hashes[_MASTER], previous_manifest=pin,
                  previous_coverage=prior["coverage"], routing=prior["routing"], catalogue=prior["catalogue"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            db.execute("BEGIN")
            review(root, db, report)
            db.commit()
            print("Decisions", report["delta"], flush=True)
            report["verified_tables"] = verify(db, base)
            report["coverage"] = artifacts(db, stage, base, hashes)
            print("Coverage", report["coverage"], flush=True)
        copy_archives(base, stage, hashes)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=release)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=pin, previous=previous, version=version)
        _check(src, hashes[_MASTER])
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(output)
    return report


def build(root, output):
    return publish(root, output, base_dir=_BASE, pin=_PIN, release=_PAIRED, previous="r24", version="r25",
                   review=_review, verify=validate, artifacts=_artifacts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
