"""R16: verify original drawings, positional evidence and EC scope on the frozen R15 catalogue."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from .agd_annotation_union import _MASTER, _table
from .agd_evidence_replay import _statistics
from .agd_formula_trace import _check
from .agd_position_regression import regression
from .agd_union_interface import build_index, _DOMAIN
from .agd_variant_resolution import check_previous_tables
from .plmsearch_pipeline import file_sha256

_BASE = "outputs/agd-witness-scope-20261220/AGD-v2.7-R15"
_PIN = "1b2966f05789a490f3a8847114999dba3eb20846baebb70913338c49f2e9ba47"


def _validate(db, base):
    n = check_previous_tables(db, base)
    prior = "SELECT equation_id,ec,inherited_only,scope_conflict,unverified_only FROM previous.annotation_lookup"
    current = prior.replace("previous.", "main.")
    for query in (
        prior + " EXCEPT " + current,
        current + " EXCEPT " + prior + """ EXCEPT SELECT equation_id,ec,0,0,0 FROM domain_supplement
            WHERE decision='current_class_member'""",
        """SELECT * FROM previous.annotation_lookup EXCEPT SELECT * FROM main.annotation_lookup
            EXCEPT SELECT a.* FROM previous.annotation_lookup a JOIN domain_terminal t ON a.equation_id=t.parent
            WHERE t.decision='verified'""",
        """SELECT parent,child FROM domain_instance INTERSECT SELECT parent,child FROM previous.replay_active_instance""",
        """SELECT x.parent FROM domain_instance x JOIN main.replay_equation c ON x.child=c.id
            JOIN main.replay_equation p ON x.parent=p.id
            WHERE NOT c.strict_structure OR c.partition!=p.partition OR p.strict_structure""",
        """SELECT id,name,terms,flux_id,kind,partition FROM main.replay_equation EXCEPT
            SELECT id,name,terms,flux_id,kind,partition FROM previous.replay_equation""",
        """SELECT id FROM main.replay_equation WHERE strict_structure
            EXCEPT SELECT id FROM previous.replay_equation WHERE strict_structure
            EXCEPT SELECT parent FROM domain_terminal WHERE decision='verified'""",
        """SELECT id FROM previous.replay_equation WHERE strict_structure
            EXCEPT SELECT id FROM main.replay_equation WHERE strict_structure""",
        """SELECT chemical_key FROM main.replay_equation WHERE strict_structure
            GROUP BY chemical_key HAVING count(*)!=1 OR NOT length(coalesce(chemical_key,''))""",
        """SELECT id FROM main.annotation_equation EXCEPT SELECT equation_id FROM domain_active_side
            GROUP BY equation_id HAVING count(*)=2 AND min(side)='negative' AND max(side)='positive'""",
        """SELECT id,verified_scope_ec,eligible,strict_structure FROM main.annotation_inventory
            EXCEPT SELECT id,ec,handoff,strict_structure FROM domain_outcome""",
        """SELECT source,accession FROM domain_original o JOIN main.annotation_source s USING(source,accession)
            WHERE s.equation_id IS NOT NULL AND s.equation_id!=o.equation_id""",
        """SELECT parent FROM domain_space EXCEPT SELECT parent FROM domain_factor""",
        """SELECT parent,cast(ordinal AS TEXT) FROM main.witness_origin EXCEPT SELECT parent,ordinal FROM domain_origin""",
        """SELECT id,origin_count,verified_count FROM domain_drawing EXCEPT
            SELECT assignment_id,count(*),sum(child IS NOT NULL OR verified_equation IS NOT NULL)
            FROM domain_origin WHERE assignment_id IS NOT NULL GROUP BY assignment_id""",
    ):
        if row := db.execute(query + " LIMIT 1").fetchone():
            raise ValueError("R16 consistency failure: " + query + " " + str(row))
    return n


def _export(db, stage):
    stats = _statistics(db, stage, position=True, expected_parents=(16753, 5315))
    for name in ("authority", "position", "fragment", "terminal", "terminal_molecule", "pair", "reference", "block",
                 "space", "address", "factor", "record", "origin", "drawing", "instance", "supplement",
                 "original", "active_side", "outcome"):
        _table(db, stage / (name + ".csv"), f"SELECT * FROM domain_{name} ORDER BY 1,2")
    _table(db, stage / "without_ec.csv", "SELECT * FROM domain_outcome WHERE ec='' ORDER BY id")
    _table(db, stage / "without_strict_instance.csv", """
        SELECT * FROM domain_outcome WHERE NOT strict_structure AND NOT children ORDER BY id""")
    _table(db, stage / "recovered_parents.csv", """
        SELECT a.parent,b.name,b.partition,a.child,c.name AS child_name,a.relation,b.ec AS parent_ec,
            c.ec AS child_ec,c.handoff,a.substitutions,a.proof
        FROM domain_instance a JOIN domain_outcome b ON a.parent=b.id JOIN domain_outcome c ON a.child=c.id
        ORDER BY a.parent,a.child""")
    return stats


def build(root, output):
    from . import agd_domain_authority, agd_domain_factors, agd_domain_fragments
    from . import agd_domain_indexed, agd_domain_outcomes, agd_domain_positions
    from . import agd_domain_references, agd_domain_scope, agd_domain_terminals
    from .agd_union_export import export

    root, output = Path(root).resolve(), Path(output).resolve()
    base = root / _BASE
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    prior = json.loads(_check(base / "summary.json", _PIN).read_bytes())
    hashes = prior["output_sha256"]
    src = _check(base / _MASTER, hashes[_MASTER])
    _check(base / "ec.sqlite", hashes["ec.sqlite"])
    report = dict(release=_DOMAIN, previous_master=hashes[_MASTER], previous_manifest=_PIN,
                  previous_coverage=prior["coverage"], routing=prior["routing"])
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        master = stage / _MASTER
        shutil.copyfile(src, master)
        _check(master, hashes[_MASTER])
        with closing(sqlite3.connect(master.as_uri(), uri=True)) as db, db:
            db.execute("PRAGMA foreign_keys=ON")
            report["positions"] = agd_domain_positions.audit(db)
            report["fragments"] = agd_domain_fragments.audit(root, db)
            report["references"] = agd_domain_references.audit(root, db)
            report["authority"] = agd_domain_authority.audit(root, db)
            report["terminals"] = agd_domain_terminals.audit(root, db)
            report["scope"] = agd_domain_scope.audit(root, db)
            print("Verified source labels", report["scope"], flush=True)
            report["sides"] = agd_domain_outcomes.overlay(db)
            report["addresses"] = agd_domain_indexed.audit(db)
            report["records"] = agd_domain_indexed.register(db)
            report["factors"] = agd_domain_factors.audit(db, limit=4096)
            report["outcomes"] = agd_domain_outcomes.ledger(db)
            print("Decisions", report["outcomes"], flush=True)
            db.commit()
            report["verified_tables"] = _validate(db, base)
            report["coverage"] = _export(db, stage)
            print("Coverage", report["coverage"], flush=True)
        for name, sha in hashes.items():
            if name.startswith(("open_pool/", "routing/")):
                (stage / name).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(_check(base / name, sha), stage / name)
                _check(stage / name, sha)
        report["closed_exports"] = export(master, stage / "annotation_pool")
        frozen = _check(root / "outputs/ec-v2-20261216/coverage/ec.sqlite",
                        prior["regression"]["inputs"]["coverage/ec.sqlite"])
        report["index"] = build_index(master, frozen, stage / "ec.sqlite", release=_DOMAIN)
        report["regression"] = regression(root, base, master, stage / "regression",
                                          pin=_PIN, previous="r15", version="r16")
        _check(src, hashes[_MASTER])
        report["output_sha256"] = {str(p.relative_to(stage)): file_sha256(p)
                                   for p in sorted(stage.rglob("*")) if p.is_file()}
        (stage / "summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
        stage.rename(output)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    build(args.resource_root, args.output)
