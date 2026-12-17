"""Build a separate AGD v2.7 snapshot of closed, R-derived annotations."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
from itertools import permutations
import json
from pathlib import Path
import shutil
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import rdBase

from .agd_formula_export import export
from .agd_formula_graph import inventory, match_files
from .agd_formula_join import Expansion
from .agd_formula_route import audit_route
from .agd_formula_trace import _rows, trace
from .agd_formula_verify import verify
from .plmsearch_pipeline import file_sha256


_SCHEMA = """
CREATE TABLE formula_decision(
  reaction_id TEXT PRIMARY KEY REFERENCES reaction, source_id TEXT NOT NULL UNIQUE,
  causes TEXT NOT NULL, outcome TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
  child_count INTEGER NOT NULL CHECK(child_count>=0)
);
CREATE TABLE generic_instance(
  parent_id TEXT NOT NULL REFERENCES formula_decision, child_id TEXT NOT NULL REFERENCES reaction,
  origin TEXT NOT NULL CHECK (origin IN ('derived_closed','existing_equation')),
  proof TEXT NOT NULL CHECK(json_valid(proof)), PRIMARY KEY(parent_id,child_id)
) WITHOUT ROWID;
CREATE INDEX instance_by_child ON generic_instance(child_id);
CREATE TABLE generic_ec(
  parent_id TEXT NOT NULL, child_id TEXT NOT NULL, ec TEXT NOT NULL,
  PRIMARY KEY(parent_id,child_id,ec),
  FOREIGN KEY(parent_id,child_id) REFERENCES generic_instance
) WITHOUT ROWID;
CREATE INDEX generic_by_ec ON generic_ec(ec,child_id);
CREATE INDEX generic_accession ON reaction_accession(reaction_id,namespace,accession);
CREATE VIEW generic_lookup AS
  SELECT i.parent_id,d.source_id,i.child_id,e.ec,i.origin,r.partition,
         1 AS inherited_annotation_only,i.proof
  FROM generic_instance i JOIN formula_decision d ON d.reaction_id=i.parent_id
  JOIN reaction r ON r.id=i.child_id LEFT JOIN generic_ec e USING(parent_id,child_id);
"""


def _alignment(graphs, terms, destination):
    """Record all equivalent relative role assignments; do not infer a membrane side."""
    target = {(graphs[mid], role): q for mid, role, q in destination}
    choices = []
    for roles in permutations(sorted({role for mid, role, q in destination})):
        if set(range(len(roles))) != {role for mid, role, q in terms}:
            continue
        ratios = {target.get((graphs[m], roles[r]), 0) / q for m, r, q in terms}
        if len(target) == len(terms) and len(ratios) == 1 and 0 not in ratios:
            choices.append(dict(parent_to_child_role=roles, signed_scale=str(ratios.pop())))
    if not choices:
        raise ValueError("Matched reaction lost its site or signed scale")
    return choices


def _add_child(db, rid, terms, parents, ecs):
    alias = "generic:" + rid
    name = "R-derived instance of " + ", ".join(sorted(parents))
    refs = {"ec-code": sorted(ecs)}
    metadata = dict(canonical_id=rid, generic_derived=True, generic_parent=False,
                    generic_parents=sorted(parents), annotation_only=True,
                    intake_status="structure_derived_only", cross_references=refs,
                    representative_legacy_id=alias, original_ids=[alias], original_names=[name],
                    source_databases=["AGD_generic"], source_members={
                        alias: dict(original_name=name, cross_references=refs)})
    count = len({role for mid, role, q in terms})
    part = "metabolic" if count == 1 else "transport"
    db.execute("INSERT INTO reaction VALUES (?,?,?,?,0,0,?)",
               (rid, name, part, count, json.dumps(metadata, sort_keys=True)))
    db.executemany("INSERT INTO reaction_term VALUES (?,?,?,?,?)",
                   ((rid, i, m, r, str(q)) for i, (m, r, q) in enumerate(terms)))
    db.execute("INSERT INTO reaction_alias VALUES (?,?,?,'1',1)", (alias, rid, name))
    db.executemany("INSERT INTO reaction_accession VALUES ('ec',?,?,?)",
                   ((ec, rid, alias) for ec in sorted(ecs)))
    for parent in sorted(parents):
        db.execute("INSERT INTO source_reaction VALUES ('agd_generic',?,?,?,'structure_derivation')",
                   (parent, rid, alias))
        db.executemany("INSERT INTO reaction_ec_evidence VALUES (?,?,'generic_inherited',?)",
                       ((rid, ec, parent) for ec in sorted(parents[parent])))


def _materialize(db, stage, engine=None):
    engine = engine or Expansion(db, stage)
    db.executescript(_SCHEMA)
    start = int(db.execute("SELECT max(id) FROM reaction").fetchone()[0].split("_")[1])
    generated = dict(getattr(engine, "reserved", {}))
    by_child, links = defaultdict(dict), []
    counts = Counter()
    for parent in _rows(getattr(engine, "parents_path", stage / "trace/missing_reactions.tsv")):
        pid = parent["reaction_id"]
        if "R" in parent["causes"].split("+"):
            db.execute("""UPDATE reaction SET annotations=json_set(annotations,
                       '$.generic_parent',json('true')) WHERE id=?""", (pid,))
        status, detail, accepted = engine.evaluate(parent)
        db.execute("INSERT INTO formula_decision VALUES (?,?,?,?,?,?)",
                   (pid, parent["source_id"], parent["causes"], status,
                    json.dumps(detail, sort_keys=True), len(accepted)))
        counts[status] += 1
        for key, (terms, proof) in accepted.items():
            if key in engine.existing:
                child, = engine.existing[key]
                origin = "existing_equation"
            else:
                if key not in generated:
                    child = f"AGDr_{start + len(generated) + 1:07d}"
                    generated[key] = child
                    engine.terms[child] = terms
                child = generated[key]
                origin = "derived_closed"
            by_child[child][pid] = set(filter(None, parent["ec"].split(";")))
            alignment = _alignment(engine.graphs, terms, engine.terms[child])
            evidence = dict(substitutions=proof, alignment=alignment)
            if hasattr(engine, "proof"):
                evidence.update(engine.proof(pid))
            links.append((pid, child, origin, json.dumps(evidence, sort_keys=True)))
    for child in generated.values():
        parents = by_child[child]
        if not parents:
            if child in getattr(engine, "reserved", {}).values():
                continue
            raise ValueError(f"Lost prior derived equation: {child}")
        _add_child(db, child, engine.terms[child], parents, set.union(*parents.values()))
    db.executemany("INSERT INTO generic_instance VALUES (?,?,?,?)", links)
    db.executemany("INSERT INTO generic_ec VALUES (?,?,?)", (
        (p, c, ec) for p, c, _, _ in links for ec in sorted(by_child[c][p])))
    if counts.total() != len(engine.gaps):
        raise ValueError("Incomplete formula decision coverage")
    return dict(counts)


def _reports(db, stage):
    for filename, sql in {
        "decisions": """SELECT d.*,r.partition,r.name,
           (SELECT group_concat(accession,';') FROM reaction_accession
             WHERE namespace='ec' AND reaction_id=r.id) AS ec
           FROM formula_decision d JOIN reaction r ON r.id=d.reaction_id ORDER BY d.reaction_id""",
        "instances": """SELECT i.parent_id,d.source_id,p.name AS parent_name,i.child_id,i.origin,
           c.partition,group_concat(e.ec,';') AS inherited_ec,i.proof
           FROM generic_instance i JOIN formula_decision d ON d.reaction_id=i.parent_id
           JOIN reaction p ON p.id=i.parent_id JOIN reaction c ON c.id=i.child_id
           LEFT JOIN generic_ec e USING(parent_id,child_id)
           GROUP BY i.parent_id,i.child_id ORDER BY i.parent_id,i.child_id""",
    }.items():
        rows = db.execute(sql)
        with (stage / (filename + ".tsv")).open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow([c[0] for c in rows.description])
            writer.writerows(rows)
    report = {}
    for kind, where in (("all", "1"), ("new", "origin='derived_closed'"),
                        ("reused", "origin='existing_equation'")):
        row = db.execute(f"""SELECT count(DISTINCT parent_id),count(DISTINCT child_id),
             count(DISTINCT CASE WHEN ec IS NOT NULL THEN child_id END),
             count(DISTINCT ec),count(DISTINCT child_id||':'||ec),
             count(DISTINCT CASE WHEN ec IS NOT NULL THEN parent_id END)
             FROM generic_lookup WHERE {where}""").fetchone()
        report[kind] = dict(zip(("parents", "children", "children_with_ec", "distinct_ec",
                                 "ec_child_pairs", "parents_with_ec"), row))
    report["equations_total"] = db.execute("SELECT count(*) FROM reaction").fetchone()[0]
    return report


def publish(original, stage, *, engine_type=None):
    master = stage / "alphagem_master.sqlite"
    if master.exists():
        raise FileExistsError(master)
    shutil.copyfile(original, master)
    with closing(sqlite3.connect(master)) as db:
        db.execute("PRAGMA foreign_keys=ON")
        with db:
            engine = engine_type(db, stage) if engine_type else None
            result = {"outcomes": _materialize(db, stage, engine)}
            if engine:
                result["recovery"] = engine.finalize(db)
        if db.execute("PRAGMA integrity_check").fetchall() != [("ok",)]:
            raise ValueError("Generic release failed integrity_check")
        result["annotation"] = _reports(db, stage)
    result["verification"] = verify(original, master)
    result["cobra"] = export(master, stage / "derived_catalogue")
    return result


def build(root, destination, threads=4):
    root, destination = Path(root).resolve(), Path(destination).resolve()
    if destination.exists():
        raise FileExistsError(destination)
    if threads < 1:
        raise ValueError("Expected a positive thread count")
    original = root / "var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite"
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        provenance = trace(root, stage / "trace")
        receipt = audit_route(root, stage / "route")
        if receipt["affected_parents"] != provenance["affected_reactions"]:
            raise ValueError("Receipt coverage differs from source ledger")
        with closing(sqlite3.connect(original.as_uri() + "?mode=ro", uri=True)) as db:
            forms = inventory(db, stage / "molecules.tsv")
        scan = match_files(stage / "trace/missing_terms.tsv", stage / "molecules.tsv",
                           stage / "cuts.tsv", threads)
        result = publish(original, stage)
        if file_sha256(original) != provenance["input_sha256"][original.name]:
            raise ValueError("AGD changed during build")
        result.update(release="AGD v2.7 + generic R annotation 1", rdkit=rdBase.rdkitVersion,
                      concrete_forms=forms, scan=scan, trace=provenance, route=receipt,
                      output_sha256={p.relative_to(stage).as_posix(): file_sha256(p)
                                     for p in sorted(stage.rglob("*")) if p.is_file()})
        (stage / "summary.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
        stage.rename(destination)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    result = build(args.resource_root, args.output, args.threads)
    print(json.dumps(result["verification"], indent=2))


if __name__ == "__main__":
    main()
