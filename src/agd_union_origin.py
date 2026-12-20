"""Recover direct R5 accession registrations, separately from R6 chemical matches.

Neither a cross-reference nor a prior target licenses EC transfer. In particular
do not chase R6 references transitively, use family membership as identity, or
interpret the modified universal-GEM reference model as the BiGG publisher.
"""
from collections import Counter, defaultdict
import json
import sqlite3


_NAMES = {
    "mnx": "MNX", "metanetx": "MNX", "metanetx.reaction": "MNX",
    "rhea": "Rhea", "seed": "ModelSEED", "modelseed": "ModelSEED",
    "seed.reaction": "ModelSEED", "bigg": "BiGG", "bigg.reaction": "BiGG",
    "vmh": "VMH", "vmh.reaction": "VMH", "sabiork": "SABIO-RK", "sabio-rk": "SABIO-RK",
    "sabiork.reaction": "SABIO-RK", "kegg": "KEGG", "kegg.reaction": "KEGG",
    "metacyc": "MetaCyc", "metacyc.reaction": "MetaCyc",
}
_PREFIX = {
    "Rhea": ("RHEA:",), "VMH": ("vmhreaction:", "vmhR:"), "BiGG": ("biggR:",),
    "MetaCyc": ("METACYC:", "META:"),
}
_TABLE = """
CREATE TABLE annotation_origin(
    source TEXT NOT NULL, accession TEXT NOT NULL, prior_id TEXT NOT NULL REFERENCES reaction(id),
    basis TEXT NOT NULL CHECK(json_valid(basis)),
    PRIMARY KEY(source,accession,prior_id),
    FOREIGN KEY(source,accession) REFERENCES annotation_source(source,accession)
) WITHOUT ROWID
"""


def _key(source, raw, members, aliases):
    """Prefer an exact native identifier, including names starting with R_."""
    accession = str(raw)
    for prefix in _PREFIX.get(source, ()):
        if accession.startswith(prefix):
            accession = accession[len(prefix):]
            break
    if source == "Rhea":
        accession = aliases.get(accession, accession)
    if source in ("VMH", "BiGG") and accession not in members:
        accession = accession.removeprefix("R_")
    return accession if accession in members else None


def _historical(db):
    for table, fields in (
        ("reaction_accession", "namespace,accession"),
        ("source_reaction", "source,source_id"),
    ):
        for namespace, accession, rid in db.execute(f"SELECT {fields},reaction_id FROM {table}"):
            yield namespace, accession, rid, table
    for accession, rid in db.execute("""
        SELECT source_id,reaction_id FROM modelseed_annotation_intake WHERE reaction_id IS NOT NULL
    """):
        yield "ModelSEED", accession, rid, "modelseed_annotation_intake"
    for rid, raw in db.execute("SELECT id,annotations FROM reaction"):
        data = json.loads(raw)
        for record in data.get("source_records", []):
            yield record["database"], record["accession"], rid, "source_records"
        for namespace, ids in data.get("cross_references", {}).items():
            if namespace not in _NAMES:
                continue
            for accession in ids:
                yield namespace, accession, rid, "cross_references"


def build_origins(db: sqlite3.Connection) -> dict:
    """Store registrations for this source roster without changing any source decision."""
    roster, evidence, directions = defaultdict(dict), defaultdict(set), {}
    imported = set()
    for source, accession, decision, target, prior, aliases in db.execute("""
        SELECT source,accession,decision,equation_id,json_extract(packet,'$.prior_targets'),
               json_extract(packet,'$.direction_aliases') FROM annotation_source
    """):
        roster[source][accession] = (decision, target)
        if decision == "new_closed":
            imported.add(target)
        if prior:
            targets = json.loads(prior)
            if not isinstance(targets, list):
                raise ValueError("Expected a list of prior AGD IDs")
            for rid in targets:
                evidence[source, accession, rid].add("prior_targets")
        if source == "Rhea":
            ids = json.loads(aliases)
            if (not ids or ids[0] != accession or len(set(ids)) != len(ids)
                    or any(i in directions for i in ids)):
                raise ValueError("Inconsistent Rhea alias roster: " + accession)
            directions.update(dict.fromkeys(ids, accession))
    if not roster:
        raise ValueError("Cannot index an empty annotation roster")
    for namespace, raw_id, rid, basis in _historical(db):
        source = _NAMES.get(namespace.casefold())
        if source in roster:
            key = _key(source, raw_id, roster[source], directions)
            if key is not None:
                evidence[source, key, rid].add(basis)
    prior_ids = {rid for rid, in db.execute("SELECT id FROM reaction")}
    aliases = dict(db.execute("SELECT old_id,equation_id FROM annotation_alias"))
    by_source, registered = defaultdict(set), defaultdict(set)
    for source, accession, rid in evidence:
        if rid not in prior_ids:
            raise ValueError("Unknown prior target: " + str(rid))
        by_source[source].add(rid)
        registered[source, accession].add(rid)
    stats, owners = {}, defaultdict(set)
    for source, records in sorted(roster.items()):
        counts = Counter()
        for key, (decision, target) in records.items():
            prior = registered.get((source, key), set())
            same = bool(target) and any(aliases.get(r) == target for r in prior)
            counts["registered"] += bool(prior)
            counts["links"] += len(prior)
            counts["multiple_prior_ids"] += len(prior) > 1
            counts["matched_same_prior"] += same
            counts["matched_different_prior"] += bool(prior and target and not same)
            counts["registered_without_match"] += bool(prior) and not target
            counts["new_with_prior"] += decision == "new_closed" and bool(prior)
            counts["new_without_prior"] += decision == "new_closed" and not prior
            counts["links_to_imported"] += target in imported
            if target in imported:
                owners[target].add(source)
        stats[source] = dict(records=len(records), prior_ids=len(by_source[source]), **counts)
    db.execute(_TABLE)
    db.executemany("INSERT INTO annotation_origin VALUES(?,?,?,?)", (
        (*key, json.dumps(sorted(labels), separators=(",", ":")))
        for key, labels in sorted(evidence.items())
    ))
    db.execute("CREATE INDEX annotation_origin_prior ON annotation_origin(prior_id)")
    return dict(sources=stats, links=len(evidence), registered=len(registered),
                prior_ids=len(set().union(*by_source.values())),
                imported=len(imported), imported_multiple_sources=sum(len(v) > 1 for v in owners.values()))
