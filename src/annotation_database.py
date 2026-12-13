"""Auditable, read-only runtime annotation catalogue backed by SQLite.

The catalogue preserves every runtime pool record. Eligibility is a separate
gate, derived from the audited_pool source in audit2 and checked against the
runtime JSON. EC/Rhea cross references nominate candidates; they do not prove
enzyme specificity or chemical equivalence to a previously inserted reaction.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import sqlite3
import tempfile


SCHEMA_VERSION = 1
RULE_VERSION = "annotation-database-v1-audit2-specific-balanced"
SCHEMA = """
CREATE TABLE metadata(key TEXT PRIMARY KEY, value TEXT NOT NULL);
CREATE TABLE metabolites(metabolite_id TEXT PRIMARY KEY, record_json TEXT NOT NULL);
CREATE TABLE reactions(
    pool_reaction_id TEXT PRIMARY KEY, record_json TEXT NOT NULL,
    eligible INTEGER NOT NULL CHECK(eligible IN (0,1)),
    specificity TEXT NOT NULL, classification_status TEXT NOT NULL,
    audit_json TEXT NOT NULL
);
CREATE TABLE participants(
    pool_reaction_id TEXT NOT NULL REFERENCES reactions(pool_reaction_id),
    metabolite_id TEXT NOT NULL REFERENCES metabolites(metabolite_id),
    coefficient REAL NOT NULL,
    PRIMARY KEY(pool_reaction_id,metabolite_id)
);
CREATE TABLE ec_index(
    ec TEXT NOT NULL, pool_reaction_id TEXT NOT NULL REFERENCES reactions(pool_reaction_id),
    evidence TEXT NOT NULL, PRIMARY KEY(ec,pool_reaction_id)
);
CREATE TABLE rhea_index(
    rhea_master_id TEXT NOT NULL, pool_reaction_id TEXT NOT NULL REFERENCES reactions(pool_reaction_id),
    evidence TEXT NOT NULL, PRIMARY KEY(rhea_master_id,pool_reaction_id)
);
CREATE TABLE rhea_aliases(rhea_id TEXT PRIMARY KEY, master_id TEXT NOT NULL);
CREATE TABLE hierarchy(name TEXT PRIMARY KEY, record_json TEXT NOT NULL);
CREATE INDEX eligible_reactions ON reactions(eligible,pool_reaction_id);
"""


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _values(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _rhea_id(value):
    value = str(value).strip().rstrip("/").rsplit("/", 1)[-1]
    value = re.sub(r"^RHEA:", "", value, flags=re.IGNORECASE)
    return value if value.isdigit() else ""


def _ec_id(value):
    return re.sub(r"^EC[: ]*", "", str(value).strip(), flags=re.IGNORECASE)


def _smiles(metabolite):
    annotation = metabolite.get("annotation", {})
    values = sorted({
        str(value).strip()
        for key in ("smiles", "SMILES", "canonical_smiles", "isomeric_smiles")
        for value in _values(annotation.get(key))
        if value is not None and str(value).strip()
    })
    # Conflicting representations are not silently resolved, even if they might
    # be chemically equivalent. A structure-aware scorer can examine aliases.
    status = "missing" if not values else "unique" if len(values) == 1 else "ambiguous"
    return {"smiles": values[0] if len(values) == 1 else None,
            "smiles_aliases": values, "smiles_status": status,
            "smiles_missing": not values, "smiles_ambiguous": len(values) > 1}


def _read_only(path):
    connection = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
    connection.row_factory = sqlite3.Row
    connection.execute("PRAGMA query_only=ON")
    return connection


class AnnotationDatabase:
    """Lazy read-only access; create a separate instance per thread."""

    def __init__(self, path):
        self.path = Path(path).resolve()
        self.connection = _read_only(self.path)
        version = self.connection.execute("PRAGMA user_version").fetchone()[0]
        if version != SCHEMA_VERSION:
            self.close()
            raise ValueError(f"Unsupported annotation database schema: {version}")

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def close(self):
        self.connection.close()

    def metadata(self):
        return {row[0]: json.loads(row[1]) for row in self.connection.execute("SELECT * FROM metadata")}

    def audit(self, pool_reaction_id):
        row = self.connection.execute(
            "SELECT audit_json FROM reactions WHERE pool_reaction_id=?", (pool_reaction_id,)
        ).fetchone()
        if row is None:
            raise KeyError(pool_reaction_id)
        return json.loads(row[0])

    def iter_audit(self, eligible=None):
        sql = "SELECT audit_json FROM reactions"
        args = ()
        if eligible is not None:
            sql += " WHERE eligible=?"
            args = (int(bool(eligible)),)
        cursor = self.connection.execute(sql + " ORDER BY pool_reaction_id", args)
        try:
            for row in cursor:
                yield json.loads(row[0])
        finally:
            cursor.close()

    def _candidate(self, pool_reaction_id):
        audit = self.audit(pool_reaction_id)
        reaction = json.loads(self.connection.execute(
            "SELECT record_json FROM reactions WHERE pool_reaction_id=?", (pool_reaction_id,)
        ).fetchone()[0])
        sides = {"substrates": [], "products": []}
        for row in self.connection.execute(
            "SELECT p.metabolite_id,p.coefficient,m.record_json FROM participants p "
            "JOIN metabolites m USING(metabolite_id) WHERE p.pool_reaction_id=? ORDER BY p.metabolite_id",
            (pool_reaction_id,),
        ):
            metabolite = json.loads(row[2])
            participant = {"metabolite_id": row[0], "coefficient": row[1], **_smiles(metabolite)}
            sides["substrates" if row[1] < 0 else "products"].append(participant)
        return {
            **audit, **sides,
            "rhea_master_ids": [row[0] for row in self.connection.execute(
                "SELECT rhea_master_id FROM rhea_index WHERE pool_reaction_id=? ORDER BY rhea_master_id",
                (pool_reaction_id,),
            )],
            "source_bounds": {"lower": reaction["lower_bound"], "upper": reaction["upper_bound"]},
            "substrate_convention": "all_negative_source_stoichiometry_no_target_selection",
            "reverse_direction_possible": reaction["lower_bound"] < 0,
            "rhea_mapping_evidence": "source_xref_not_chemical_equivalence",
        }

    def candidates_for_ec(self, ec):
        """Exact EC lookup only; incomplete ECs are not expanded into descendants."""
        rows = self.connection.execute(
            "SELECT e.pool_reaction_id FROM ec_index e JOIN reactions r USING(pool_reaction_id) "
            "WHERE e.ec=? AND r.eligible=1 ORDER BY e.pool_reaction_id", (_ec_id(ec),)
        ).fetchall()
        return [self._candidate(row[0]) for row in rows]

    def resolve_rhea(self, rhea):
        """Return eligible source-xref candidates, never accepted-mapping aliases."""
        identifier = _rhea_id(rhea)
        master = self.connection.execute(
            "SELECT master_id FROM rhea_aliases WHERE rhea_id=?", (identifier,)
        ).fetchone()
        identifier = master[0] if master else identifier
        return [row[0] for row in self.connection.execute(
            "SELECT x.pool_reaction_id FROM rhea_index x JOIN reactions r USING(pool_reaction_id) "
            "WHERE x.rhea_master_id=? AND r.eligible=1 ORDER BY x.pool_reaction_id", (identifier,)
        )]

    def get_reaction(self, pool_id, require_eligible=True):
        """Build a detached COBRA reaction, preserving source metabolites/bounds."""
        row = self.connection.execute(
            "SELECT record_json,eligible FROM reactions WHERE pool_reaction_id=?", (pool_id,)
        ).fetchone()
        if row is None:
            raise KeyError(pool_id)
        if require_eligible and not row[1]:
            raise ValueError(f"Reaction {pool_id} is not eligible: {self.audit(pool_id)['exclusion_reasons']}")
        from cobra import Metabolite, Reaction

        data = json.loads(row[0])
        reaction = Reaction(data["id"], name=data.get("name", ""),
                            lower_bound=data["lower_bound"], upper_bound=data["upper_bound"])
        reaction.annotation = data.get("annotation", {})
        reaction.notes = data.get("notes", {})
        reaction.gene_reaction_rule = data.get("gene_reaction_rule", "")
        metabolites = {}
        for entry in self.connection.execute(
            "SELECT p.coefficient,m.record_json FROM participants p JOIN metabolites m USING(metabolite_id) "
            "WHERE p.pool_reaction_id=? ORDER BY p.metabolite_id", (pool_id,),
        ):
            item = json.loads(entry[1])
            metabolite = Metabolite(item["id"], name=item.get("name", ""),
                                    formula=item.get("formula"), charge=item.get("charge"),
                                    compartment=item.get("compartment"))
            metabolite.annotation = item.get("annotation", {})
            metabolite.notes = item.get("notes", {})
            metabolites[metabolite] = entry[0]
        reaction.add_metabolites(metabolites)
        return reaction


def _audit_runtime_record(reaction, metabolites, source, source_participants, metabolite_audit):
    """Audit2 chemical checks apply only if JSON still matches the audited input."""
    reasons = []
    if source is None:
        return {"pool_reaction_id": reaction["id"], "eligible": False,
                "specificity": "unresolved", "classification_status": "missing_audit2_record",
                "exclusion_reasons": ["missing_audit2_record"]}
    specificity = source["specificity_class"]
    status = source["classification_status"]
    if specificity != "specific":
        reasons.append(f"specificity_{specificity}")
    if status not in {"verified_hierarchy", "candidate_explicit_composition"}:
        reasons.append(f"classification_{status}")
    if source["reaction_class"] in {"boundary", "biomass", "empty"}:
        reasons.append(f"reaction_class_{source['reaction_class']}")
    for field, accepted in (("balance_status", "balanced"), ("charge_status", "balanced"),
                            ("coefficient_status", "numeric_positive")):
        if source[field] != accepted:
            reasons.append(f"audit2_{field}_{source[field]}")
    actual = reaction.get("metabolites", {})
    try:
        numeric = {key: Fraction(str(value)) for key, value in actual.items()}
    except (ValueError, ZeroDivisionError):
        numeric = {}
        reasons.append("runtime_invalid_stoichiometry")
    if numeric != source_participants:
        reasons.append("runtime_stoichiometry_differs_from_audit2")
    if not numeric or not any(value < 0 for value in numeric.values()) or not any(value > 0 for value in numeric.values()):
        reasons.append("runtime_boundary_or_empty")
    if any(value == 0 for value in numeric.values()):
        reasons.append("runtime_zero_coefficient")
    for key in actual:
        runtime = metabolites.get(key)
        audited = metabolite_audit.get(key)
        if runtime is None or audited is None:
            reasons.append("missing_metabolite_audit")
            continue
        if audited["formula_status"] != "simple" or audited["charge_status"] != "known":
            reasons.append("incomplete_formula_or_charge")
        if str(runtime.get("formula", "")) != audited["formula"] or runtime.get("charge") != audited["charge"]:
            reasons.append("runtime_formula_or_charge_differs_from_audit2")
        if runtime.get("compartment", "") != audited["compartment"]:
            reasons.append("runtime_compartment_differs_from_audit2")
    for key in ("lower_bound", "upper_bound"):
        value = reaction.get(key)
        if not isinstance(value, (int, float)) or not math.isfinite(value):
            reasons.append("runtime_invalid_bounds")
        elif value != source[key]:
            reasons.append("runtime_bounds_differ_from_audit2")
    if "runtime_invalid_bounds" not in reasons and reaction["lower_bound"] > reaction["upper_bound"]:
        reasons.append("runtime_invalid_bounds")
    substrate_structures = [_smiles(metabolites.get(key, {})) for key, coefficient in numeric.items() if coefficient < 0]
    return {
        "pool_reaction_id": reaction["id"], "eligible": not reasons,
        "specificity": specificity, "classification_status": status,
        "reaction_class": source["reaction_class"], "canonical_id": source["canonical_id"],
        "balance_status": source["balance_status"], "charge_status": source["charge_status"],
        "exclusion_reasons": sorted(set(reasons)),
        "substrate_smiles_complete": bool(substrate_structures) and all(x["smiles_status"] == "unique" for x in substrate_structures),
        "specificity_is_sequence_validated": False,
    }


def build_annotation_database(resource_dir, release, out):
    """Create an isolated catalogue without changing the production pool."""
    resource_dir, release, out = Path(resource_dir), Path(release), Path(out)
    paths = {
        "runtime_pool": resource_dir / "models/standard_reaction_pool.json",
        "ec_mapping": resource_dir / "mappings/ec_to_reactions.json",
        "generic_hierarchy": resource_dir / "annotation/generic_specific_hierarchy.json",
        "source_database": release / "reactions.sqlite",
        "canonical_database": release / "canonical.sqlite",
        "builder": Path(__file__),
    }
    fingerprints = {name: {"sha256": _sha256(path), "bytes": path.stat().st_size}
                    for name, path in paths.items()}
    if out.exists():
        with AnnotationDatabase(out) as existing:
            metadata = existing.metadata()
            if metadata.get("input_fingerprints") != fingerprints:
                raise FileExistsError(f"Refusing to overwrite an existing catalogue with different inputs: {out}")
            if existing.connection.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
                raise ValueError(f"Existing catalogue failed integrity_check: {out}")
            audit_path = out.parent / "audit.json"
            if not audit_path.exists() or json.loads(audit_path.read_text())["database_sha256"] != _sha256(out):
                raise ValueError("Existing database audit manifest is missing or mismatched")
            return json.loads(audit_path.read_text())
    model = json.loads(paths["runtime_pool"].read_text())
    ec_map = json.loads(paths["ec_mapping"].read_text())
    hierarchy = json.loads(paths["generic_hierarchy"].read_text())
    metabolites = {item["id"]: item for item in model["metabolites"]}
    reactions = {item["id"]: item for item in model["reactions"]}
    if len(metabolites) != len(model["metabolites"]) or len(reactions) != len(model["reactions"]):
        raise ValueError("Duplicate runtime source IDs")
    canonical = _read_only(paths["canonical_database"])
    try:
        canonical.execute("ATTACH DATABASE ? AS source_db", (paths["source_database"].resolve().as_uri() + "?mode=ro",))
        if canonical.execute("PRAGMA user_version").fetchone()[0] != 2:
            raise ValueError("The annotation catalogue requires audit2 canonical schema v2")
        source_rows = {row["source_id"]: dict(row) for row in canonical.execute(
            "SELECT e.id,e.source_id,e.lower_bound,e.upper_bound,s.canonical_id,s.specificity_class,"
            "s.classification_status,q.reaction_class,q.coefficient_status,q.balance_status,q.charge_status "
            "FROM source_db.entities e JOIN reaction_specificity s ON s.entity_id=e.id "
            "JOIN reaction_quality q ON q.entity_id=e.id WHERE e.source='audited_pool' AND e.entity_type='reaction'"
        )}
        if set(source_rows) != set(reactions):
            raise ValueError("Runtime pool ID coverage differs from the audit2 audited_pool source")
        metabolite_audit = {row["source_id"]: dict(row) for row in canonical.execute(
            "SELECT e.source_id,e.formula,e.charge,e.compartment,q.formula_status,q.charge_status "
            "FROM source_db.entities e JOIN metabolite_quality q ON q.entity_id=e.id "
            "WHERE e.source='audited_pool' AND e.entity_type='metabolite'"
        )}
        participants = defaultdict(dict)
        for row in canonical.execute(
            "SELECT e.source_id,m.source_id,p.side,p.coefficient FROM source_db.entities e "
            "JOIN source_db.participants p ON p.reaction_id=e.id JOIN source_db.entities m ON m.id=p.metabolite_id "
            "WHERE e.source='audited_pool' AND e.entity_type='reaction' ORDER BY e.id,p.ordinal"
        ):
            sign = -1 if row[2] == "left" else 1
            participants[row[0]][row[1]] = participants[row[0]].get(row[1], Fraction(0)) + sign * Fraction(row[3])
        aliases = {}
        for row in canonical.execute(
            "SELECT subject,object FROM source_db.rdf_edges WHERE predicate IN (?,?)",
            ("http://rdf.rhea-db.org/directionalReaction", "http://rdf.rhea-db.org/bidirectionalReaction"),
        ):
            master, alias = _rhea_id(row[0]), _rhea_id(row[1])
            if master and alias:
                if alias in aliases and aliases[alias] != master:
                    raise ValueError(f"Conflicting Rhea master alias: {alias}")
                aliases[master], aliases[alias] = master, master
    finally:
        canonical.close()
    out.parent.mkdir(parents=True, exist_ok=True)
    temp_handle = tempfile.NamedTemporaryFile(prefix="annotation-build-", suffix=".sqlite", dir=out.parent, delete=False)
    temp_path = Path(temp_handle.name)
    temp_handle.close()
    database = sqlite3.connect(temp_path)
    database.execute("PRAGMA foreign_keys=ON")
    specificity_counts, status_counts, exclusions = Counter(), Counter(), Counter()
    eligible_ids, smiles_ready_ids = set(), set()
    ec_pairs, dangling_ec = {}, []
    try:
        database.executescript(SCHEMA)
        database.execute(f"PRAGMA user_version={SCHEMA_VERSION}")
        database.executemany("INSERT INTO metadata VALUES(?,?)", [
            ("rule_version", _json(RULE_VERSION)), ("input_fingerprints", _json(fingerprints)),
            ("input_paths", _json({key: str(path.resolve()) for key, path in paths.items()})),
            ("mapping_semantics", _json("EC/Rhea source assertions nominate candidates; no accepted mappings are imported")),
        ])
        database.executemany("INSERT INTO metabolites VALUES(?,?)", ((key, _json(value)) for key, value in sorted(metabolites.items())))
        database.executemany("INSERT INTO rhea_aliases VALUES(?,?)", sorted(aliases.items()))
        database.execute("INSERT INTO hierarchy VALUES(?,?)", ("generic_specific_hierarchy", _json(hierarchy)))
        for pool_id, reaction in sorted(reactions.items()):
            audit = _audit_runtime_record(reaction, metabolites, source_rows.get(pool_id), participants[pool_id], metabolite_audit)
            specificity_counts[audit["specificity"]] += 1
            status_counts[audit["classification_status"]] += 1
            exclusions.update(audit["exclusion_reasons"])
            if audit["eligible"]:
                eligible_ids.add(pool_id)
                if audit["substrate_smiles_complete"]:
                    smiles_ready_ids.add(pool_id)
            database.execute("INSERT INTO reactions VALUES(?,?,?,?,?,?)", (
                pool_id, _json(reaction), int(audit["eligible"]), audit["specificity"], audit["classification_status"], _json(audit),
            ))
            database.executemany("INSERT INTO participants VALUES(?,?,?)", (
                (pool_id, key, value) for key, value in sorted(reaction["metabolites"].items())
            ))
            for raw in _values(reaction.get("annotation", {}).get("rhea")):
                identifier = _rhea_id(raw)
                if identifier:
                    database.execute("INSERT OR IGNORE INTO rhea_index VALUES(?,?,?)", (
                        aliases.get(identifier, identifier), pool_id, "runtime_json_rhea_xref_rdf_master_normalized",
                    ))
            for raw in _values(reaction.get("annotation", {}).get("ec-code")):
                ec_pairs[(_ec_id(raw), pool_id)] = {"runtime_json_ec_annotation"}
        for ec, pool_ids in sorted(ec_map.items()):
            for pool_id in pool_ids:
                if pool_id not in reactions:
                    dangling_ec.append({"ec": ec, "pool_reaction_id": pool_id})
                else:
                    ec_pairs.setdefault((_ec_id(ec), pool_id), set()).add("ec_to_reactions_json")
        database.executemany("INSERT INTO ec_index VALUES(?,?,?)", (
            (ec, pool_id, _json(sorted(evidence))) for (ec, pool_id), evidence in sorted(ec_pairs.items())
        ))
        summary = {
            "schema_version": SCHEMA_VERSION, "rule_version": RULE_VERSION,
            "reaction_count": len(reactions), "metabolite_count": len(metabolites),
            "eligible_reaction_count": len(eligible_ids), "excluded_reaction_count": len(reactions) - len(eligible_ids),
            "eligible_with_complete_substrate_smiles": len(smiles_ready_ids),
            "eligible_ec_indexed_reaction_count": len({pool_id for _, pool_id in ec_pairs if pool_id in eligible_ids}),
            "specificity_counts": dict(specificity_counts), "classification_status_counts": dict(status_counts),
            "exclusion_reason_counts": dict(exclusions), "dangling_ec_mappings": dangling_ec,
            "all_runtime_records_preserved": True,
            "candidate_meaning": "chemical specificity eligibility only, not sequence-substrate specificity validation",
            "substrate_policy": "all negative source coefficients retained; no cofactor removal or largest-molecule heuristic",
            "rhea_resolution_policy": "RDF master-normalized runtime source xrefs only; no accepted-mapping shortcuts",
            "input_fingerprints": fingerprints,
        }
        database.execute("INSERT INTO metadata VALUES(?,?)", ("summary", _json(summary)))
        database.commit()
        if database.execute("PRAGMA integrity_check").fetchone()[0] != "ok" or database.execute("PRAGMA foreign_key_check").fetchall():
            raise ValueError("Built annotation database failed SQLite integrity checks")
        database.execute("ANALYZE")
        database.commit()
    finally:
        database.close()
    # Exclusive destination creation protects pre-existing releases, including a
    # catalogue created by another process while this one was building.
    with out.open("xb") as destination, temp_path.open("rb") as source_handle:
        for block in iter(lambda: source_handle.read(1024 * 1024), b""):
            destination.write(block)
    temp_path.unlink()
    summary["database_sha256"] = _sha256(out)
    with (out.parent / "audit.json").open("x") as handle:
        json.dump(summary, handle, ensure_ascii=False, sort_keys=True, indent=2)
        handle.write("\n")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    build = subparsers.add_parser("build")
    build.add_argument("--resource-dir", required=True, type=Path)
    build.add_argument("--release", required=True, type=Path)
    build.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(build_annotation_database(args.resource_dir, args.release, args.out), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
