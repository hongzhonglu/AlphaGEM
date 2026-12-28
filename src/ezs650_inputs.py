"""Verify R36 prepared and archived EC route bundles before NC650 scoring."""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path

from .agd_routes import _FIELDS, _SIDES, _fallback
from .ec_specificity import SOURCE_WEIGHTS, content_digest, file_digest
from .function_prescore import THRESHOLD, _EC


_FILES = ("reaction_routes.tsv", "route_sequences.json", "reaction_materials.jsonl")
_ACTIVITY = "activity_evidence.tsv"
_ARCHIVE_ERROR = ("R36 activity evidence is for offline audit only. Re-prepare with --work-dir "
                  "using the original work directory or the archived target/ directory.")
_BLOCKED = {"scope_conflict", "catalytic_scope_conflict", "unverified_ec", "transport",
            "not_ez_ready", "no_specific_equation"}


def _object(fields):
    obj = dict(fields)
    if len(fields) != len(obj):
        raise ValueError("Duplicate key in R36 input")
    return obj


def _json(data):
    return json.loads(data, object_pairs_hook=_object)


def _materials(text):
    materials = {}
    for line in text.splitlines():
        record = _json(line)
        rid, sides = record["reaction_id"], record["sides"]
        if not rid or rid in materials or set(sides) != set(_SIDES):
            raise ValueError(f"Missing or repeated R36 materials: {rid}")
        for side in _SIDES:
            status, detail = sides[side]["status"], sides[side]["detail"]
            ligands, graphs = detail["ligands"], detail["graphs"]
            if (detail["assay_direction"] is not None or not isinstance(ligands, list)
                    or not isinstance(graphs, dict) or not isinstance(detail["missing"], dict)
                    or set(ligands) != graphs.keys() or len(ligands) != len(graphs)
                    or any(not mid.strip() for mid in graphs)
                    or set(ligands).intersection(detail["missing"])
                    or any(not isinstance(s, str) or not s.strip() for s in graphs.values())
                    or status not in {"materials_ready", "missing_structure", "unsupported_ligand",
                                      "no_non_currency"}
                    or (status == "materials_ready") != bool(ligands and not detail["missing"])):
                raise ValueError(f"Invalid R36 side or assay direction: {rid} {side}")
        materials[rid] = sides
    return materials


def _check_routes(routes, sequences, materials, audit):
    calls, origins, strict = {}, {}, {}
    members, wanted = {}, set()
    for row in routes:
        if None in row or None in row.values() or row["direction_source"] != "none":
            raise ValueError("Malformed R36 route or unexpected assay direction")
        gene, ec, rid = row["gene_id"], row["ec"], row["reaction_id"]
        tools, score = row["sources"].split(";"), float(row["score"])
        if (not gene.strip() or not _EC.fullmatch(ec) or len(set(tools)) != len(tools)
                or not set(tools) <= SOURCE_WEIGHTS.keys() or not THRESHOLD <= score <= 0.8
                or score != round(sum(SOURCE_WEIGHTS[t] for t in tools), 10)
                or calls.setdefault((gene, ec), tools) != tools):
            raise ValueError(f"Invalid Gene–EC evidence: {gene} {ec}")
        route, result, member = row["route"], row["result"], row["member_id"]
        key = gene, ec, rid
        if origins.setdefault(key, route) != route or (key, member) in members:
            raise ValueError(f"Repeated or conflicting R36 route: {key}")
        members[key, member] = row["member_flux_id"]
        if result in ("retrieved", "non_strict_structure"):
            wanted.add(rid)
            if rid not in materials or any(row[s] != materials[rid][s]["status"] for s in _SIDES):
                raise ValueError(f"Missing or inconsistent R36 materials: {rid}")
            if result == "retrieved":
                if route != result or member != rid:
                    raise ValueError(f"Invalid strict R36 membership: {key}")
                strict[key] = row["flux_id"]
            elif (route != ("same_ec_child" if member else _fallback(materials[rid]))
                  or member == rid):
                raise ValueError(f"Invalid R36 child or fallback route: {key}")
        elif (result not in _BLOCKED or route != result or member or any(row[s] for s in _SIDES)
              or bool(rid) == (result == "no_specific_equation")):
            raise ValueError(f"Unexpected R36 exclusion: {key}")

    for ((gene, ec, rid), member), flux in members.items():
        if rid and (gene, ec, "") in origins:
            raise ValueError(f"Conflicting R36 missing-equation route for {gene} {ec}")
        if (member and strict.get((gene, ec, member)) != flux) or (not member and flux):
            raise ValueError(f"Missing strict member for {gene} {ec}: {member}")
    if (set(sequences) != {gene for gene, _ in calls} or wanted != materials.keys()
            or any(not isinstance(seq, str) or not seq.strip() for seq in sequences.values())):
        raise ValueError("Missing or orphan R36 sequences or materials")
    if (len(calls) != audit["passed_gene_ec"] or len(routes) != audit["rows"]
            or len(sequences) != audit["genes"] or len(materials) != audit["materials"]
            or dict(Counter(origins.values())) != audit["by_gene_ec_origin"]):
        raise ValueError("R36 route counts disagree with audit")
    return strict


def _check_request(directory, report, sequences, strict):
    request = _json((directory / "ezs_request.json").read_bytes())
    digest = request.pop("request_sha256")
    activity = request["inputs"].get("activity")
    if activity and activity["evidence_sha256"] != file_digest(directory / "activity_evidence.tsv"):
        raise ValueError("R36 activity evidence digest mismatch")
    if (request["schema"] != "agd-ec-handoff-v1" or report["schema"] != "agd-ec-coverage-report-v1"
            or report["threshold"] != THRESHOLD or report["inputs"] != request["inputs"]
            or digest != report["request_sha256"] or digest != content_digest(request)
            or request["inputs"]["mapping_sha256"] != file_digest(directory / "ec_reaction_mapping.tsv")):
        raise ValueError("R36 handoff request or mapping digest mismatch")
    links = defaultdict(list)
    for gene, ec, rid in strict:
        links[gene, rid].append(ec)
    assignments = [dict(gene_id=g, reaction_id=r, ecs=sorted(ecs))
                   for (g, r), ecs in sorted(links.items())]
    if (assignments != request["assignments"] or len(links) != report["gene_reactions"]
            or request["sequences"] != {g: sequences[g] for g, _ in links}
            or set(request["reactions"]) != {r for _, r in links}):
        raise ValueError("R36 route assignments or sequences disagree with strict request")


def reject_activity_file(directory: Path):
    """Reject legacy preparations even if the citation ledger only contains a header."""
    if os.path.lexists(directory / _ACTIVITY):
        raise ValueError(_ARCHIVE_ERROR)


def read_inputs(directory: Path):
    """Read a citation-free handoff for scoring."""
    return _read_inputs(directory, audit_only=False)


def read_audit_inputs(directory: Path):
    """Read historical evidence only for a separate audit of previously scored archives."""
    return _read_inputs(directory, audit_only=True)


def _read_inputs(directory: Path, *, audit_only):
    directory = Path(directory)
    if not audit_only:
        reject_activity_file(directory)
    try:
        coverage = directory / "coverage_report.json"
        standalone = directory / "routes_audit.json"
        if coverage.exists():
            report = _json(coverage.read_bytes())
            if isinstance(report, dict) and "routes" not in report:
                raise ValueError("NC650 needs R36 side materials; prepare again with the R36 index")
            audit = report["routes"]
        else:
            report, audit = None, _json(standalone.read_bytes())
        fields = set(audit["sha256"])
        activity_bound = report is not None and "activity" in report["inputs"]
        if not audit_only and (activity_bound or _ACTIVITY in fields
                               or "activity" in audit.get("handoff_inputs", {})):
            raise ValueError(_ARCHIVE_ERROR)
        if (audit["schema"] != "agd-routes-v1" or fields not in (set(_FILES), {*_FILES, _ACTIVITY})
                or (report is not None and standalone.exists() and audit != _json(standalone.read_bytes()))):
            raise ValueError("Missing or conflicting R36 route audit")
        data = {}
        for name in fields:
            raw = (directory / name).read_bytes()
            if sha256(raw).hexdigest() != audit["sha256"][name]:
                raise ValueError(f"R36 digest mismatch: {name}")
            data[name] = raw.decode("utf-8")
        sequences = _json(data["route_sequences.json"])
        materials = _materials(data["reaction_materials.jsonl"])
        rows = csv.DictReader(StringIO(data["reaction_routes.tsv"], newline=""), delimiter="\t", strict=True)
        if rows.fieldnames != list(_FIELDS):
            raise ValueError("Unexpected R36 route columns")
        routes = list(rows)
        strict = _check_routes(routes, sequences, materials, audit)
        scoped = {(r["gene_id"], r["ec"], r["reaction_id"], r["basis"], r["result"])
                  for r in routes if r["basis"].startswith(("sequence_match:", "reference_transfer:"))}
        if scoped and not audit_only:
            raise ValueError(_ARCHIVE_ERROR)
        if scoped or _ACTIVITY in data:
            if report is not None and not activity_bound:
                raise ValueError("Missing handoff binding for activity evidence")
            entries = csv.DictReader(StringIO(data.get(_ACTIVITY, "")), delimiter="\t")
            if not scoped or scoped != {(r["gene_id"], r["ec"], r["reaction_id"],
                                         r["mode"] + ":" + r["lookup_basis"], r["result"]) for r in entries}:
                raise ValueError("Missing or inconsistent activity evidence")
        if report is not None:
            _check_request(directory, report, sequences, strict)
            audit = dict(audit, request_sha256=report["request_sha256"], handoff_inputs=report["inputs"])
        return routes, sequences, materials, audit
    except (csv.Error, KeyError, AttributeError, TypeError) as exc:
        raise ValueError(f"Malformed R36 handoff: {exc}") from exc
