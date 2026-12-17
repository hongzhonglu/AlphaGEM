"""Reconcile the *existing* local evidence priorities of frozen ModelSEED parents.

These receipts identify a source and a search channel only. They are neither
predictions for new substitutions nor evidence that a derived reaction occurs.
"""

from collections import Counter
from contextlib import closing
import csv
import json
from pathlib import Path
import sqlite3

from .plmsearch_pipeline import file_sha256


_MANIFEST = "d53f3d42cd7308580c8af36ef6df4dd934095364cac7a50a85407d8f5f015903"


def _readonly(path):
    return closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True))


def _sources(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def audit_route(root: Path, out: Path, *, all_intake=False) -> dict:
    """Verify the two disjoint runs against their manifests and every source equation."""
    root = Path(root).resolve()
    base = root / "var/reaction-integration/full"
    agd = base / "alphagem-agd-id-v2.7"
    release = base / "curation-v76-release"
    census = base / "v75-full-register"
    inputs = {}

    def checked(path, expected):
        if file_sha256(path) != expected:
            raise ValueError(f"Changed ModelSEED receipt input: {path}")
        inputs[path.relative_to(root).as_posix()] = expected
        return path

    manifest = json.loads(checked(agd / "summary.json", _MANIFEST).read_text())
    master = checked(agd / "alphagem_master.sqlite", manifest["output_sha256"]["alphagem_master.sqlite"])
    pins = manifest["integration_input_sha256"]
    path = release / "summary.json"
    frozen = json.loads(checked(path, pins[path.relative_to(root).as_posix()]).read_text())
    path = base / "modelseed-v11-full-source-inventory/all_56006_modelseed_source_reactions.txt"
    inventory = checked(path, pins[path.relative_to(root).as_posix()])
    equations = {r["source_id"]: r["source_equation"] for r in _sources(inventory)}
    path = base / "identity-first-full/qwen8b_evidence_review.json"
    review = json.loads(checked(path, manifest["intake_input_sha256"][path.relative_to(root).as_posix()]).read_text())

    def archive(name):
        key = "ModelSEED_full_model/" + name
        return checked(release / key, frozen["output_sha256"][key])

    def run_file(name):
        path = census / name
        return checked(path, frozen["input_sha256"][path.relative_to(root).as_posix()])

    # The v45 export includes old queue rows. Only its supplement belongs to
    # the archived model.json; the other rows have newer v75 raw predictions.
    v45 = json.loads(archive("model.json").read_text())
    v75 = json.loads(run_file("model.json").read_text())
    routes = {
        r["source_id"]: ("v45_supplement", v45["signature"], r["local_model_priority"], r["prompt_sha256"])
        for r in _sources(archive("ModelSEED_56006_全源判定与小模型路由.txt"))
        if r["stage"] != "historical_queue"
    }
    if len(routes) != v45["source_count"] or v45["weights"] != v75["weights"]:
        raise ValueError("Wrong supplemental receipt set or model weights")
    with _readonly(run_file("inference.sqlite")) as db, _readonly(run_file("dossiers.sqlite")) as packets:
        (run, weights), = db.execute("SELECT signature, model_json FROM model_run")
        if run != v75["signature"] or json.loads(weights) != v75["weights"]:
            raise ValueError("Wrong census model run")
        predictions = db.execute("SELECT source_id, preferred, prompt_sha256 FROM prediction ORDER BY source_id")
        dossiers = packets.execute("SELECT source_id, source_equation FROM dossier ORDER BY source_id")
        for (sid, channel, prompt), (source, equation) in zip(predictions, dossiers, strict=True):
            if sid != source or sid in routes or equations[sid] != equation:
                raise ValueError(f"Overlapping or mismatched historical source: {sid}")
            routes[sid] = ("v75_census", run, channel, prompt)
    if routes.keys() != equations.keys() or len(routes) != v45["source_count"] + v75["source_count"]:
        raise ValueError("Incomplete ModelSEED route coverage")

    rows = []
    with _readonly(master) as db:
        expected = {rid for rid, in db.execute("""
            SELECT DISTINCT reaction_id FROM reaction_term t JOIN metabolite m ON m.id=t.metabolite_id
            WHERE m.formula IS NULL OR m.formula=''
        """)}
        if all_intake:
            expected = {rid for rid, in db.execute("""
                SELECT id FROM reaction WHERE json_extract(annotations,'$.annotation_only')=1
                    OR json_extract(annotations,'$.intake_status')='balanced_annotation_candidate'
            """)}
        for sid, rid, raw in db.execute("""
            SELECT source_id, reaction_id, details FROM modelseed_annotation_intake
            WHERE (outcome='new_independent_annotation_only' AND
                   (? OR json_array_length(details,'$.missing_composition') > 0))
               OR (? AND outcome='new_independent_balanced') ORDER BY reaction_id
        """, (all_intake, all_intake)):
            record = json.loads(raw)
            origin, signature, channel, prompt = routes[sid]
            previous = None
            if origin == "v75_census":
                previous = {"channel": channel, "prompt_sha256": prompt, "run": signature}
            extra = review["source_outputs"].get(sid)
            evidence = {"route": extra, "run": review["run_id"]} if extra else None
            if (record["source_equation"] != equations[sid] or record["target"] != rid
                    or record.get("previous_census_model_route") != previous
                    or record.get("previous_local_8b_route") != evidence):
                raise ValueError(f"AGD parent does not match its frozen source receipt: {sid}")
            rows.append((rid, sid, origin, signature, channel, prompt, extra or ""))
    if len(rows) != len(expected) or {row[0] for row in rows} != expected:
        raise ValueError("Missing or duplicate parent receipt")

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    ledger = out / "source_routes.tsv"
    with ledger.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("reaction_id", "source_id", "archive", "run", "channel", "prompt_sha256", "additional_8b_route"))
        writer.writerows(rows)
    result = {
        "scope": "historical source search priorities only", "new_model_calls": 0,
        "source_inventory": len(routes), "affected_parents": len(rows),
        "reused": dict(Counter(row[2] for row in rows)), "weights": v75["weights"],
        "additional_8b": sum(bool(row[-1]) for row in rows), "additional_8b_run": review["run_id"],
        "additional_8b_weights": review["model_sha256"], "input_sha256": inputs,
        "ledger_sha256": file_sha256(ledger),
    }
    (out / "summary.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return result
