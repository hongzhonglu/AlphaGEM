"""Trace every AGD v2.7 NULL formula back to the frozen ModelSEED source slots.

A source formula containing R is evidence of a generic placeholder, not of a
particular structure or even of the number of attachment sites in its SMILES.
Use the source selected for each reaction, never a union of compound aliases.
"""

from collections import Counter, defaultdict
from contextlib import closing
import csv
from fractions import Fraction
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from .plmsearch_pipeline import file_sha256


_AGD_MANIFEST = "d53f3d42cd7308580c8af36ef6df4dd934095364cac7a50a85407d8f5f015903"
_SEED_MANIFEST = "d3afe63ecffbf7ee625e7a1b20b63ad3825919cb4fb020638fa57c98b644e250"
_COMPOUNDS = "ModelSEED_化合物来源映射.txt"
_REACTIONS = "ModelSEED_全量处理台账.txt"
_MASTER = "alphagem_master.sqlite"


def _check(path, digest):
    if file_sha256(path) != digest:
        raise ValueError(f"Frozen input changed: {path}")
    return path


def _rows(path, quoting=csv.QUOTE_MINIMAL):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", quoting=quoting)


def _snapshot(raw, manifest, kind, columns):
    records = {}
    for entry in manifest["files"]:
        if not re.fullmatch(rf"Biochemistry/{kind}_\d+\.tsv", entry["path"]):
            continue
        path = _check(raw / entry["path"], entry["sha256"])
        for row in _rows(path, csv.QUOTE_NONE):
            sid = row["id"]
            if not sid or sid in records:
                raise ValueError(f"Invalid source ID {sid!r} in {path}")
            records[sid] = tuple(row[k] for k in columns)
    return records


def _kind(formula):
    if not formula or formula == "null":
        return "blank"
    # Do not treat a real element (e.g. Ru, Xe) as a placeholder.
    markers = set(re.findall(r"[RX](?![a-z])", formula))
    if len(markers) == 2:
        return "mixed"
    return next(iter(markers), "other")


def _group(kinds):
    return next(iter(kinds)) if len(kinds) == 1 else "mixed"


def _compounds(db, directory, snapshot, missing):
    decisions = {cid: (mid or "", data) for cid, mid, data in db.execute(
        "SELECT source_id, metabolite_id, decision FROM modelseed_compound_intake")}
    sources = {}
    kinds = defaultdict(set)
    for row in _rows(directory / _COMPOUNDS):
        cid, mid, data = row["源化合物"], row["AGD化合物"], row["原值与采用值"]
        if decisions.pop(cid) != (mid, data):
            raise ValueError(f"AGD compound ledger mismatch: {cid}")
        record = json.loads(data)
        name, formula, charge, smiles = snapshot[cid]
        if (formula, charge, smiles) != (record["source_formula"], record["source_charge"],
                                         record["source_smiles"]):
            raise ValueError(f"ModelSEED formula/charge/structure mismatch: {cid}")
        if mid not in missing:
            continue
        if record["adopted_formula"] is not None:
            raise ValueError(f"Formula lost after source projection: {cid}")
        kind = _kind(formula)
        kinds[mid].add(kind)
        sources[cid] = dict(metabolite_id=mid, compound_id=cid, kind=kind,
                            formula="" if kind == "blank" else formula, charge=charge,
                            smiles="" if smiles == "null" else smiles, source_name=name,
                            formula_raw=formula, rule=record["rule"])
    if decisions or kinds.keys() != missing.keys():
        raise ValueError("Incomplete coverage of the AGD compound catalogue")
    return sources, kinds


def _signed_slots(record, terms):
    """Rebuild the source projection by compartment, retaining many-to-one joins."""
    by_slot = defaultdict(list)
    for term in re.split(r";(?=[^;:]+:cpd\d+:\d+:)", record["source_stoichiometry"]):
        coefficient, cid, site, _ = term.split(":", 3)
        role = record["roles"].index(site)
        by_slot[record["compound_links"][cid], role].append((cid, site, coefficient))
    net = {key: sum(Fraction(q) for _, _, q in entries) for key, entries in by_slot.items()}
    # This snapshot has no proton corrections in the missing-formula cohort.
    # Reject a changed projection rather than assigning a compound to another site.
    target = {(mid, role): Fraction(q) for _, mid, role, q in terms}
    if (len(target) != len(terms) or target != {k: q for k, q in net.items() if q}
            or sorted((mid, role, q) for _, mid, role, q in terms) !=
            sorted(tuple(t) for t in record["normalized_terms"])):
        raise ValueError(f"Source-to-AGD signed equation mismatch: {record['target']}")
    return by_slot


def _representatives(db, directory, snapshot, affected):
    ledger = {sid: (outcome, rid or "", data) for sid, outcome, rid, data in db.execute(
        "SELECT source_id, outcome, reaction_id, details FROM modelseed_annotation_intake")}
    if ledger.keys() != snapshot.keys():
        raise ValueError("ModelSEED reaction inventory differs from the AGD ledger")
    seen = set()
    for row in _rows(directory / _REACTIONS):
        sid, rid = row["ModelSEED源ID"], row["AGD目标"]
        outcome, data = row["判定"], row["证据及计量"]
        equation, stoichiometry = snapshot[sid]
        if ledger.pop(sid) != (outcome, rid, data) or row["原始方程"] != equation:
            raise ValueError(f"Source reaction ledger mismatch: {sid}")
        if rid not in affected or outcome != "new_independent_annotation_only":
            continue
        record = json.loads(data)
        if (rid in seen or rid != record["target"] or sid != record["source_group_representative"]
                or record["source_equation"] != equation or record["source_stoichiometry"] != stoichiometry):
            raise ValueError(f"Ambiguous source reaction or equation: {sid}")
        seen.add(rid)
        yield rid, sid, record
    if ledger or seen != affected:
        raise ValueError("Missing reaction source or missing AGD representative")


def _write(out, filename, records):
    with (out / filename).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, delimiter="\t", fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def _trace(db, directory, raw, seed, out):
    missing = dict(db.execute("SELECT id, name FROM metabolite WHERE formula IS NULL"))
    compounds = _snapshot(raw, seed, "compound", ("name", "formula", "charge", "smiles"))
    sources, kinds = _compounds(db, directory, compounds, missing)
    reactions = _snapshot(raw, seed, "reaction", ("equation", "stoichiometry"))
    affected = {r for r, in db.execute("""
        SELECT DISTINCT t.reaction_id FROM reaction_term t JOIN metabolite m
        ON m.id=t.metabolite_id WHERE m.formula IS NULL""")}
    terms = defaultdict(list)
    for rid, *term in db.execute("""
            SELECT reaction_id, slot, metabolite_id, role, coefficient
            FROM reaction_term ORDER BY reaction_id, slot"""):
        if rid in affected:
            terms[rid].append(term)
    ec = defaultdict(set)
    for rid, code in db.execute("SELECT reaction_id, ec FROM reaction_ec_evidence"):
        ec[rid].add(code)

    source_slots, parents = [], []
    used = Counter()
    for rid, sid, record in _representatives(db, directory, reactions, affected):
        slots = _signed_slots(record, terms[rid])
        gaps = [term for term in terms[rid] if term[1] in missing]
        if {mid for _, mid, _, _ in gaps} != set(record["missing_composition"]):
            raise ValueError(f"Missing formula list differs from the AGD ledger: {rid}")
        causes = set()
        for slot, mid, role, q in gaps:
            used[mid] += 1
            for cid, site, source_q in slots[mid, role]:
                source = sources[cid]
                if source["metabolite_id"] != mid:
                    raise ValueError(f"Incorrect compound mapping: {sid}/{cid}")
                causes.add(source["kind"])
                source_slots.append(dict(reaction_id=rid, source_id=sid, slot=slot, role=role,
                                         coefficient=q, source_role=site, source_coefficient=source_q,
                                         **source))
        parents.append(dict(reaction_id=rid, source_id=sid, partition=record["partition"],
                            kind=_group(causes), causes="+".join(sorted(causes)),
                            ec=";".join(sorted(ec[rid])), missing_slots=len(gaps),
                            source_equation=record["source_equation"],
                            source_stoichiometry=record["source_stoichiometry"]))
    _write(out, "missing_terms.tsv", source_slots)
    _write(out, "missing_reactions.tsv", parents)
    compound_rows = []
    for entry in sources.values():
        mid = entry["metabolite_id"]
        compound_rows.append(dict(**entry, agd_name=missing[mid], agd_kind=_group(kinds[mid]),
                                  agd_slots=used[mid]))
    _write(out, "missing_compounds.tsv", compound_rows)
    return {
        "source_compounds": len(compounds), "source_reactions": len(reactions),
        "missing_metabolites": len(missing), "unused_missing_metabolites": len(missing) - len(used),
        "metabolite_causes": dict(Counter("+".join(sorted(v)) for v in kinds.values())),
        "missing_compound_sources": len(sources),
        "source_causes": dict(Counter(v["kind"] for v in sources.values())),
        "source_charge_sentinel": sum(v["charge"] == "10000000" for v in sources.values()),
        "missing_slots": sum(used.values()), "source_slots": len(source_slots),
        "affected_reactions": len(parents),
        "reaction_causes": dict(Counter(v["causes"] for v in parents)),
        "reaction_causes_with_ec": dict(Counter(v["causes"] for v in parents if v["ec"])),
        "reaction_causes_by_partition": {
            part: dict(Counter(v["causes"] for v in parents if v["partition"] == part))
            for part in ("metabolic", "transport")},
    }


def trace(root: Path, out: Path) -> dict:
    """Verify both frozen ledgers and publish a complete trace as one directory."""
    base = root.resolve() / "var/reaction-integration"
    directory = base / "full/alphagem-agd-id-v2.7"
    raw = base / "modelseed-2026/raw"
    agd = json.loads(_check(directory / "summary.json", _AGD_MANIFEST).read_bytes())
    seed = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_bytes())
    pins = {name: agd["output_sha256"][name] for name in (_MASTER, _COMPOUNDS, _REACTIONS)}
    for name, digest in pins.items():
        _check(directory / name, digest)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        dst = Path(tmp) / "trace"
        dst.mkdir()
        with closing(sqlite3.connect((directory / _MASTER).as_uri() + "?mode=ro", uri=True)) as db:
            report = _trace(db, directory, raw, seed, dst)
        report.update(agd_version=agd["release_revision"], modelseed_commit=seed["commit"],
                      input_sha256={**pins, "summary.json": _AGD_MANIFEST, "snapshot.json": _SEED_MANIFEST},
                      output_sha256={p.name: file_sha256(p) for p in sorted(dst.glob("*.tsv"))})
        (dst / "summary.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n",
                                          encoding="utf-8")
        dst.rename(out)
    return report
