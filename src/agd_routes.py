"""R36 evidence routes parallel to, never a replacement for, strict EC retrieval."""

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from .agd_union_interface import _UNLABELLED
from .ec_specificity import file_digest
from .function_prescore import THRESHOLD


_FIELDS = ("gene_id", "ec", "score", "sources", "reaction_id", "basis", "result",
           "route", "member_id", "flux_id", "member_flux_id", "negative", "positive",
           "direction_source")
_SIDES = ("negative", "positive")


def _read_sides(db, wanted):
    """Bulk equivalent of get_sides for a verified R36 master attached as agd."""
    graphs = dict(db.execute("SELECT id,smiles FROM agd.acid_active_compound"))
    repairs = {(rid, mid): graph for rid, mid, graph in db.execute(
        "SELECT equation_id,mid,graph FROM agd.broad_active_repair")}
    sides = defaultdict(dict)
    for rid, side, status, raw in db.execute(
            "SELECT equation_id,side,status,detail FROM agd.acid_active_side"):
        if rid not in wanted:
            continue
        if side not in _SIDES or side in sides[rid]:
            raise ValueError(f"Invalid or repeated side: {rid} {side}")
        detail = json.loads(raw)
        # Changing the direction policy requires a new contract, not an implicit inference.
        if detail["assay_direction"] is not None:
            raise ValueError(f"Unexpected direction in R36 materials: {rid}")
        ligands = detail["ligands"]
        if ((status == "materials_ready") != bool(ligands and not detail["missing"])
                or status not in {"materials_ready", "missing_structure", "unsupported_ligand",
                                  "no_non_currency"}):
            raise ValueError(f"Inconsistent metabolic side: {rid} {side}")
        detail["graphs"] = {mid: repairs.get((rid, mid)) or graphs[mid] for mid in ligands}
        if not all(detail["graphs"].values()):
            raise ValueError(f"Missing ligand graph: {rid} {side}")
        sides[rid][side] = dict(status=status, detail=detail)
    if set(sides) != wanted or any(len(pair) != 2 for pair in sides.values()):
        raise ValueError("Incomplete R36 signed-side ledger")
    return dict(sides)


def _fallback(pair):
    ready = sum(item["status"] == "materials_ready" for item in pair.values())
    if ready > 1:
        raise ValueError("Non-strict equation with two ready sides")
    if ready:
        return "one_side"
    if any(item["detail"]["ligands"] for item in pair.values()):
        return "ligand_only"
    return "no_ligand"


class ReactionRoutes:
    """Read R36 once per preparation from open_handoff_index(), optionally for selected ECs."""

    def __init__(self, db, *, ecs=None, extra=()):
        if dict(db.execute("SELECT key,value FROM meta")).get("release") != _UNLABELLED:
            raise ValueError("Expected a paired R36 EC index")
        self._pairs = defaultdict(list)
        wanted = {rid for rid, _, result in extra if result in {"retrieved", "non_strict_structure"}}
        for ec, rid, basis, result in db.execute(
                "SELECT ec,reaction_id,basis,result FROM annotation_pair ORDER BY ec,reaction_id"):
            if ecs is not None and ec not in ecs:
                continue
            self._pairs[ec].append((rid, basis, result))
            if result in {"non_strict_structure", "retrieved"}:
                wanted.add(rid)
        self._children = defaultdict(set)
        for parent, child in db.execute("SELECT parent,child FROM agd.replay_active_instance"):
            if parent in wanted:
                self._children[parent].add(child)
        self._flux = dict(db.execute("SELECT id,flux_id FROM agd.replay_equation"))
        self.materials = _read_sides(db, wanted)

    def for_ec(self, ec, extra=()):
        """One row per origin/member. Same-EC children point to existing strict rows."""
        pairs = [*self._pairs.get(ec, ()), *extra]
        strict = {rid for rid, _, result in pairs if result == "retrieved"}
        rows = []
        for rid, basis, result in pairs:
            route = result
            members = [rid] if result == "retrieved" else []
            sides = self.materials.get(rid, {}) if result in {"retrieved", "non_strict_structure"} else {}
            if result == "non_strict_structure":
                members = sorted(self._children.get(rid, set()) & strict)
                route = "same_ec_child" if members else _fallback(sides)
            for member in members or [""]:
                rows.append(dict(
                    ec=ec, reaction_id=rid, basis=basis, result=result, route=route,
                    member_id=member, flux_id=self._flux[rid] or "",
                    member_flux_id=(self._flux[member] or "") if member else "",
                    negative=sides["negative"]["status"] if sides else "",
                    positive=sides["positive"]["status"] if sides else "",
                    direction_source="none",
                ))
        return tuple(rows)


def write_routes(db, passed, targets, directory, *, additions=None):
    """Write only into the caller's staging directory. No inference or model decisions."""
    directory = Path(directory)
    calls = {}
    for item in passed:
        gene, ec = item["gene_id"], item["ec"]
        if not targets.get(gene) or not THRESHOLD <= item["score"] <= 0.8 or (gene, ec) in calls:
            raise ValueError(f"Invalid or repeated passing call: {gene} {ec}")
        calls[gene, ec] = item
    genes = sorted({gene for gene, ec in calls})
    additions = additions or {}
    routes = ReactionRoutes(db, ecs={ec for gene, ec in calls},
                            extra=(p for items in additions.values() for p in items))
    table = directory / "reaction_routes.tsv"
    sequences = directory / "route_sequences.json"
    materials = directory / "reaction_materials.jsonl"
    counts = Counter()
    n = 0
    with table.open("x", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for (gene, ec), item in sorted(calls.items()):
            rows = routes.for_ec(ec, additions.get((gene, ec), ())) or [dict(ec=ec, result="no_specific_equation",
                                              route="no_specific_equation", reaction_id="",
                                              direction_source="none")]
            counts.update({row["reaction_id"]: row["route"] for row in rows}.values())
            n += len(rows)
            for row in rows:
                writer.writerow(dict(row, gene_id=gene, score=item["score"],
                                     sources=";".join(item["sources"])))
    with sequences.open("x", encoding="utf-8") as out:
        json.dump({g: targets[g] for g in genes}, out, sort_keys=True)
        out.write("\n")
    with materials.open("x", encoding="utf-8") as out:
        for rid, sides in sorted(routes.materials.items()):
            out.write(json.dumps(dict(reaction_id=rid, sides=sides), sort_keys=True) + "\n")
    files = [table, sequences, materials]
    if additions:
        files.append(directory / "activity_evidence.tsv")
    return dict(schema="agd-routes-v1", genes=len(genes), passed_gene_ec=len(calls),
                rows=n, by_gene_ec_origin=dict(counts), materials=len(routes.materials),
                sha256={p.name: file_digest(p) for p in files})
