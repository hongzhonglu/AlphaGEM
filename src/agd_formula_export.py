"""Export only the new, closed generic derivatives, preserving AGD abstract roles."""

from collections import Counter
from contextlib import closing
import csv
from fractions import Fraction
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from cobra import Configuration
from cobra.io import load_json_model

from .agd_reaction_database import model_id
from .plmsearch_pipeline import file_sha256
from .reaction_identity import composition_key


_HEADER = ("模型ID", "主库ID", "名称", "原向方程", "带符号计量", "下界", "上界", "GPR", "EC标签", "用途")
_SCOPE = "generic_derived_annotation_only"
_DERIVED = """
    SELECT id, name, role_count, lower_bound, upper_bound, annotations
    FROM reaction WHERE partition=? AND json_extract(annotations, '$.generic_derived')=1 ORDER BY id
"""


def _terms(db, rid):
    terms = {}
    for mid, role, q in db.execute("""
        SELECT metabolite_id, role, coefficient FROM reaction_term WHERE reaction_id=? ORDER BY slot
    """, (rid,)):
        key = (mid, f"role{role}")
        if key in terms or not Fraction(q):
            raise ValueError(f"Duplicate or zero AGD term: {rid} {key}")
        terms[key] = Fraction(q)
    if {q > 0 for q in terms.values()} != {True, False}:
        raise ValueError(f"Missing a reaction side: {rid}")
    return terms


def _line(rid, model_rid, name, coeff, ecs, names):
    def side(sign):
        return " + ".join(f"{abs(q)} {names[node]} ({node})"
                          for node, q in coeff.items() if q * sign > 0)

    return [model_rid, rid, name, f"{side(-1)} → {side(1)}",
            json.dumps({node: str(q) for node, q in sorted(coeff.items())}),
            "0", "0", "", json.dumps(ecs), _SCOPE]


def _write(db, part, path, ledger):
    nodes, names, reactions, compartments = {}, {}, [], {}
    with ledger.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(_HEADER)
        for rid, name, count, low, high, raw in db.execute(_DERIVED, (part,)):
            metadata = json.loads(raw)
            if (low or high or metadata["generic_derived"] is not True
                    or metadata["annotation_only"] is not True):
                raise ValueError(f"Derived reaction must be annotation-only and closed: {rid}")
            terms = _terms(db, rid)
            roles = {role for _, role in terms}
            if len(roles) != count or (count == 1) != (part == "metabolic"):
                raise ValueError(f"Incorrect AGD partition or role count: {rid}")
            coeff = {}
            for (mid, role), q in terms.items():
                node = model_id(mid, [role])
                coeff[node] = q
                if node not in nodes:
                    label, formula, charge = db.execute(
                        "SELECT name, formula, charge FROM metabolite WHERE id=?", (mid,)).fetchone()
                    if charge is None or not float(charge).is_integer():
                        raise ValueError(f"Missing or non-integral charge: {mid}")
                    names[node] = label or mid
                    nodes[node] = dict(id=node, name=names[node], formula=formula, charge=int(charge),
                                       compartment=role, annotation={"alphagem.compound": mid})
                    compartments[role] = "Abstract AGD role, no physical site assigned"
            ecs = metadata["cross_references"]["ec-code"]
            model_rid = model_id(rid, roles)
            annotation = {"alphagem.reaction": rid, "alphagem.scope": _SCOPE, "ec-code": ecs}
            reactions.append(dict(id=model_rid, name=name or rid, annotation=annotation,
                                  metabolites={node: float(q) for node, q in coeff.items()},
                                  lower_bound=0, upper_bound=0, gene_reaction_rule=""))
            writer.writerow(_line(rid, model_rid, name or rid, coeff, ecs, names))
    doc = dict(id=f"AGD_generic_derived_{part}", version="1", compartments=compartments,
               reactions=reactions, genes=[], metabolites=list(nodes.values()))
    with path.open("w", encoding="utf-8") as stream:
        json.dump(doc, stream, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def _verify(db, part, path, ledger):
    """Recover the original master IDs from the reloaded model and check exact columns."""
    model = load_json_model(str(path))
    if model.genes:
        raise ValueError(f"Unexpected genes: {part}")
    names, compositions = {}, {}
    for node in model.metabolites:
        mid = node.annotation["alphagem.compound"]
        name, formula, charge = db.execute(
            "SELECT name, formula, charge FROM metabolite WHERE id=?", (mid,)).fetchone()
        key = composition_key(node)
        if (node.id != model_id(mid, [node.compartment]) or not key
                or (node.name, node.formula, node.charge) != (name or mid, formula, charge)
                or any(not isinstance(n, int) or n <= 0 for _, n in key[0])):
            raise ValueError(f"Invalid COBRA metabolite: {node.id}")
        names[node.id] = node.name
        compositions[node.id] = dict(key[0], charge=int(charge))
    seen = set()
    with ledger.open(newline="", encoding="utf-8") as stream:
        lines = csv.reader(stream, delimiter="\t")
        if tuple(next(lines)) != _HEADER:
            raise ValueError(f"Incorrect text header: {part}")
        for record, reaction, line in zip(db.execute(_DERIVED, (part,)), model.reactions, lines, strict=True):
            rid, name, _, _, _, raw = record
            ecs = json.loads(raw)["cross_references"]["ec-code"]
            terms = _terms(db, rid)
            expected = {model_id(mid, [role]): q for (mid, role), q in terms.items()}
            coeff = {m.id: Fraction(str(q)) for m, q in reaction.metabolites.items()}
            if (reaction.id != model_id(rid, [role for _, role in terms])
                    or reaction.name != (name or rid) or reaction.annotation["alphagem.reaction"] != rid
                    or reaction.annotation["ec-code"] != ecs or reaction.annotation["alphagem.scope"] != _SCOPE
                    or reaction.bounds != (0, 0) or reaction.gene_reaction_rule or coeff != expected
                    or line != _line(rid, reaction.id, reaction.name, expected, ecs, names)):
                raise ValueError(f"AGD/COBRA/text disagreement: {rid}")
            delta = Counter()
            for node, q in coeff.items():
                seen.add(node)
                delta.update({key: n * q for key, n in compositions[node].items()})
            if any(delta.values()):
                raise ValueError(f"Element or charge imbalance after readback: {rid}")
    if seen != names.keys():
        raise ValueError(f"Orphan COBRA metabolite: {part}")
    return {"reaction": len(model.reactions), "metabolite": len(names),
            "sha256": {p.name: file_sha256(p) for p in (path, ledger)}}


def export(master: Path, out: Path) -> dict:
    """Publish both partitions together after exact COBRA and TXT readback."""
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    result = {}
    with TemporaryDirectory(dir=out.parent) as tmp, closing(sqlite3.connect(
            Path(master).resolve().as_uri() + "?mode=ro", uri=True)) as db:
        stage = Path(tmp) / "catalogue"
        stage.mkdir()
        config = Configuration()
        previous = config.solver
        try:
            config.solver = "glpk"
            for part in ("metabolic", "transport"):
                path = stage / f"{part}_reactions.cobra.json"
                ledger = stage / f"{part}_reactions.txt"
                _write(db, part, path, ledger)
                result[part] = _verify(db, part, path, ledger)
        finally:
            config.solver = previous
        stage.rename(out)
    return result
