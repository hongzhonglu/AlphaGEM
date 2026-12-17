"""Export R5's open native reactions, with relative roles and no inferred GPR."""

from contextlib import closing
import csv
from fractions import Fraction
import json
from math import isfinite
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from cobra.io import load_json_model
from rdkit import rdBase

from .agd_ez_index import _compound
from .agd_formula_export import _terms
from .agd_formula_join import balance
from .agd_reaction_database import model_id
from .agd_rescue_export import _solver
from .plmsearch_pipeline import file_sha256
from .reaction_identity import composition_key


_HEADER = ("主库ID", "模型ID", "名称", "原向计量（相对区室）", "下界", "上界", "原式EC", "GPR", "同列ID及各自原式EC")
_OPEN = """
    SELECT id, name, role_count, lower_bound, upper_bound, annotations
    FROM reaction JOIN retention ON id=reaction_id
    WHERE decision='open' AND partition=? AND id NOT IN (SELECT alias_id FROM pool_alias)
    ORDER BY id
"""


def _compound_row(db, mid):
    name, formula, charge, raw = db.execute(
        "SELECT name, formula, charge, annotations FROM metabolite WHERE id=?", (mid,)
    ).fetchone()
    if charge is None or charge == 10000000 or not float(charge).is_integer():
        raise ValueError(f"Unknown or non-integral charge: {mid}")
    # Some balanced AGD records lack a validated structure. Do not promote
    # an unverified source SMILES to a verified graph in the exported pool.
    graph = _compound(mid, formula, charge, raw)[3]
    annotation = {"alphagem.compound": mid}
    if graph:
        annotation["smiles"] = graph
    return dict(name=name or mid, formula=formula, charge=int(charge), annotation=annotation)


def _alias_evidence(db):
    """Only collapse exact signed columns with identical bounds and open status."""
    evidence = {}
    for alias, representative in db.execute("SELECT alias_id, representative_id FROM pool_alias ORDER BY alias_id"):
        pair = dict((rid, (part, count, lo, hi, json.loads(raw))) for rid, part, count, lo, hi, raw
                    in db.execute("""
            SELECT id, partition, role_count, lower_bound, upper_bound, annotations
            FROM reaction JOIN retention ON id=reaction_id
            WHERE decision='open' AND id IN (?,?)""", (alias, representative)))
        if (len(pair) != 2 or pair[alias][:4] != pair[representative][:4]
                or _terms(db, alias) != _terms(db, representative)):
            raise ValueError(f"Non-identical or non-open pool alias: {alias}")
        ann = pair[alias][4]
        if ann.get("annotation_only") or ann.get("generic_derived"):
            raise ValueError(f"Non-native alias: {alias}")
        evidence.setdefault(representative, {})[alias] = ann.get("cross_references", {}).get("ec-code", [])
    if any(alias in evidence for group in evidence.values() for alias in group):
        raise ValueError("Chained pool aliases")
    return evidence


def _records(db, part):
    aliases = _alias_evidence(db)
    for rid, name, count, lb, ub, raw in db.execute(_OPEN, (part,)):
        ann = json.loads(raw)
        if (ann.get("annotation_only") or ann.get("generic_derived") or lb >= ub
                or not isfinite(lb) or not isfinite(ub)):
            raise ValueError(f"Cannot open non-native or blocked column: {rid}")
        terms = _terms(db, rid)
        roles = {role for _, role in terms}
        if (roles != {f"role{i}" for i in range(count)}
                or (count == 1) != (part == "metabolic")):
            raise ValueError(f"Invalid relative roles: {rid}")
        annotation = {"alphagem.reaction": rid, "ec-code": ann.get("cross_references", {}).get("ec-code", [])}
        if rid in aliases:
            # Keep COBRA annotations flat. EC evidence belongs to the source ID only.
            annotation["alphagem.same_column"] = list(aliases[rid])
            annotation["alphagem.same_column_ec"] = json.dumps(aliases[rid])
        yield rid, name or rid, model_id(rid, roles), terms, (lb, ub), annotation


def _line(rid, name, model_rid, coefficients, bounds, annotation):
    return [rid, model_rid, name,
            json.dumps({m: str(q) for m, q in sorted(coefficients.items())}),
            *map(str, bounds), json.dumps(annotation["ec-code"]), "", annotation.get("alphagem.same_column_ec", "")]


def _write(db, part, path, ledger, compounds):
    nodes, reactions, compartments = {}, [], {}
    with ledger.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(_HEADER)
        for rid, name, model_rid, terms, bounds, annotation in _records(db, part):
            coefficients, sites = {}, set()
            for (mid, role), q in terms.items():
                if mid not in compounds:
                    compounds[mid] = _compound_row(db, mid)
                compound = compounds[mid]
                graph = compound["annotation"].get("smiles")
                if graph and (graph, role) in sites:
                    raise ValueError(f"Duplicate molecular graph at the same site: {rid}")
                sites.add((graph, role))
                node = model_id(mid, [role])
                coefficients[node] = q
                if node not in nodes:
                    nodes[node] = dict(id=node, compartment=role, **compound)
                    compartments[role] = "Relative AGD role; no physical compartment assigned"
            reactions.append(dict(
                id=model_rid, name=name, lower_bound=bounds[0], upper_bound=bounds[1],
                metabolites={m: float(q) for m, q in coefficients.items()}, gene_reaction_rule="",
                annotation=annotation,
            ))
            writer.writerow(_line(rid, name, model_rid, coefficients, bounds, annotation))
    with path.open("w", encoding="utf-8") as stream:
        json.dump(dict(id=f"AGD_open_{part}", version="1", compartments=compartments,
                       reactions=reactions, genes=[], metabolites=list(nodes.values())),
                  stream, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def _verify(db, part, path, ledger, compounds):
    model = load_json_model(str(path))
    if model.genes:
        raise ValueError(f"Unexpected genes: {part}")
    unused = set()
    for node in model.metabolites:
        mid = node.annotation["alphagem.compound"]
        key = composition_key(node)
        if (node.id != model_id(mid, [node.compartment]) or not key
                or any(not isinstance(n, int) or n <= 0 for _, n in key[0])
                or any(getattr(node, k) != v for k, v in compounds[mid].items())):
            raise ValueError(f"Invalid reloaded metabolite: {node.id}")
        unused.add(node.id)
    aliases, columns = 0, set()
    with ledger.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        if tuple(next(rows)) != _HEADER:
            raise ValueError(f"Invalid text catalogue: {part}")
        for record, r, line in zip(_records(db, part), model.reactions, rows, strict=True):
            rid, name, model_rid, terms, bounds, annotation = record
            expected = {model_id(mid, [role]): q for (mid, role), q in terms.items()}
            actual = {m.id: Fraction(str(q)) for m, q in r.metabolites.items()}
            if (r.id != model_rid or r.name != name or r.bounds != bounds or r.gene_reaction_rule
                    or r.annotation != annotation
                    or actual != expected or line != _line(rid, name, model_rid, actual, bounds, annotation)):
                raise ValueError(f"Changed reaction after reload: {rid}")
            column = bounds, tuple(sorted(actual.items()))
            if column in columns:
                raise ValueError(f"Duplicate pool column: {rid}")
            columns.add(column)
            aliases += len(r.annotation.get("alphagem.same_column", []))
            unused.difference_update(actual)
            if balance((m.formula, m.charge, actual[m.id]) for m in r.metabolites):
                raise ValueError(f"Element or charge imbalance: {rid}")
    if unused:
        raise ValueError(f"Unused metabolites: {part}")
    return {"reaction": len(model.reactions), "metabolite": len(model.metabolites),
            "open_records": len(model.reactions) + aliases, "aliases": aliases,
            "sha256": {p.name: file_sha256(p) for p in (path, ledger)}}


def export(master: Path, out: Path) -> dict:
    """Publish both partitions atomically after a complete COBRA and TXT round trip."""
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    result, compounds = {}, {}
    with TemporaryDirectory(dir=out.parent) as tmp, _solver(), rdBase.BlockLogs(), closing(
            sqlite3.connect(Path(master).resolve(strict=True).as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("BEGIN")
        total, distinct_ids = db.execute("""
            SELECT count(*), count(DISTINCT reaction_id) FROM retention WHERE decision='open'
        """).fetchone()
        if total != distinct_ids:
            raise ValueError("Duplicate or null retention IDs")
        stage = Path(tmp) / "catalogue"
        stage.mkdir()
        for part in ("metabolic", "transport"):
            path = stage / f"{part}_reactions.cobra.json"
            ledger = stage / f"{part}_reactions.txt"
            _write(db, part, path, ledger, compounds)
            result[part] = _verify(db, part, path, ledger, compounds)
        if sum(entry["open_records"] for entry in result.values()) != total:
            raise ValueError("Missing open reactions")
        stage.rename(out)
    return result
