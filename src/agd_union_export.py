"""Closed-only, gene-free COBRA catalogues for the R6 annotation union."""
from collections import Counter, defaultdict
from contextlib import closing
import csv
from fractions import Fraction
import json
from math import isfinite, lcm
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from cobra.io import load_json_model

from .agd_formula_join import balance
from .agd_rescue_export import _solver
from .plmsearch_pipeline import file_sha256
from .reaction_identity import composition_key


_HEADER = ("主库ID", "模型ID", "名称", "类型", "原向计量（相对区室）", "模型系数倍数",
           "下界", "上界", "仅索引EC", "GPR")
_QUERY = """
    SELECT id,name,kind,terms FROM annotation_equation
    WHERE kind!='open' AND partition=? ORDER BY id
"""


def _rows(db, part):
    from .agd_union_interface import _display_table
    return db.execute(_QUERY.replace("annotation_equation", _display_table(db)), (part,))


def _terms(rid, part, raw):
    terms, sites = {}, set()
    for mid, role, coefficient in json.loads(raw):
        if not mid or type(role) is not int or role < 0:
            raise ValueError("Invalid relative site: " + rid)
        site = f"role{role}"
        sites.add(site)
        node = f"{mid}_{site}"
        q = Fraction(coefficient)
        if node in terms or not q:
            raise ValueError("Duplicate or zero term: " + rid)
        terms[node] = (mid, site, q)
    if ({q > 0 for _, _, q in terms.values()} != {True, False}
            or (part == "metabolic") != (len(sites) == 1)):
        raise ValueError("Missing reaction side or mismatched partition: " + rid)
    # A float representation of 1/3 would silently change the rational column.
    # For zero bounds only, a recorded positive rescaling is lossless.
    exact = all(Fraction(str(float(q))) == q for _, _, q in terms.values())
    scale = 1 if exact else lcm(*(q.denominator for _, _, q in terms.values()))
    return rid + "_" + "_".join(sorted(sites)), terms, scale


def _compound(db, mid):
    from .agd_union_interface import _compound_table

    row = db.execute(f"SELECT name,formula,charge,smiles FROM {_compound_table(db)} WHERE id=?",
                     (mid,)).fetchone()
    if not row:
        raise ValueError("Missing compound: " + mid)
    name, formula, charge, smiles = row
    if (charge is None or charge == 10000000 or not isfinite(float(charge))
            or not float(charge).is_integer()):
        raise ValueError("Missing or invalid charge: " + mid)
    annotation = {"alphagem.compound": mid}
    if smiles:
        annotation["smiles"] = smiles
    return dict(name=name or mid, formula=formula, charge=int(charge), annotation=annotation)


def _annotation(rid, kind, scale, ecs):
    return {"alphagem.reaction": rid, "alphagem.scope": "annotation_only", "alphagem.kind": kind,
            "alphagem.coefficient_scale": str(scale), "alphagem.lookup_ec": ecs}


def _line(rid, model_id, name, kind, terms, scale, ecs):
    exact = {node: str(q) for node, (_, _, q) in terms.items()}
    return [rid, model_id, name, kind, json.dumps(exact, sort_keys=True), str(scale),
            "0", "0", json.dumps(ecs), ""]


def _write(db, part, path, ledger, ec):
    compounds, nodes, compartments, reactions = {}, {}, {}, []
    with ledger.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(_HEADER)
        for rid, name, kind, raw in _rows(db, part):
            model_id, terms, scale = _terms(rid, part, raw)
            values = {}
            for node, (mid, site, q) in terms.items():
                if mid not in compounds:
                    compounds[mid] = _compound(db, mid)
                if node not in nodes:
                    nodes[node] = dict(id=node, compartment=site, **compounds[mid])
                    compartments[site] = "Relative role; physical site unassigned"
                values[node] = float(q * scale)
            annotation = _annotation(rid, kind, scale, ec[rid])
            reactions.append(dict(id=model_id, name=name or rid, annotation=annotation,
                                  metabolites=values, lower_bound=0, upper_bound=0, gene_reaction_rule=""))
            writer.writerow(_line(rid, model_id, name or rid, kind, terms, scale, ec[rid]))
    with path.open("w", encoding="utf-8") as stream:
        json.dump(dict(id="AGD_annotation_" + part, version="1", compartments=compartments,
                       reactions=reactions, genes=[], metabolites=list(nodes.values())),
                  stream, allow_nan=False, ensure_ascii=False, separators=(",", ":"))


def _verify(db, part, path, ledger, ec):
    model = load_json_model(str(path))
    if model.genes:
        raise ValueError("Unexpected gene evidence: " + part)
    unused, compounds, kinds = set(), {}, Counter()
    for node in model.metabolites:
        mid = node.annotation["alphagem.compound"]
        if mid not in compounds:
            compounds[mid] = _compound(db, mid)
        key = composition_key(node)
        if (node.id != f"{mid}_{node.compartment}" or not key
                or any(not isinstance(count, int) or count <= 0 for _, count in key[0])
                or any(getattr(node, k) != v for k, v in compounds[mid].items())):
            raise ValueError("Compound disagreement or incomplete composition: " + mid)
        unused.add(node.id)
    with ledger.open(encoding="utf-8", newline="") as stream:
        lines = csv.reader(stream, delimiter="\t")
        if tuple(next(lines)) != _HEADER:
            raise ValueError("Wrong text columns: " + part)
        for row, reaction, line in zip(_rows(db, part), model.reactions, lines, strict=True):
            rid, name, kind, raw = row
            model_id, terms, scale = _terms(rid, part, raw)
            actual = {m.id: (m.annotation["alphagem.compound"], m.compartment, Fraction(str(q)) / scale)
                      for m, q in reaction.metabolites.items()}
            if (reaction.id != model_id or reaction.name != (name or rid) or actual != terms
                    or reaction.bounds != (0, 0) or reaction.gene_reaction_rule
                    or reaction.annotation != _annotation(rid, kind, scale, ec[rid])
                    or line != _line(rid, model_id, name or rid, kind, actual, scale, ec[rid])):
                raise ValueError("Master, JSON or text disagreement: " + rid)
            if balance((m.formula, m.charge, actual[m.id][2]) for m in reaction.metabolites):
                raise ValueError("Element or charge imbalance: " + rid)
            unused.difference_update(actual)
            kinds[kind] += 1
    if unused:
        raise ValueError("Orphan annotation metabolites: " + part)
    return dict(reaction=len(model.reactions), metabolite=len(model.metabolites), kinds=dict(kinds),
                sha256={p.name: file_sha256(p) for p in (path, ledger)})


def export(master: Path, out: Path) -> dict:
    """Publish both partitions only after verifying every reloaded row."""
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp, _solver(), closing(sqlite3.connect(
            Path(master).resolve(strict=True).as_uri() + "?mode=ro", uri=True)) as db:
        db.execute("BEGIN")
        from .agd_union_interface import _display_table
        total, unique, closed = db.execute(f"""
            SELECT count(*),count(DISTINCT id),count(*) FILTER (WHERE kind IS NOT 'open')
            FROM {_display_table(db)}""").fetchone()
        if total != unique:
            raise ValueError("Duplicate or null annotation reaction ID")
        ec, result = defaultdict(list), {}
        for eid, label in db.execute("""SELECT equation_id,ec FROM annotation_lookup
                    WHERE NOT scope_conflict AND NOT unverified_only ORDER BY 1,2"""):
            ec[eid].append(label)
        stage = Path(tmp) / "catalogue"
        stage.mkdir()
        for part in ("metabolic", "transport"):
            path = stage / f"{part}_reactions.cobra.json"
            ledger = stage / f"{part}_reactions.txt"
            _write(db, part, path, ledger, ec)
            result[part] = _verify(db, part, path, ledger, ec)
        if sum(r["reaction"] for r in result.values()) != closed:
            raise ValueError("Incomplete annotation export")
        stage.rename(out)
    return result
