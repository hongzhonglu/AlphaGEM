"""Audit alternate protonation forms against every concrete native AGD equation.

Formula buckets only locate comparisons.  An association requires the same
stereochemical graph after reversible site edits, one signed stoichiometric
scale and an exact local proton ledger.  A hit never opens or merges a flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import sqlite3

from .agd_ez_index import _composition
from .agd_formula_join import balance
from .agd_formula_residual import _form
from .agd_formula_trace import _rows


def _bucket(formula, charge):
    # H - Q is constant under protonation. The empty key is reserved for H+.
    atoms = _composition(formula)
    if not atoms or charge is None:
        raise ValueError("Missing composition for a verified molecule")
    atoms["H"] -= Fraction(charge)
    return tuple(sorted((e, n) for e, n in atoms.items() if n))


def _column(terms, buckets):
    roles, slots, protons = set(), {}, Counter()
    for m, k, q in terms:
        roles.add(k)
        if not buckets[m]:
            protons[k] += q
        elif (buckets[m], k) in slots:
            # Multiple isomers of one formula in one role require a different
            # graph assignment. Do not choose one by iteration order.
            return None
        else:
            slots[buckets[m], k] = m, q
    if not slots:
        return None
    key = len(roles), tuple(sorted(f for f, k in slots))
    return key, tuple(sorted(roles)), slots, protons


def _proof(left, right, graphs, spec, *, alternate=None):
    _, roles, source, protons = left
    _, native_roles, target, other = right
    for order in permutations(native_roles):
        remap = dict(zip(roles, order, strict=True))
        changes, edits = Counter(), []
        scale = None
        for (family, k), (mid, q) in source.items():
            pair = target.get((family, remap[k]))
            if not pair:
                break
            native, coefficient = pair
            if scale is None:
                scale = coefficient / q
            if not scale or coefficient != q * scale:
                break
            if graphs[mid] == graphs[native]:
                continue
            status, replay = _form(graphs[mid], graphs[native], *spec[mid])
            if status != "verified_form" and alternate and spec[mid][1] == spec[native][1]:
                witness = alternate(graphs[mid], graphs[native])
                if witness:
                    edits.append(dict(source=mid, native=native, role=k, tautomer=witness))
                    continue
            if status != "verified_form":
                break
            delta = sum(e[-1] for e in replay["forward"])
            if delta != Fraction(spec[native][1]) - Fraction(spec[mid][1]):
                raise ValueError("Charge change does not match the site edits")
            changes[k] -= q * delta
            edits.append(dict(source=mid, native=native, role=k, replay=replay))
        else:
            # Transport with a different H+ coupling is not a duplicate, even
            # if opposite sides cancel globally or the total charge agrees.
            if len(roles) > 1 and any(changes.values()):
                continue
            if any((protons[k] + changes[k]) * scale != other[remap[k]] for k in roles):
                continue
            return dict(native_scale=str(scale), native_roles=remap, changes=edits,
                        local_protons={k: str(changes[k]) for k in roles})
    return None


def collision_audit(db: sqlite3.Connection, r3: Path) -> dict:
    """Record near-duplicates, including native reactions outside fatty_equation."""
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(r3 / "molecules.tsv")
              if r["status"] == "ok"}
    spec = {m: (f, z) for m, f, z in db.execute("SELECT id,formula,charge FROM metabolite")
            if m in graphs}
    for m, g, f, z in db.execute("SELECT id,smiles,formula,charge FROM fatty_compound"):
        if graphs.setdefault(m, g) != g or spec.setdefault(m, (f, z)) != (f, z):
            raise ValueError("Changed native molecular identity: " + m)
    buckets = {m: _bucket(*s) for m, s in spec.items()}
    if any(not key and graphs[m] != "[H+]" for m, key in buckets.items()):
        raise ValueError("Unexpected neutralized empty composition")

    wanted, families = defaultdict(list), set()
    for eid, raw in db.execute("SELECT id,terms FROM fatty_equation WHERE native_id IS NULL"):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        column = _column(terms, buckets)
        if not column or balance([(*spec[m], q) for m, k, q in terms]):
            raise ValueError("Cannot verify fatty equation " + eid)
        wanted[column[0]].append((eid, column))
        families.update(column[0][1])

    native = defaultdict(list)
    for rid, m, k, q in db.execute(
            "SELECT reaction_id,metabolite_id,role,coefficient FROM reaction_term ORDER BY 1,slot"):
        native[rid].append((m, k, q))
    status = dict(db.execute("SELECT reaction_id,decision FROM retention"))
    rows = []
    for rid, raw in native.items():
        if any(m not in buckets or (buckets[m] and buckets[m] not in families) for m, _, _ in raw):
            continue
        terms = [(m, k, Fraction(q)) for m, k, q in raw]
        right = _column(terms, buckets)
        if not right or right[0] not in wanted or balance([(*spec[m], q) for m, k, q in terms]):
            continue
        for eid, left in wanted[right[0]]:
            proof = _proof(left, right, graphs, spec)
            if proof:
                reason = "verified_form" if proof["changes"] else "same_graph"
                rows.append((eid, rid, reason, json.dumps(proof, sort_keys=True, separators=(",", ":"))))
    summary = dict(rows=len(rows), equations=len({r[0] for r in rows}),
                   by_reason=dict(Counter(r[2] for r in rows)),
                   by_native_status=dict(Counter(status[r[1]] for r in rows)))
    db.execute("""CREATE TABLE fatty_collision(
        equation_id TEXT REFERENCES fatty_equation, native_id TEXT REFERENCES reaction,
        reason TEXT NOT NULL, proof TEXT NOT NULL,
        PRIMARY KEY(equation_id, native_id)) WITHOUT ROWID""")
    db.executemany("INSERT INTO fatty_collision VALUES(?,?,?,?)", rows)
    return summary
