"""Reconcile R7 structural alternatives against the full signed equation."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_expand_instances import Children, _R3, _MOLS, _choices, _assignments
from .agd_expand_stereo import checked, refines
from .agd_formula_join import balance
from .agd_formula_trace import _rows, _check
from .agd_union_prepare import digest, dump
from .agd_union_route import route


_R7 = "outputs/agd-evidence-expansion-20261220/AGD-v2.7-R7"
_MANIFEST = "309d0f2497136027e2d987165bedd520148f38393caabb7545a7479a91f399d6"


def inventory(root, db):
    states = {r["metabolite_id"]: r["status"]
              for r in _rows(_check(root / _R3 / "molecules.tsv", _MOLS))}
    for mid, in db.execute("""SELECT id FROM metabolite
            WHERE EXISTS(SELECT 1 FROM json_each(annotations,'$.cross_references."metanetx.chemical"')
                        WHERE value='MNXM01')"""):
        states[mid] = "abstract_pmf"
    groups = {}
    for rid, kind, part, ec, strict, raw, decision in db.execute("""
            SELECT i.id,i.kind,i.partition,i.verified_scope_ec,i.strict_structure,i.terms,d.status
            FROM annotation_inventory i LEFT JOIN expansion_decision d ON i.id=d.equation_id"""):
        labels = {states.get(m, "ok") for m, k, q in json.loads(raw)} - {"ok"}
        if bool(labels) == bool(strict):
            raise ValueError("Structure audit differs from frozen R7: " + rid)
        groups[rid] = ", ".join(["AGD R7 " + kind, part, "EC" if ec else "no scoped EC",
                                 decision or "new strict child", "+".join(sorted(labels)) or "strict"])
    if len(groups) != 69085:
        raise ValueError("Expected complete R7 before expansion")
    return states, groups


def priorities(root, work, groups):
    scope = dict(release=_MANIFEST, evidence=digest(groups))
    return route(root, work / "qwen", scope, Counter(groups.values()))

_SCHEMA = """
CREATE TABLE variant_witness(mid TEXT REFERENCES annotation_compound,
 smiles TEXT NOT NULL,evidence TEXT NOT NULL,PRIMARY KEY(mid,smiles)) WITHOUT ROWID;
CREATE TABLE variant_decision(
 equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
 profile TEXT NOT NULL,priority TEXT NOT NULL,prompt_sha256 TEXT NOT NULL,
 status TEXT NOT NULL,detail TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE variant_trial(
 parent TEXT REFERENCES annotation_equation,method TEXT NOT NULL,substitutions TEXT NOT NULL,
 child TEXT REFERENCES annotation_equation,relation TEXT NOT NULL,
 terms TEXT NOT NULL,proof TEXT NOT NULL,transfer INTEGER NOT NULL CHECK(transfer IN (0,1)),
 PRIMARY KEY(parent,method,substitutions)) WITHOUT ROWID;
CREATE INDEX by_child_variant ON variant_trial(child);
"""


def initialize(db):
    schema, = db.execute("SELECT sql FROM sqlite_master WHERE name='annotation_lookup'").fetchone()
    if schema.count("'r7_structure'") != 1:
        raise ValueError("Expected R7 inheritance rules")
    updated = schema.replace("'r7_structure'", "'r7_structure','r8_family','r8_structure'")
    db.executescript(_SCHEMA + "DROP VIEW annotation_lookup;" + updated + ";")


def options_for(db, compounds, states, extra):
    options = {m: set() for m in compounds if states.get(m, "ok") != "ok"}
    direct = set()
    for mid, g, raw in db.execute("""SELECT mid,smiles,evidence FROM expansion_molecule
            WHERE status='verified_member'"""):
        options[mid].add(g)
        if any(r["proof"].get("relation") in {"publisher", "r6_accession", "reciprocal_seed_mnx"}
               for r in json.loads(raw)):
            direct.add((mid, g))
    for mid, rows in sorted(extra.items()):
        by_graph = defaultdict(list)
        _, f, z, old = compounds[mid]
        for row in rows:
            g, source = row["smiles"], row["proof"]["relation"]
            if (not row["source"] or not row["accession"]
                    or source not in {"publisher", "r6_accession", "chebi_subclass", "reciprocal_seed_mnx"}
                    or states[mid] not in {"missing_smiles", "unspecified_stereo"}
                    or not g or checked(g, f, z) != g or old and not refines(old, g)):
                raise ValueError("Invalid R8 structural witness " + mid)
            if source != "chebi_subclass":
                direct.add((mid, g))
            by_graph[g].append(row)
        for g, records in sorted(by_graph.items()):
            db.execute("INSERT INTO variant_witness VALUES(?,?,?)", (mid, g, dump(records)))
            options[mid].add(g)
    return options, direct


class Variants(Children):
    prefix = "V8"

    def record(self, rid, name, method, substitution, terms, proof, multiple, transfer):
        from .agd_union_catalogue import encode

        if balance([(*self.compounds[m][1:3], q) for m, _, q in terms]):
            raise ValueError("Unbalanced projection: " + rid)
        reason, target, match = self._resolve(terms, multiple, name)
        changes = dump(substitution)
        evidence = dump(dict(projection=proof, equivalence=match))
        self.db.execute("INSERT INTO variant_trial VALUES(?,?,?,?,?,?,?,?)", (
            rid, method, changes, target, reason, dump(encode(terms)), evidence, int(transfer)))
        if target:
            self.db.execute("INSERT INTO expansion_instance VALUES(?,?,?,?,?)",
                            (rid, target, method + ":" + reason, changes, evidence))
        return reason

    def _projection(self, rid, item, roles, options):
        remap = {}
        for key, (label, f, z, graph) in sorted(item["graphs"].items()):
            if (not graph or checked(graph, f, z) != graph
                    or key != "V8m_" + digest(graph)[:24]):
                raise ValueError("Invalid structural projection: " + rid)
            if graph not in self.canonical:
                if key in self.compounds:
                    raise ValueError("Molecule hash collision: " + key)
                self.compounds[key] = (label, f, z, graph)
                self.canonical[graph] = key
            remap[key] = self.canonical[graph]
        terms = [(remap.get(m, m), k, Fraction(q)) for m, k, q in item["terms"]]
        if ({k for _, k, _ in terms} != set(roles) or not item["proof"]
                or any(m in options or m not in self.compounds for m, _, _ in terms)):
            raise ValueError("Incomplete projected equation: " + rid)
        return terms

    def review(self, rid, name, raw, options, direct, ions, lane, previous, new_graphs, wildcards):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        mids = sorted({m for m, _, _ in terms if m in options})
        checks = {"structure": lambda: [m for m in mids if not options[m]],
                  "stoichiometry": lambda: balance([(*self.compounds[m][1:3], q) for m, _, q in terms]),
                  "compartment": lambda: sorted({k for _, k, _ in terms})}
        first = {"publisher": "structure", "stereo": "structure", "equivalence": "compartment"}.get(lane, lane)
        result = {key: checks[key]() for key in dict.fromkeys([first, *checks])}
        if result["stoichiometry"]:
            raise ValueError("Invalid R7 equation " + rid)
        if not mids:
            return "already_concrete", {}
        stats = Counter()
        # Old assignments are not re-labelled just because a new child exists.
        if not result["structure"] and any(m in new_graphs for m in mids):
            groups, values = _choices(mids, self.compounds, options)
            multi = sum(len(v) > 1 for v in values)
            if not all(values):
                stats["incompatible_membrane_identity"] += 1
            for choice in _assignments(groups, values):
                if not any(g in new_graphs.get(m, ()) for m, g in choice.items()):
                    continue
                ids = {m: self._member(m, g) for m, g in choice.items()}
                projected = [(ids.get(m, m), k, q) for m, k, q in terms]
                transfer = not multi and all((m, g) in direct for m, g in choice.items())
                reason = self.record(rid, name, "accession", choice, projected, {}, multi > 1, transfer)
                stats[reason] += 1
        for item in ions.get(rid, []):
            projected = self._projection(rid, item, result["compartment"], options)
            proof = item["proof"]
            choice = {r["source_id"]: r["mid"] for r in proof["substitutions"]}
            transfer = all("ionization" in r or (
                len(options[r["source_id"]]) == 1 and (r["source_id"], r["verified_member"]) in direct
            ) for r in proof["substitutions"])
            reason = self.record(rid, name, "ion", choice, projected, proof,
                                 proof["multi_ambiguous"], transfer)
            stats[reason] += 1
        for item in wildcards.get(rid, []):
            projected = self._projection(rid, item, result["compartment"], options)
            reason = self.record(rid, name, "wildcard", {"projection": item["terms"]},
                                 projected, item["proof"], False, False)
            stats[reason] += 1
        accepted = sum(stats[k] for k in ("identical", "proton_form", "new_instance"))
        status = "linked" if accepted else "previous_child" if previous else (
            "missing_member" if result["structure"] and not stats else "no_joint_identity")
        return status, dict(prior=previous, trials=dict(stats), missing=result["structure"])


def build_instances(db, states, groups, routes, extra, ions, wildcards):
    from .agd_variant_space import materialize

    previous = Counter(r for r, in db.execute("SELECT parent FROM expansion_instance"))
    with rdBase.BlockLogs():
        children = Variants(db, states)
        options, direct = options_for(db, children.compounds, states, extra)
        new_graphs = defaultdict(set)
        for mid, g in db.execute("""SELECT mid,smiles FROM variant_witness EXCEPT
                SELECT mid,smiles FROM expansion_molecule WHERE status='verified_member'"""):
            new_graphs[mid].add(g)
        rows = list(db.execute("SELECT id,name,terms FROM annotation_equation ORDER BY id"))
        if len(rows) != len(groups) or (ions.keys() | wildcards.keys()) - groups.keys():
            raise ValueError("Mismatched R7 evidence")
        for rid, name, raw in rows:
            profile = groups[rid]
            lane, prompt, _ = routes[profile]
            status, detail = children.review(rid, name, raw, options, direct, ions,
                                             lane, previous[rid], new_graphs, wildcards)
            db.execute("INSERT INTO variant_decision VALUES(?,?,?,?,?,?)",
                       (rid, profile, lane, prompt, status, dump(detail)))
    space = materialize(db, children.compounds, options, states)
    return dict(new_molecules=len(new_graphs), graphs=sum(map(len, new_graphs.values())),
                decisions=dict(db.execute("SELECT status,count(*) FROM variant_decision GROUP BY status")),
                trials=dict(db.execute("SELECT method||':'||relation,count(*) FROM variant_trial GROUP BY 1")),
                space=space)
