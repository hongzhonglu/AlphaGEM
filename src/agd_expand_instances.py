"""Link each weak R6 equation to distinct, source-backed structural instances."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from rdkit import rdBase

from .agd_expand_stereo import checked, refines
from .agd_fatty_collisions import _column, _proof
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check, _rows
from .agd_union_catalogue import Catalogue, _encode_key
from .agd_union_prepare import digest, dump
from .agd_union_route import route
from .plmsearch_pipeline import file_sha256


_MANIFEST = "7c8dc360dcd4bbbcb2cb807e182a0dbed81c53dcc5def6303a9039aa47c3bfe9"
_R3 = "outputs/agd-formula-recovery-20261217/AGD-v2.7-R3"
_R4 = "outputs/agd-evidence-rescue-20261217/AGD-v2.7-R4"
_R6 = "outputs/agd-annotation-union-20261220/AGD-v2.7-R6"
_MOLS = "33d4112e017259fbfdca953a3aad79903e62c50c3150ab74200898761add0804"


def inventory(root, db):
    path = _check(root / _R3 / "molecules.tsv", _MOLS)
    states = {r["metabolite_id"]: r["status"] for r in _rows(path)}
    for mid, in db.execute("""SELECT id FROM metabolite
            WHERE EXISTS(SELECT 1 FROM json_each(annotations,'$.cross_references."metanetx.chemical"')
                         WHERE value='MNXM01')"""):
        states[mid] = "abstract_pmf"
    groups = {}
    for rid, kind, part, ec, strict, raw in db.execute("""
            SELECT id,kind,partition,verified_scope_ec,strict_structure,terms FROM annotation_inventory"""):
        labels = {states.get(m, "ok") for m, k, q in json.loads(raw)} - {"ok"}
        if bool(labels) == bool(strict):
            raise ValueError("Structure audit differs from frozen R6: " + rid)
        groups[rid] = ", ".join([kind, part, "EC" if ec else "no scoped EC",
                                 "+".join(sorted(labels)) or "strict"])
    if len(groups) != 67184:
        raise ValueError("Expected complete R6 before expansion")
    return states, groups


def priorities(root, work, groups):
    scope = dict(release=_MANIFEST, evidence=digest(groups))
    return route(root, work / "qwen", scope, Counter(groups.values()))

_SCHEMA = """
CREATE TABLE expansion_molecule(
 mid TEXT NOT NULL REFERENCES annotation_compound,smiles TEXT NOT NULL,
 status TEXT NOT NULL,reason TEXT NOT NULL,evidence TEXT NOT NULL,
 PRIMARY KEY(mid,smiles)) WITHOUT ROWID;
CREATE TABLE expansion_decision(
 equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
 profile TEXT NOT NULL,priority TEXT NOT NULL,prompt_sha256 TEXT NOT NULL,
 status TEXT NOT NULL,detail TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE expansion_instance(
 parent TEXT REFERENCES annotation_equation,child TEXT REFERENCES annotation_equation,
 relation TEXT NOT NULL,substitutions TEXT,proof TEXT NOT NULL,
 PRIMARY KEY(parent,child,substitutions)) WITHOUT ROWID;
CREATE INDEX child_lookup ON expansion_instance(child);
DROP VIEW annotation_lookup;
CREATE VIEW annotation_lookup AS SELECT e.ec,e.equation_id,r.name,r.partition,r.kind,r.strict_structure,
 r.ez_ready,r.flux_id,r.terms,group_concat(DISTINCT e.basis) AS evidence,
 min(e.basis IN ('family','chain','r7_family','r7_chain','r7_structure')) AS inherited_only,
 min(e.normalization='unverified') AS unverified_only,
 (r.partition='metabolic' AND e.ec LIKE '7.%') AS scope_conflict
 FROM annotation_ec e JOIN annotation_equation r ON e.equation_id=r.id GROUP BY e.ec,e.equation_id;
"""


def initialize(db):
    db.executescript(_SCHEMA)


def evidence(root, db, work):
    from . import agd_expand_stereo as stereo
    from .agd_expand_witness import witnesses

    path = work / "stereo.json"
    code = file_sha256(Path(stereo.__file__))
    if not path.exists():
        found, pins = stereo.scan(root, db, root / _R3, root / _R4)
        tmp = path.with_suffix(".part")
        tmp.write_text(dump(dict(hits=found, pins=pins, code=code)))
        tmp.replace(path)
    data = json.loads(_check(path, "b8a29f85995b50da40e4715347b48ca9edd29a3b48946124fec3875a9ccb6bdb").read_bytes())
    if data["code"] != code:
        raise ValueError("Stereo search has changed")
    hits = witnesses(root, db)
    for m, items in data["hits"].items():
        hits.setdefault(m, []).extend(items)
    return hits


def _options(db, states, hits):
    from .agd_expand_witness import stereo_conflict

    options, totals = {}, Counter()
    for mid, name, f, z, old in db.execute("SELECT * FROM annotation_compound ORDER BY id"):
        reason = states.get(mid, "ok")
        if reason == "ok":
            continue
        by_graph = defaultdict(list)
        for row in hits.get(mid, []):
            by_graph[row["smiles"]].append(row)
        passing = []
        if not by_graph:
            db.execute("INSERT INTO expansion_molecule VALUES(?,?,?,?,?)",
                       (mid, "", "unresolved", reason, "[]"))
            totals["no_verified_member"] += 1
        for graph, rows in sorted(by_graph.items()):
            if (reason not in ("missing_smiles", "unspecified_stereo") or not graph
                    or checked(graph, f, z) != graph or old and not refines(old, graph)):
                raise ValueError("Incompatible identity evidence " + mid)
            # Missing records must have an explicit accession witness. In that
            # case the original graph constraint was checked in _select.
            if not old and any(not r["proof"].get("relation") for r in rows):
                raise ValueError("No source for missing structure " + mid)
            block = stereo_conflict(name, graph, old) if old else ""
            # Identical connectivity alone can equate unrelated sugar classes
            # or both sulfur configurations of a specifically named molecule.
            # Preserve that comparison, never assign its reaction or EC.
            if not any(r["proof"].get("relation") in
                       {"publisher", "r6_accession", "chebi_subclass", "reciprocal_seed_mnx"} for r in rows):
                block = block or "skeleton_without_identity"
            if not block:
                passing.append(graph)
            label = "conflict" if block else "verified_member"
            totals[label] += 1
            db.execute("INSERT INTO expansion_molecule VALUES(?,?,?,?,?)",
                       (mid, graph, label, block or reason, dump(rows)))
        options[mid] = passing
    return options, dict(totals, molecules=len(options), resolved=sum(map(bool, options.values())))


def _choices(mids, compounds, options):
    # The same projected solute on opposite sides of a membrane must have
    # the same structure. An unknown SMILES alone is never a shared identity.
    variables = defaultdict(list)
    for m in sorted(mids):
        variables[compounds[m][3] or ("missing", m)].append(m)
    values = [sorted(set.intersection(*(set(options[m]) for m in group))) for group in variables.values()]
    return list(variables.values()), values


def _assignments(groups, values):
    for choice in product(*values):
        yield {m: g for group, g in zip(groups, choice, strict=True) for m in group}

class Children(Catalogue):
    """Reuse R6 signatures, independent proton checking, and zero-bound annotations."""
    prefix = "V7"

    def __init__(self, db, states):
        self.db = db
        self.compounds = {mid: (n, f, z, g) for mid, n, f, z, g in db.execute(
            "SELECT * FROM annotation_compound ORDER BY id")}
        self.special = {mid for mid, status in states.items() if status == "abstract_pmf"}
        self.canonical = {}
        for m, (_, _, _, graph) in self.compounds.items():
            if graph and states.get(m, "ok") == "ok":
                self.canonical.setdefault(graph, m)
        self.used = set(self.compounds)
        self.lookup = dict(db.execute("SELECT chemical_key,id FROM annotation_equation WHERE strict_structure"))
        self.baseline = set(self.lookup.values())
        self._forms()

    def _member(self, old, g):
        if g not in self.canonical:
            mid = self.prefix + "m_" + digest(g)[:24]
            if mid in self.compounds:
                raise ValueError("Molecule hash collision")
            n, f, z, _ = self.compounds[old]
            self.compounds[mid] = (n + " [" + mid + "]", f, z, g)
            self.canonical[g] = mid
        return self.canonical[g]

    def _resolve(self, terms, multiple, name):
        key = signature([(self.compounds[m][3], k, q) for m, k, q in terms])
        if not key:
            return "collapsed_slots", None, {}
        sig = _encode_key(key)
        if sig in self.lookup:
            hit = self.lookup[sig]
            if multiple and hit not in self.baseline:
                return "requires_joint_evidence", None, {}
            return "identical", hit, {}
        for m, k, q in terms:
            self._register_graph(m)
        column = _column(terms, self.buckets)
        matches = {}
        if column:
            for rid, original in self.forms.get(column[0], ()):
                if multiple and rid not in self.baseline:
                    continue
                proof = _proof(column, original, self.graphs, self.spec)
                if proof:
                    matches[rid] = proof
        if len(matches) > 1:
            return "multiple_equivalents", None, matches
        if matches:
            rid, proof = next(iter(matches.items()))
            return "proton_form", rid, proof
        if multiple:
            return "requires_joint_evidence", None, {}
        rid = self.prefix + "r_" + sig[:24]
        self._put(rid, name + " [" + rid + "]", "derived", terms, True, True, sig)
        if column:
            self.forms[column[0]].append((rid, column))
        return "new_instance", rid, {}

    def generate(self, name, raw, options, lane):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        mids = {m for m, _, _ in terms if m in options}
        if not mids:
            return "already_concrete", {}, []
        # Routing alters the first check, never the conditions for accession.
        def chemistry():
            return sorted(m for m in mids if not options[m])

        def arithmetic():
            return balance([(*self.compounds[m][1:3], q) for m, _, q in terms])

        checks = {"structure": chemistry, "stoichiometry": arithmetic,
                  "compartment": lambda: _choices(mids, self.compounds, options)}
        first = {"publisher": "structure", "stereo": "structure", "equivalence": "compartment"}.get(lane, lane)
        results = {k: checks[k]() for k in dict.fromkeys([first, *checks])}
        if results["stoichiometry"]:
            raise ValueError("Unbalanced input equation")
        if results["structure"]:
            return "missing_member", dict(unresolved=results["structure"]), []
        groups, values = results["compartment"]
        if not all(values):
            return "incompatible_membrane_identity", dict(groups=groups), []
        multiple = sum(len(v) > 1 for v in values) > 1
        hits, blocked = [], Counter()
        for choice in _assignments(groups, values):
            selection = {mid: self._member(mid, g) for mid, g in choice.items()}
            projected = [(selection.get(m, m), k, q) for m, k, q in terms]
            if balance([(*self.compounds[m][1:3], q) for m, _, q in projected]):
                raise ValueError("Substitution changed the elemental ledger")
            relation, target, proof = self._resolve(projected, multiple, name)
            if target:
                hits.append((target, relation, dump(choice), dump(proof)))
            else:
                blocked[relation] += 1
        detail = dict(rejected=dict(blocked), variables=groups, child_count=len(hits))
        return ("expanded" if hits else "no_joint_identity"), detail, hits

def build_instances(db, states, groups, routes, evidence_rows):
    with rdBase.BlockLogs():
        options, info = _options(db, states, evidence_rows)
        children = Children(db, states)
        decisions, relations = Counter(), Counter()
        original = list(db.execute("SELECT id,name,terms FROM annotation_equation ORDER BY id"))
        if len(original) != len(groups):
            raise ValueError("Input equation count mismatch")
        for rid, name, raw in original:
            group = groups[rid]
            lane, prompt, digit = routes[group]
            result, detail, hits = children.generate(name, raw, options, lane)
            db.execute("INSERT INTO expansion_decision VALUES(?,?,?,?,?,?)",
                       (rid, group, lane, prompt, result, dump(detail)))
            decisions[result] += 1
            for target, relation, choice, proof in hits:
                db.execute("INSERT INTO expansion_instance VALUES(?,?,?,?,?)",
                           (rid, target, relation, choice, proof))
                relations[relation] += 1
    info_ec = inherit(db)
    return dict(molecules=info, decisions=dict(decisions), relations=dict(relations), ec=info_ec)


def inherit(db, *, variants=False):
    # Use the intersection over all labelled parents. A broader parent must
    # not contribute extra labels rejected by another, narrower parent.
    table = "variant_ec_link" if variants else "expansion_ec_link"
    basis = "r8_structure" if variants else "r7_structure"
    conditional = """WHEN EXISTS(SELECT 1 FROM annotation_equation r WHERE r.id=i.child
                            AND r.partition='transport') THEN 'requires_direct_transport_evidence'
                     WHEN NOT EXISTS(SELECT 1 FROM variant_trial t
                       WHERE t.parent=i.parent AND t.child=i.child AND t.transfer=1)
                     THEN 'no_direct_identity'
                     WHEN NOT EXISTS(SELECT 1 FROM variant_transfer_check c
                       WHERE c.parent=i.parent AND c.child=i.child AND c.ec=v.ec
                       AND c.decision='allow') THEN 'ca_not_verified'""" if variants else ""
    db.execute(f"""CREATE TABLE {table} AS
        WITH valid AS (SELECT equation_id,ec,inherited_only FROM annotation_lookup
                       WHERE NOT unverified_only AND NOT scope_conflict)
        SELECT DISTINCT i.parent,i.child,v.ec,
          CASE WHEN EXISTS (SELECT 1 FROM valid a WHERE a.equation_id=i.child AND a.ec=v.ec)
               THEN 'also_present'
               WHEN EXISTS (SELECT 1 FROM valid a WHERE a.equation_id=i.child)
               THEN 'different_ec_scope'
               WHEN v.inherited_only THEN 'no_cascade'
               {conditional}
               WHEN EXISTS (SELECT 1 FROM expansion_instance s JOIN valid b ON b.equation_id=s.parent
                            WHERE s.child=i.child AND s.parent!=i.parent
                            AND NOT EXISTS(SELECT 1 FROM valid u WHERE u.equation_id=s.parent AND u.ec=v.ec))
               THEN 'parent_scope_conflict' ELSE 'inherited' END AS decision
        FROM expansion_instance i JOIN valid v ON v.equation_id=i.parent""")
    db.execute(f"""INSERT OR IGNORE INTO annotation_ec
        SELECT child,ec,'{basis}',parent,ec,'inherited' FROM {table}
        WHERE decision='inherited'""")
    return dict(db.execute(f"SELECT decision,count(*) FROM {table} GROUP BY 1"))
