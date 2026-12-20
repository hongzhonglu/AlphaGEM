"""AGD R6 annotation universe. The flux catalogue and the evidence catalogue are distinct."""
from collections import Counter, defaultdict
from functools import lru_cache
from fractions import Fraction
import json
import re

from .agd_ec_coverage import normalize_ec_reason
from .agd_formula_join import balance, signature
from .agd_formula_trace import _rows
from .agd_union_prepare import digest, dump, lines, profile


_SCHEMA = """
CREATE TABLE annotation_equation(
 id TEXT PRIMARY KEY, name TEXT NOT NULL, partition TEXT NOT NULL, kind TEXT NOT NULL, terms TEXT NOT NULL,
 strict_structure INTEGER NOT NULL, ez_ready INTEGER NOT NULL, flux_id TEXT REFERENCES reaction,
 chemical_key TEXT NOT NULL UNIQUE,
 CHECK(kind IN ('open','closed','derived','fatty','imported')),
 CHECK((kind='open')=(flux_id IS NOT NULL)), CHECK(ez_ready=0 OR (partition='metabolic' AND strict_structure=1))
) WITHOUT ROWID;
CREATE TABLE annotation_alias(old_id TEXT PRIMARY KEY, equation_id TEXT NOT NULL REFERENCES annotation_equation,
 basis TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE annotation_compound(id TEXT PRIMARY KEY,name TEXT NOT NULL,formula TEXT NOT NULL,
 charge INTEGER NOT NULL,smiles TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE annotation_term(equation_id TEXT REFERENCES annotation_equation,slot INTEGER,
 mid TEXT NOT NULL REFERENCES annotation_compound,role INTEGER NOT NULL,q TEXT NOT NULL,
 PRIMARY KEY(equation_id,slot)) WITHOUT ROWID;
CREATE TABLE annotation_ec(equation_id TEXT REFERENCES annotation_equation,ec TEXT,
 basis TEXT,source_id TEXT,raw_ec TEXT,normalization TEXT NOT NULL,
 PRIMARY KEY(equation_id,ec,basis,source_id,raw_ec)) WITHOUT ROWID;
CREATE INDEX annotation_ec_lookup ON annotation_ec(ec,equation_id);
CREATE TABLE annotation_source(source TEXT,accession TEXT,packet TEXT NOT NULL,decision TEXT NOT NULL,
 equation_id TEXT REFERENCES annotation_equation,profile TEXT NOT NULL,priority TEXT NOT NULL,
 prompt_sha256 TEXT NOT NULL,detail TEXT NOT NULL,PRIMARY KEY(source,accession)) WITHOUT ROWID;
CREATE INDEX source_by_annotation ON annotation_source(equation_id);
CREATE TABLE annotation_molecule(source TEXT,accession TEXT,packet TEXT NOT NULL,graph TEXT NOT NULL,
 issue TEXT NOT NULL,PRIMARY KEY(source,accession)) WITHOUT ROWID;
CREATE TABLE annotation_reference(source TEXT,accession TEXT,namespace TEXT,external_id TEXT,
 PRIMARY KEY(source,accession,namespace,external_id),
 FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID;
CREATE INDEX annotation_ref_reverse ON annotation_reference(namespace,external_id);
CREATE VIEW annotation_lookup AS SELECT e.ec,e.equation_id,r.name,r.partition,r.kind,r.strict_structure,
 r.ez_ready,r.flux_id,r.terms,group_concat(DISTINCT e.basis) AS evidence,
 min(e.basis IN ('family','chain')) AS inherited_only,
 min(e.normalization='unverified') AS unverified_only,
 (r.partition='metabolic' AND e.ec LIKE '7.%') AS scope_conflict
 FROM annotation_ec e JOIN annotation_equation r ON e.equation_id=r.id GROUP BY e.ec,e.equation_id;
"""


def encode(terms):
    return [[m, k, str(n)] for m, k, n in terms]


def _encode_key(key):
    return digest(encode(key))


def _typed_terms(record):
    terms = record["terms"]
    roles = sorted({str(r) for _, r, _ in terms})
    if len(roles) > 5 or any(k in {"", "None", "?"} for k in roles):
        return "unresolved_compartments", []
    try:
        column = [(m, roles.index(str(k)), Fraction(q)) for m, k, q in terms]
    except (ValueError, ZeroDivisionError):
        return "variable_stoichiometry", []
    if {q > 0 for m, k, q in column} != {True, False} or any(not q for m, k, q in column):
        return "incomplete_equation", []
    if len({(m, k) for m, k, q in column}) != len(column):
        return "repeated_source_slot", []
    return "", column


def _scope(record):
    if record["issue"]:
        return record["issue"]
    if record["source"] in {"BiGG", "VMH"} and re.match(
            r"^(ATPM(?:_|$)|EX_|DM_|SK_|BIOMASS)", record["id"].removeprefix("R_").upper()):
        return "boundary_or_maintenance"
    if record["source"] == "MNX":
        refs = record["refs"]
        if record["id"] in {"EMPTY", "MNXR01", "MNXR02", "MNXR03"}:
            return "special_mnx_reference"
        labels = [x.removeprefix("R_").upper() for k in ("BiGG", "VMH") for x in refs.get(k, ())]
        if (labels and not (set(refs) - {"BiGG", "VMH", "MNX"})
                and all(x.startswith(("EX_", "DM_", "SK_", "BIOMASS", "ATPM")) for x in labels)):
            return "only_boundary_references"
    return ""


@lru_cache(maxsize=1024)
def _tautomer(a, b):
    """A pre-existing publisher link permits testing, never proves identity."""
    from rdkit import Chem, rdBase
    from rdkit.Chem.MolStandardize.rdMolStandardize import TautomerEnumerator

    with rdBase.BlockLogs():
        left, right = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
        if not left or not right or a == b:
            return None
        key = Chem.MolToInchiKey(left)
        if not key or key != Chem.MolToInchiKey(right):
            return None
        enum = TautomerEnumerator()
        enum.SetRemoveBondStereo(False)
        enum.SetRemoveSp3Stereo(False)
        def images(mol):
            return {Chem.MolToSmiles(t, isomericSmiles=True) for t in enum.Enumerate(mol)}

        forward = images(left)
        if b in forward:
            reverse = images(right)
            if a in reverse:
                return dict(key=key, forward=b, reverse=a, counts=[len(forward), len(reverse)])
        return None


class Catalogue:
    def __init__(self, db, r3, ix):
        self.db, self.ix = db, ix
        db.executescript(_SCHEMA)
        self.compounds, self.canonical, self.used = {}, {}, set()
        self.lookup, self.old, self.norm = {}, {}, {}
        self.special = set()
        self._base(r3)

    def _ec(self, rid, labels, basis, source):
        for label in set(labels):
            if not label:
                continue
            if label not in self.norm:
                self.norm[label] = normalize_ec_reason(self.ix, label)
            ec, reason = self.norm[label]
            if ec and (reason != "unverified" or basis == "frozen"):
                self.db.execute("INSERT OR IGNORE INTO annotation_ec VALUES(?,?,?,?,?,?)",
                                (rid, ec, basis, source, label, reason))

    def _key(self, terms):
        spec = self.compounds
        graphs = [("PMF" if m in self.special else spec[m][3] or "id:" + m, k, q) for m, k, q in terms]
        key = signature(graphs)
        if not key:
            raise ValueError("Duplicate chemical participant at the same site")
        return _encode_key(key)

    def _put(self, rid, name, kind, terms, strict, ready, key=None):
        key = key or self._key(terms)
        if key in self.lookup:
            return self.lookup[key]
        if balance([(self.compounds[m][1], self.compounds[m][2], q) for m, k, q in terms]):
            raise ValueError("Unbalanced evidence: " + rid)
        for m, k, n in terms:
            if m not in self.used:
                self.db.execute("INSERT INTO annotation_compound VALUES(?,?,?,?,?)", (m, *self.compounds[m]))
                self.used.add(m)
        transport = len({k for m, k, q in terms}) > 1
        self.db.execute("INSERT INTO annotation_equation VALUES(?,?,?,?,?,?,?,?,?)", (
            rid, name or rid, "transport" if transport else "metabolic", kind, dump(encode(terms)),
            int(strict), int(ready and not transport), rid if kind == "open" else None, key))
        self.db.executemany("INSERT INTO annotation_term VALUES(?,?,?,?,?)", [
            (rid, slot, m, k, str(q)) for slot, (m, k, q) in enumerate(terms)])
        self.lookup[key] = rid
        return rid

    def _alias(self, old, target, proof):
        self.old[old] = target
        self.db.execute("INSERT INTO annotation_alias VALUES(?,?,?)", (old, target, proof))

    def _base(self, r3):
        db = self.db
        graphs = {r["metabolite_id"]: (r["smiles"], r["status"])
                  for r in _rows(r3 / "molecules.tsv")}
        for m, name, f, z, refs in db.execute("""
                SELECT id,name,formula,charge,json_extract(annotations,'$.cross_references."metanetx.chemical"')
                FROM metabolite ORDER BY id"""):
            if "MNXM01" in json.loads(refs or "[]"):
                self.special.add(m)
            g, status = graphs.get(m, ("", ""))
            if f and z is not None:
                self.compounds[m] = name or m, f, int(z), g
                if status == "ok" and m not in self.special:
                    self.canonical.setdefault(g, m)
        for m, name, f, z, g in db.execute("SELECT id,name,formula,charge,smiles FROM fatty_compound"):
            self.compounds.setdefault(m, (name, f, z, g))
            if m not in self.special:
                self.canonical.setdefault(g, m)
        slots = defaultdict(list)
        for r, m, k, q in db.execute("""SELECT reaction_id,metabolite_id,role,coefficient
                FROM reaction_term ORDER BY reaction_id,slot"""):
            slots[r].append((m, k, Fraction(q)))
        aliases = dict(db.execute("SELECT alias_id,representative_id FROM pool_alias"))
        for rid, name, decision, strict, labels in db.execute("""
            SELECT id,name,decision,strict_structure,own_ec FROM reaction JOIN retention
            ON reaction_id=id WHERE decision IN ('open','closed','annotation')
            ORDER BY CASE decision WHEN 'open' THEN 1 WHEN 'closed' THEN 2 ELSE 3 END, id"""):
            if rid in aliases:
                continue
            terms = slots[rid]
            kind = "derived" if decision == "annotation" else decision
            key = None if strict else _encode_key(signature([("id:" + m, k, q) for m, k, q in terms]))
            # A force label (MNXM01) may be drawn as H+ but is not its structure.
            concrete = strict and not any(m in self.special for m, _, _ in terms)
            target = self._put(rid, name, kind, terms, concrete, concrete, key)
            self._alias(rid, target, "original" if target == rid else "same_column")
            if kind != "derived":
                self._ec(target, labels.split(";"), "own", rid)
        for old, representative in sorted(aliases.items()):
            self._alias(old, self.old[representative], "R5_pool_alias")
        for rid, ec, source in self.ix.execute("SELECT reaction_id,ec,basis FROM ec_specific"):
            self._ec(self.old[rid], [ec], "frozen", rid + ":" + source)
        for p, c, ec in db.execute("SELECT parent_id,child_id,ec FROM generic_ec"):
            if c in self.old:
                self._ec(self.old[c], [ec], "family", p)
        collisions = dict(db.execute("SELECT equation_id,native_id FROM fatty_collision"))
        for eid, raw in db.execute("SELECT id,terms FROM fatty_equation WHERE kind='structural_only'"):
            if eid in collisions and collisions[eid] in self.old:
                self._alias(eid, self.old[collisions[eid]], "R5_verified_proton_form")
            else:
                terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
                target = self._put(eid, eid, "fatty", terms, True, True)
                self._alias(eid, target, "R5_chain")
        for p, eid, source in db.execute("SELECT parent_id,equation_id,source_ec FROM fatty_instance"):
            if eid in self.old:
                self._ec(self.old[eid], source.split(";"), "chain", p)
        # R5 direct_link is a compound substitution proof, not EC inheritance.
        if db.execute("SELECT COUNT(*) FROM annotation_equation WHERE kind='open'").fetchone()[0] != 36518:
            raise ValueError("Attempt to collapse an R5 flux ID")

    def _register_graph(self, m):
        from .agd_fatty_collisions import _bucket

        if m not in self.graphs:
            _, f, z, g = self.compounds[m]
            self.graphs[m], self.spec[m] = g, (f, z)
            self.buckets[m] = _bucket(f, z)

    def _forms(self):
        from .agd_fatty_collisions import _column

        self.spec, self.graphs, self.buckets, self.forms = {}, {}, {}, defaultdict(list)
        for rid, raw in self.db.execute("SELECT id,terms FROM annotation_equation WHERE strict_structure=1"):
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            if any(m in self.special for m, k, q in terms):
                continue
            for m, k, q in terms:
                self._register_graph(m)
            column = _column(terms, self.buckets)
            if column:
                self.forms[column[0]].append((rid, column))

    def _atom(self, row, graph):
        if graph not in self.canonical:
            mid = "U6m_" + digest(graph)[:24]
            if mid in self.compounds:
                raise ValueError("Conflicting structure ID")
            self.compounds[mid] = row["name"] or mid, row["formula"], int(row["charge"]), graph
            self.canonical[graph] = mid
        return self.canonical[graph]

    def _assess(self, record, mapping, flags, priority):
        from .agd_fatty_collisions import _column, _proof

        source = record["source"]
        # Local routing only changes the first inspection. Every admission
        # must still pass source, participant, topology and arithmetic checks.
        def scope():
            return _scope(record) or ""

        def chemistry():
            return [(m, flags[source, m]) for m, k, q in record["terms"] if flags[source, m]]

        def topology():
            return _typed_terms(record)

        gates = {"publisher": scope, "structure": chemistry, "compartment": topology}
        first = {"stereo": "structure", "stoichiometry": "compartment",
                 "equivalence": "structure"}.get(priority, priority)
        checked = {name: gates[name]() for name in dict.fromkeys([first, *gates])}
        issue, parsed = checked["compartment"]
        gaps = checked["structure"]
        status = checked["publisher"] or issue
        if status or gaps:
            return status or "unresolved_compound", None, dict(gaps=gaps, term_issue=issue)
        terms = [(mapping[source, m], k, q) for m, k, q in parsed]
        if len({(m, k) for m, k, q in terms}) != len(terms):
            return "same_graph_same_role", None, {}
        delta = balance([(*self.compounds[m][1:3], q) for m, k, q in terms])
        if delta:
            return "unbalanced", None, dict(residual=delta)
        key = self._key(terms)
        detail = dict(projected=encode(terms), chemical_key=key)
        if key in self.lookup:
            return "exact", self.lookup[key], detail
        for m, k, q in terms:
            self._register_graph(m)
        column = _column(terms, self.buckets)
        matches = []
        prior = {self.old[r] for r in record.get("prior_targets", ()) if r in self.old}
        if column:
            for target, other in self.forms.get(column[0], ()):
                proof = _proof(column, other, self.graphs, self.spec,
                               alternate=_tautomer if target in prior else None)
                if proof:
                    matches.append((target, proof))
        if len(matches) > 1 and len(prior.intersection(r for r, _ in matches)) == 1:
            detail["alternatives"] = matches
            matches = [(r, p) for r, p in matches if r in prior]
        if len(matches) > 1:
            return "multiple_form_matches", None, dict(**detail, matches=matches)
        if matches:
            target, proof = matches[0]
            return "verified_form", target, dict(**detail, proof=proof)
        # An archived xref gives a check on a specific source projection, not
        # a second authority for manufacturing an undocumented new equation.
        if record.get("projection") or record.get("selected") == "xref":
            return "unconfirmed_projection", None, detail
        rid = "U6r_" + key[:24]
        self._put(rid, record["name"], "imported", terms, True, True, key)
        if column:
            self.forms[column[0]].append((rid, column))
        return "new_closed", rid, detail

    def ingest(self, path, proofs, routes):
        if not hasattr(self, "forms"):
            self._forms()
        mapping, flags = {}, {}
        db = self.db
        for row, (source, mid, graph, issue) in zip(
                lines(path / "compounds.jsonl"), lines(proofs), strict=True):
            if (row["source"], row["id"]) != (source, mid):
                raise ValueError("Misaligned structure proof")
            flags[source, mid] = issue
            if graph:
                mapping[source, mid] = self._atom(row, graph)
            db.execute("INSERT INTO annotation_molecule VALUES(?,?,?,?,?)",
                       (source, mid, dump(row), graph, issue))
        counts = defaultdict(Counter)
        for record in lines(path / "sources.jsonl"):
            source, sid = record["source"], record["id"]
            group = profile(record, flags)
            lane, prompt_hash, digit = routes[group]
            status, target, detail = self._assess(record, mapping, flags, lane)
            db.execute("INSERT INTO annotation_source VALUES(?,?,?,?,?,?,?,?,?)",
                       (source, sid, dump(record), status, target, group, lane, prompt_hash, dump(detail)))
            for dbname, ids in record["refs"].items():
                if not isinstance(ids, list):
                    raise ValueError("Non-list reference")
                db.executemany("INSERT OR IGNORE INTO annotation_reference VALUES(?,?,?,?)",
                               [(source, sid, dbname, str(ref)) for ref in ids])
            if source == "Rhea":
                db.executemany("INSERT OR IGNORE INTO annotation_reference VALUES(?,?,?,?)",
                               [(source, sid, "Rhea", a) for a in record["direction_aliases"]])
            counts[source][status] += 1
            if target:
                self._ec(target, record["ec"], "source_" + status, source + ":" + sid)
        return {source: dict(stats) for source, stats in counts.items()}
