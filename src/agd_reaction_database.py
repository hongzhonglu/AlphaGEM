"""Read the AGD master and prepare COBRA reactions for explicit model sites."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import json
import math
from pathlib import Path
import re
import sqlite3

from cobra import Metabolite, Reaction
from rdkit import Chem, rdBase

from .agd_native_identity import native_graph, resolve_native_identity
from .reaction_identity import ReactionIdentityIndex, composition_key, structure_conflict


@lru_cache(maxsize=16_384)
def _graph(smiles):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToSmiles(mol, isomericSmiles=True) if mol is not None else None


def _contradictory_structures(left, right):
    if structure_conflict(left, right):
        return True

    def graphs(node):
        values = (node.annotation or {}).get("smiles") or ()
        values = (values,) if isinstance(values, str) else values
        return {graph for value in values if isinstance(value, str) and (graph := _graph(value))}

    a, b = graphs(left), graphs(right)
    return bool(a and b and a.isdisjoint(b))


def _accessions(annotation, key):
    values = annotation.get(key) or ()
    values = (values,) if isinstance(values, str) else values
    return {str(value).casefold().removeprefix("chebi:" if key == "chebi" else "bigg.metabolite:")
            for value in values}


def _metabolite_prototype(source, site):
    mid = source["id"]
    # SQLite exposes REAL charges as floats. SBML FBC only accepts integers;
    # COBRA otherwise drops even a charge such as -1.0 during serialization.
    charge = source["charge"]
    if charge is not None:
        if type(charge) not in (int, float) or not math.isfinite(charge) or int(charge) != charge:
            raise ValueError(f"Nonintegral AGD charge: {mid}")
        charge = int(charge)
    node = Metabolite(model_id(mid, (site,)), formula=source["formula"], name=source["name"],
                      charge=charge, compartment=site)
    provenance = source["annotations"]
    native = provenance["source_members"][provenance["representative_legacy_id"]]["cross_references"]
    node.annotation = cobra_annotations("metabolite", provenance, native)
    return node


def model_id(base_id, sites):
    """Attach the model's site labels to a master ID or a reserved model alias."""
    if not re.fullmatch(r"AGD[mr]_\d+", base_id):
        raise ValueError(f"Invalid AGD base ID: {base_id}")
    sites = sorted(set(sites))
    if not sites or any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9]*(?:_[A-Za-z0-9]+)*", site) for site in sites):
        raise ValueError(f"Invalid model site labels: {sites}")
    return base_id + "_" + "_".join(sites)


def cobra_annotations(kind, metadata, original=None):
    """Retain standard COBRA cross references plus flat, interoperable provenance."""
    original = metadata["cross_references"] if original is None else original
    return {
        **original,
        f"alphagem.{'compound' if kind == 'metabolite' else 'reaction'}": metadata["canonical_id"],
        "alphagem.legacy_id": metadata["original_ids"],
        "alphagem.original_names": metadata["original_names"],
        "alphagem.source_databases": metadata["source_databases"],
        "alphagem.merged_source_databases": metadata["merged_source_databases"],
    }


def _native_interval(record, donor, scoped, role_to_site):
    """Convert the donor limits into AGD units using the signed whole column."""
    terms = {(t["metabolite_id"], role_to_site[t["role"]]): t["coefficient"]
             for t in record["terms"]}
    if not scoped or len(donor.metabolites) != len(terms):
        return None
    ratios = set()
    for node, coefficient in donor.metabolites.items():
        key = (scoped.get(node.id), node.compartment)
        if not coefficient or key not in terms:
            return None
        ratios.add(terms.pop(key) / Fraction(str(coefficient)))
    if terms or len(ratios) != 1 or 0 in ratios:
        return None
    # S_agd = scale * S_donor, so v_agd = v_donor / scale.
    scale = ratios.pop()
    if not all(math.isfinite(b) for b in donor.bounds):
        return None
    lo, hi = sorted(Fraction(str(b)) / scale for b in donor.bounds)
    lo, hi = max(lo, Fraction(str(record["lower_bound"]))), min(hi, Fraction(str(record["upper_bound"])))
    return (float(lo), float(hi)) if lo <= 0 <= hi and lo < hi else None


def _single_graph(node):
    values = node.annotation.get("smiles") or ()
    values = [values] if isinstance(values, str) else values
    graphs = {_graph(s) for s in values if isinstance(s, str)}
    return graphs.pop() if len(graphs) == 1 else None


def _graph_keys(node, namespace):
    """Compare connectivity, then stereochemistry when fully specified."""
    graph = _single_graph(node)
    if not graph and namespace:
        graph = native_graph(namespace, node)
    if graph:
        with rdBase.BlockLogs():
            mol = Chem.MolFromSmiles(graph)
        if mol and all(atom.GetAtomicNum() for atom in mol.GetAtoms()):
            complete = all(t.specified == Chem.StereoSpecified.Specified for t in Chem.FindPotentialStereo(mol))
            return Chem.MolToSmiles(mol, isomericSmiles=False), graph if complete else None
    return None, None


def _distinct_graphs(left, right, namespace):
    def inventory(terms):
        return [(m.compartment, composition_key(m), _graph_keys(m, namespace)) for m in terms]

    incoming, prior = inventory(left), inventory(right)
    for level in (0, 1):
        a = Counter((site, key, graphs[level]) for site, key, graphs in incoming)
        b = Counter((site, key, graphs[level]) for site, key, graphs in prior)
        needed = Counter()
        for (site, formula, graph), count in (a - b).items():
            if graph is not None:
                needed[site, formula, None] += count
        if not needed <= b:
            return True
    return False


def _possible_overlap(reaction, model, namespace=None):
    """Block unresolved equation aliases, not merely a shared ion or formula."""
    terms = list(reaction.metabolites)
    sites = Counter(m.compartment for m in terms)
    key = Counter((m.compartment, composition_key(m)) for m in terms)
    incoming_ids = {m.id for m in terms}
    for existing in model.reactions:
        if len(existing.metabolites) != len(terms):
            continue
        if Counter(m.compartment for m in existing.metabolites) != sites:
            continue
        prior = [(m.compartment, composition_key(m)) for m in existing.metabolites]
        known = Counter((site, c) for site, c in prior if c is not None)
        if known != key and not (known <= key and incoming_ids.intersection(m.id for m in existing.metabolites)):
            continue
        # Symbolic or incomplete formulae do not erase an observed charge.
        charges = Counter((m.compartment, m.charge) for m in existing.metabolites if m.charge is not None)
        if not charges <= Counter((m.compartment, m.charge) for m in terms):
            continue
        # Compare multiplicities in each formula/site bin. An unknown graph
        # can still cover one unmatched occurrence, never several at once.
        if known == key and _distinct_graphs(terms, existing.metabolites, namespace):
            continue
        return existing.id
    return None


class _MappedIdentityIndex(ReactionIdentityIndex):
    """Participant mapping has already resolved evidence. Compare actual model nodes."""

    def metabolite_key(self, metabolite):
        return "id", metabolite.id, metabolite.compartment or ""


@dataclass(frozen=True)
class PreparedReaction:
    status: str
    reaction: object = None
    reason: str = ""
    existing_ids: tuple = ()
    requested_in_existing_units: tuple = ()


class AGDReactionDatabase:
    """Use as a context manager. Preparing a candidate never mutates the input model."""

    def __init__(self, path):
        self.db = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
        self.db.row_factory = sqlite3.Row
        if self.db.execute("PRAGMA user_version").fetchone()[0] != 2:
            self.db.close()
            raise ValueError("Expected an AGD v2 master database")

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.db.close()

    def _get(self, table, identifier):
        row = self.db.execute(f"SELECT * FROM {table} WHERE id=?", (identifier,)).fetchone()
        if row is None:
            raise KeyError(identifier)
        result = dict(row)
        result["annotations"] = json.loads(result["annotations"])
        return result

    def get_metabolite(self, metabolite_id):
        record = self._get("metabolite", metabolite_id)
        if self._has_table("witness_name"):
            updated = self.db.execute("SELECT name FROM witness_name WHERE mid=?", (metabolite_id,)).fetchone()
            if updated:
                record["original_name"], record["name"] = record["name"], updated[0]
        return record

    def get_reaction(self, reaction_id):
        try:
            record = self._get("reaction", reaction_id)
        except KeyError:
            if not self._has_table("organic_catalogue_reaction"):
                raise
            record = self._get("organic_catalogue_reaction", reaction_id)
            record.update(partition="organic", role_count=1)
            record["terms"] = [
                {"slot": j, "metabolite_id": mid, "role": 0, "coefficient": Fraction(q)}
                for j, (mid, q) in enumerate(self.db.execute(
                    """SELECT metabolite_id,coefficient FROM organic_catalogue_term
                       WHERE reaction_id=? ORDER BY metabolite_id""", (reaction_id,)
                ))
            ]
            return record
        record["terms"] = [
            dict(row, coefficient=Fraction(row["coefficient"]))
            for row in self.db.execute(
                "SELECT slot,metabolite_id,role,coefficient FROM reaction_term WHERE reaction_id=? ORDER BY slot",
                (reaction_id,),
            )
        ]
        return record

    def _has_table(self, name):
        return self.db.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)
        ).fetchone() is not None

    def resolve_legacy(self, kind, identifier):
        """Resolve a previous canonical ID or original catalogue alias by exact spelling."""
        if kind not in ("reaction", "metabolite"):
            raise ValueError(f"Unknown AGD entity type: {kind}")
        row = self.db.execute(f"SELECT {kind}_id FROM id_transition WHERE previous_id=?", (identifier,)).fetchone()
        if row is None or row[0] is None:
            row = self.db.execute(f"SELECT {kind}_id FROM {kind}_alias WHERE legacy_id=?", (identifier,)).fetchone()
        if row is None and kind == "reaction" and self._has_table("organic_group_agd"):
            row = self.db.execute(
                "SELECT coalesce(organic_id,metabolic_id) FROM organic_group_agd WHERE source_group=?", (identifier,)
            ).fetchone()
        return row[0] if row else None

    def source_reactions(self, source, accession):
        """Retain evidence grades. A source link can point to several candidates."""
        return [
            dict(row) for row in self.db.execute(
                """SELECT reaction_id,legacy_id,relation FROM source_reaction
                   WHERE source=? AND source_id=? ORDER BY reaction_id,legacy_id,relation""",
                (source.casefold(), accession),
            )
        ]

    def find_by_ec(self, ec, *, include_annotation_only=True):
        """Return reactions tagged with a complete EC, including alternative assignments."""
        if not re.fullmatch(r"[1-7]\.\d+\.\d+\.\d+", ec):
            raise ValueError(f"Expected a complete EC number: {ec}")
        has_index = self._has_table("reaction_ec_evidence")
        lookup = (
            "r.id IN (SELECT reaction_id FROM reaction_accession WHERE namespace='ec' AND accession=?)"
            if has_index else """EXISTS (
                SELECT 1 FROM json_each(r.annotations, '$.cross_references."ec-code"') WHERE value=?)"""
        )
        rows = self.db.execute(
            f"""SELECT r.id AS reaction_id,r.name,r.partition,
                       coalesce(json_extract(r.annotations,'$.annotation_only'),0) AS annotation_only
                FROM reaction r WHERE {lookup}
                  AND (? OR NOT coalesce(json_extract(r.annotations,'$.annotation_only'),0))
                ORDER BY r.id""", (ec, include_annotation_only)
        )
        return [dict(row, annotation_only=bool(row["annotation_only"])) for row in rows]

    def find_annotation_equations(self, ec, *, partition=None, ez_only=False):
        """R6 EC evidence, including closed, derived and transport equations.

        The per-link eligible flag controls preparation only. Neither an EC
        nor an inherited label grants permission to insert a model reaction.
        """
        from .agd_union_interface import find_annotation_equations

        if not self._has_table("annotation_equation"):
            raise ValueError("Expected an AGD R6 annotation database")
        return find_annotation_equations(self.db, ec, partition=partition, ez_only=ez_only)

    def get_annotation_equation(self, equation_id):
        """Fetch R6 chemistry and EC evidence by canonical ID or retained alias."""
        from .agd_union_interface import get_annotation_equation

        if not self._has_table("annotation_equation"):
            raise ValueError("Expected an AGD R6 annotation database")
        return get_annotation_equation(self.db, equation_id)

    @staticmethod
    def _source_column(info, source, accession, key):
        """Keep publisher sites distinct from the anonymous AGD roles."""
        from .agd_ionic_assignments import _signature

        originals = info.get("originals", [info])
        records = [r for r in originals if (r["source"], r["accession"]) == (source, accession)]
        if len(records) != 1 or info["annotation_transfer"] or info["chemical_key"] != key:
            raise ValueError("Unverified primary source: " + accession)
        record, = records
        molecules = info["molecules"]
        if "slots" in record:
            molecules = {bid: molecules[mid] for mid, bid in record["slots"].items()}
        terms = record["terms"]
        signed = [[m, site, q, molecules[m]["graph"]] for m, site, q in terms]
        if (not (sig := _signature(signed)) or sig[1] != key
                or ("packet" in info and info["packet"]["terms"] != terms)
                or any(molecules[m].get("site", site) != site for m, site, q in terms)
                or (source == "BiGG" and any(not m.endswith("_" + site) for m, site, q in terms))):
            raise ValueError("Changed publisher slots: " + accession)
        return dict(source=source, accession=accession, terms=terms, molecules=molecules,
                    chemical_key=key, annotation_transfer=False)

    def _direct_receipt(self, table, source, accession, entry):
        from .agd_ionic_assignments import _signature

        p, i, replay_key, raw = entry
        row = self.db.execute("""SELECT r.chemical_key,r.detail FROM direct_receipt r
            JOIN replay_equation e ON e.id=r.parent AND e.strict_structure AND r.chemical_key=e.chemical_key
            WHERE r.parent=? AND r.ordinal=?""", (p, i)).fetchone()
        if not row:
            raise ValueError("Missing active source registration: " + p)
        key, data = row
        proof, registration = json.loads(raw), json.loads(data)
        original, replay = registration["terms"], registration["replay_terms"]
        origin = dict(table=table, source=source, accession=accession, ordinal=i)
        match = proof.get("match", "exact_column")
        if table == "direct_parent" and (proof["replay_chemical_key"] != replay_key
                                         or sorted(proof["original_terms"]) != sorted(original)
                                         or (match == "reversible_ionic" and not proof.get("ledger"))):
            raise ValueError("Changed parent form: " + accession)
        if (origin not in registration["originals"] or proof["annotation_transfer"]
                or registration["replay_key"] != replay_key or sorted(proof["terms"]) != sorted(replay)
                or proof.get("source_chemical_key", proof.get("chemical_key")) != key
                or (key != replay_key) != (match == "reversible_ionic")
                or not (a := _signature(original)) or a[1] != key
                or not (b := _signature(replay)) or b[1] != replay_key):
            raise ValueError("Conflicting source and replay drawings: " + accession)
        return dict(parent=p, ordinal=i, match=match, chemical_key=key, terms=original,
                    replay_key=replay_key, replay_terms=replay, substitutions=registration["changes"],
                    originals=registration["originals"], ledger=proof.get("ledger"), annotation_transfer=False)

    def _direct_source_review(self, source, accession, recovery):
        """A VMH projection can point to an original, never replace or corroborate one."""
        if source == "BiGG":
            row = self.db.execute("""SELECT s.decision,s.detail,x.detail FROM direct_parent_source s
                JOIN direct_xml x USING(accession) WHERE s.accession=?""", (accession,)).fetchone()
            if row:
                state, report, raw = row
                review = json.loads(report)
                recovery["direct_review"] = dict(decision=state, detail=review)
                if state != "verified_drawing":
                    return None, state
                entries = list(self.db.execute("""SELECT parent,ordinal,chemical_key,detail FROM direct_parent
                    WHERE accession=? AND source='BiGG' AND decision='verified_drawing' AND child IS NULL""",
                                               (accession,)))
                expected = review["parent"], review["ordinal"], review["chemical_key"]
                if len(entries) != 1 or entries[0][:3] != expected:
                    raise ValueError("Conflicting XML registration: " + accession)
                receipt = self._direct_receipt("direct_parent", source, accession, entries[0])
                key = receipt["chemical_key"]
                if review["source_chemical_key"] != key or review["match"] != receipt["match"]:
                    raise ValueError("Changed XML form: " + accession)
                recovery["original"] = self._source_column(json.loads(raw), source, accession, key)
                recovery["recovery"] = receipt
                return receipt["parent"], "verified_original_drawing"

        rows = list(self.db.execute("""SELECT parent,ordinal,chemical_key,detail,source,accession,child,decision
            FROM direct_original WHERE (source=? AND accession=?) OR
            (json_extract(detail,'$.via[0]')=? AND json_extract(detail,'$.via[1]')=?)
            ORDER BY parent,ordinal""", (source, accession, source, accession)))
        if not rows:
            return None, None
        reviews, primaries, related = [], [], []
        for p, i, key, raw, src, code, child, state in rows:
            info = json.loads(raw)
            via = info.get("via")
            reviews.append(dict(parent=p, ordinal=i, decision=state, via=via))
            if state == "registered" and via and via[0] == "VMH":
                link = self.db.execute("""SELECT a.proof,r.detail FROM direct_added a JOIN direct_receipt r
                    ON a.child=r.parent JOIN replay_equation e ON e.id=r.parent AND e.strict_structure
                    WHERE a.parent=? AND a.child=? AND r.chemical_key=? AND e.chemical_key=r.chemical_key
                    AND a.relation='r20_original'""", (p, child, key)).fetchone()
                proof, anchor = map(json.loads, link) if link else ({}, {})
                if (proof.get("ordinal") != i or proof["chemical_key"] != key or proof["terms"] != info["terms"]
                        or not any(r["source"] == src and r["accession"] == code
                                   for r in anchor["originals"])):
                    raise ValueError("Unanchored projection: " + code)
                related.append(dict(parent=p, child=child, relation="r20_original", via=via,
                                    independent=False))
            elif state == "verified_drawing":
                if child or not via or via[0] != "BiGG":
                    raise ValueError("Missing BiGG primary: " + code)
                receipt = self._direct_receipt("direct_original", src, code, (p, i, key, raw))
                primaries.append((receipt, self._source_column(info, source, accession, key)))
        recovery["direct_reviews"] = reviews
        if related:
            recovery["related_recoveries"] = related
        if not primaries:
            return None, "related_projection" if related else reviews[0]["decision"]
        if len(primaries) != 1 or any(r["child"] != primaries[0][0]["parent"] for r in related):
            raise ValueError("Ambiguous primary: " + accession)
        recovery["recovery"], recovery["original"] = primaries[0]
        return recovery["recovery"]["parent"], "verified_original_drawing"

    def find_source_annotations(self, source, accession):
        """Resolve a verified original equation, even when it has no EC.

        A historical accession alone is not proof of equation identity.
        Children are structural instances, not asserted source synonyms.
        R20 keeps publisher sites in original, and original and replayed
        drawings in recovery. A projected relation does not grant an equation.
        """
        if not self._has_table("expansion_instance"):
            raise ValueError("Expected the AGD R7 evidence release")
        row = self.db.execute("""SELECT equation_id,decision FROM annotation_source
            WHERE source=? AND accession=?""", (source, accession)).fetchone()
        direct = source in ("Human-GEM", "BiGG", "VMH") and self._has_table("direct_receipt")
        if row is None and not (direct and source == "Human-GEM"):
            raise KeyError((source, accession))
        target, decision = row if row is not None else (None, None)
        if not target and self._has_table("recovery_registration"):
            recovered = self.db.execute("""SELECT child FROM recovery_registration
                WHERE source=? AND accession=? AND decision='new_instance'""", (source, accession)).fetchone()
            if recovered:
                target, decision = recovered[0], "recovered_primary"
        if not target and self._has_table("boundary_original"):
            original = self.db.execute("""SELECT equation_id FROM boundary_original
                WHERE source=? AND accession=?""", (source, accession)).fetchone()
            if original:
                target, decision = original[0], "symmetric_primary"
        if not target and self._has_table("witness_registration"):
            original = self.db.execute("""SELECT child FROM witness_registration
                WHERE source=? AND accession=? AND decision='new_instance'""", (source, accession)).fetchone()
            if original:
                target, decision = original[0], "verified_full_column"
        if not target and self._has_table("domain_original"):
            original = self.db.execute("""SELECT equation_id FROM domain_original
                WHERE source=? AND accession=?""", (source, accession)).fetchone()
            if original:
                target, decision = original[0], "verified_original_drawing"
        recovery = {}
        if source == "SABIO-RK" and self._has_table("alternative_review"):
            trials = [dict(equation_id=rid, ec=ec, decision=state, eligible=bool(ready),
                           source_synonym=False, detail=json.loads(raw))
                      for rid, ec, state, ready, raw in self.db.execute("""
                          SELECT equation_id,ec,decision,ready,detail FROM alternative_review
                          WHERE sabio=? ORDER BY 1,2""", (accession,))]
            if trials:
                recovery["alternative_reviews"] = trials
        if source == "KEGG" and self._has_table("clause_kegg"):
            linked = [dict(parent=p, equation_id=rid, ec=ec, decision=state,
                           approved=bool(approved), eligible=bool(ready), source_synonym=False)
                      for p, rid, ec, state, approved, ready in self.db.execute("""
                          SELECT k.parent,k.equation_id,k.ec,k.decision,g.ec IS NOT NULL,g.ready
                          FROM clause_kegg k LEFT JOIN clause_grant g USING(equation_id,ec)
                          WHERE k.accession=? ORDER BY 1,3""", (accession,))]
            if linked:
                recovery["clause_reviews"] = linked
        if source == "Rhea" and self._has_table("acid_scope"):
            members = [dict(equation_id=rid, ec=ec, basis=json.loads(raw)["basis"],
                            eligible=bool(ready), source_synonym=False)
                       for rid, ec, ready, raw in self.db.execute("""
                           SELECT s.equation_id,s.ec,l.ready,l.evidence FROM acid_scope s
                           JOIN acid_label l USING(equation_id,ec) WHERE s.accession=?
                           AND s.decision='registered' ORDER BY 1,2""", (accession,))]
            if members:
                recovery["related_ionic_members"] = members
        if self._has_table("paired_source"):
            for field in ("clause_reviews", "related_ionic_members"):
                for item in recovery.get(field, ()):
                    veto = self.db.execute("""SELECT detail FROM paired_withheld
                        WHERE equation_id=? AND ec=?""", (item["equation_id"], item["ec"])).fetchone()
                    if veto:
                        item.update(prior=dict(item), decision="terminal_bond_conflict",
                                    approved=False, eligible=False, reason=json.loads(veto[0]))
            if source == "Rhea":
                info = self.db.execute("SELECT detail FROM paired_source WHERE accession=?", (accession,)).fetchone()
                if info:
                    recovery["paired_review"] = json.loads(info[0])
                    recovery["paired_instances"] = [
                        dict(equation=self.get_annotation_equation(eid), decision=state,
                             proof=json.loads(raw), n=n, source_synonym=False)
                        for n, eid, state, raw in self.db.execute("""SELECT n,equation_id,decision,detail
                            FROM paired_trial WHERE accession=? ORDER BY n,chemical_key""", (accession,))]
                    recovery["paired_hypotheses"] = [
                        dict(id=h, evidence=json.loads(raw), eligible=False, source_synonym=False)
                        for h, raw in self.db.execute("""SELECT id,detail FROM paired_hypothesis
                            WHERE accession=? ORDER BY id""", (accession,))]
        if source == "Rhea" and self._has_table("parent_review"):
            for field, column in (("parent_reviews", "accession"), ("subclass_reviews", "parent")):
                rows = [dict(equation_id=rid, accession=code, parent=parent or None, decision=state,
                             proof=json.loads(raw), source_synonym=False)
                        for rid, code, parent, state, raw in self.db.execute(
                            f"""SELECT equation_id,accession,parent,decision,detail FROM parent_review
                                WHERE {column}=? ORDER BY accession,equation_id,parent""", (accession,))]
                if rows:
                    recovery[field] = rows
        if source == "Rhea" and self._has_table("class_review"):
            reviews = "all_class_reviews" if self._has_table("supplement_review") else "class_review"
            edges = [dict(equation_id=rid, accession=code, parent=parent, ec=ec, decision=state,
                          proof=json.loads(raw), source_synonym=False)
                     for rid, code, parent, ec, state, raw in self.db.execute(
                         f"""SELECT * FROM {reviews} WHERE accession=? OR parent=?
                            ORDER BY accession,parent,equation_id,ec,json_extract(detail,'$.release')""",
                         (accession, accession))]
            if edges:
                recovery["class_reviews"] = edges
        if source == "Rhea" and self._has_table("relative_source"):
            info = self.db.execute("SELECT detail FROM relative_source WHERE accession=?", (accession,)).fetchone()
            if info:
                recovery["relative_review"] = json.loads(info[0])
                recovery["relative_instances"] = [
                    dict(equation=self.get_annotation_equation(eid), decision=state,
                         proof=json.loads(raw), n=n, source_synonym=False, physical_compartments_assigned=False)
                    for n, eid, state, raw in self.db.execute("""SELECT n,equation_id,decision,detail
                        FROM relative_trial WHERE accession=? ORDER BY n,chemical_key""", (accession,))]
        if source == "Rhea" and self._has_table("cross_transport"):
            checks = []
            for rid, ec, state, raw in self.db.execute("""SELECT equation_id,ec,decision,detail
                    FROM cross_transport WHERE accession=? ORDER BY equation_id,ec""", (accession,)):
                proof = json.loads(raw)
                checks.append(dict(equation_id=rid, ec=ec, decision=state, roles=proof["roles"],
                                   physical_compartments_assigned=False, direction=None))
            if checks:
                recovery["relative_transport"] = checks
                registered = {i["equation_id"] for i in checks if i["decision"] == "registered"}
                if not target and len(registered) == 1:
                    target, = registered
                    recovery["prior_decision"] = decision
                    decision = "relative_transport"
        if not target and source == "BiGG" and self._has_table("cross_bigg_source"):
            sources = "direct_source" if direct else "cross_source"
            result = self.db.execute(f"""SELECT c.child,c.detail,e.chemical_key FROM {sources} c
                JOIN replay_equation e ON c.child=e.id WHERE c.accession=? AND e.strict_structure""",
                                     (accession,)).fetchone()
            if result:
                target, raw, key = result
                info = json.loads(raw)
                if (info["chemical_key"] != key or info["accession"] != accession or info["source"] != source):
                    raise ValueError("BiGG signature or source changed: " + accession)
                old = info["packet"]["prior_targets"]
                recovery["original"] = dict(prior_decision=decision, prior_targets=old,
                                            changed_target=bool(old and target not in old),
                                            chemical_key=key, crossed=info["crossed"])
                if direct and "previous_missing" in info:
                    recovery["original"].update(self._source_column(info, source, accession, key))
                decision = "verified_bigg_column"
            elif self._has_table("cross_drawing"):
                drawing = self.db.execute("""SELECT chemical_key,decision,detail
                    FROM cross_drawing WHERE accession=?""", (accession,)).fetchone()
                if drawing:
                    key, state, raw = drawing
                    data = json.loads(raw)
                    if (data["registered"] or data["annotation_transfer"] or data["chemical_key"] != key
                            or data["accession"] != accession or data["source"] != source):
                        raise ValueError("Conflicting unregistered drawing: " + accession)
                    recovery["drawing"] = dict(id="BiGG:" + key, decision=state, **data)
                    if self._has_table("broad_receipt"):
                        receipt = self.db.execute("""SELECT r.parent,r.ordinal,r.chemical_key,r.detail,b.detail
                            FROM broad_match b JOIN broad_receipt r USING(parent,ordinal,chemical_key)
                            JOIN replay_equation e ON e.id=r.parent AND e.chemical_key=r.chemical_key
                            WHERE b.source=? AND b.accession=? AND b.decision='verified_drawing'
                            AND e.strict_structure""", (source, accession)).fetchone()
                        if receipt:
                            target, ordinal, known, proof, match = receipt
                            proof, match = json.loads(proof), json.loads(match)
                            if (known != key or accession not in proof["originals"]
                                    or match["source_chemical_key"] != key or match["annotation_transfer"]
                                    or sorted(match["terms"]) != sorted(proof["terms"])):
                                raise ValueError("Invalid indexed original: " + accession)
                            recovery["prior_drawing"] = recovery.pop("drawing")
                            recovery["original"] = self._source_column(dict(data, originals=[data]),
                                                                       source, accession, key)
                            recovery["recovery"] = dict(parent=target, ordinal=int(ordinal),
                                                        chemical_key=key, terms=proof["terms"], match=match)
                            decision = "verified_original_drawing"
        if not target and source == "ModelSEED" and self._has_table("broad_added"):
            row = self.db.execute("""SELECT b.parent,b.child,b.proof,e.chemical_key FROM broad_added b
                JOIN replay_equation e ON b.child=e.id JOIN annotation_origin o ON o.prior_id=b.parent
                WHERE o.source=? AND o.accession=? AND e.strict_structure AND b.relation='r21_projected_origin'
                AND EXISTS(SELECT 1 FROM json_each(b.proof,'$.originals') j
                           WHERE json_extract(j.value,'$.accession')=?)""", (source, accession, accession)).fetchone()
            if row:
                target, child, raw, key = row
                proof = json.loads(raw)
                if proof["chemical_key"] != key:
                    raise ValueError("Invalid projected origin: " + accession)
                recovery["recovery"] = dict(parent=target, child=child, prior_decision=decision, **proof)
                decision = "verified_structural_instance"
        if not target and self._has_table("acid_added"):
            record = self.db.execute("""SELECT a.parent,a.child,a.proof,o.source_chemical_key,e.chemical_key
                FROM acid_original o JOIN acid_added a USING(parent)
                JOIN replay_equation e ON a.child=e.id WHERE o.source=? AND o.accession=?
                AND o.decision IN ('registered','verified_normalization') AND e.strict_structure""",
                                     (source, accession)).fetchone()
            if record:
                from .agd_ionic_assignments import _signature

                target, child, raw, acid, ion = record
                proof = json.loads(raw)
                if ((proof["source"], proof["accession"]) != (source, accession) or acid == ion
                        or _signature(proof["original_terms"])[1] != acid
                        or _signature(proof["registered_terms"])[1] != ion
                        or proof["source_chemical_key"] != acid or proof["chemical_key"] != ion):
                    raise ValueError("Changed acid origin: " + accession)
                recovery["recovery"] = dict(parent=target, child=child, prior_decision=decision, **proof)
                decision = "verified_ionic_instance"
        if not target and self._has_table("finite_missing_trial"):
            from .agd_finite_original import source_recovery

            match = source_recovery(self.db, source, accession)
            if match:
                recovery["recovery"] = dict(match, prior_decision=decision)
                target = match["parent"]
                decision = "verified_original_drawing" if match["child"] is None else "verified_structural_instance"
            else:
                # Locate supporting families even if this particular accession
                # is not a verified synonym of any registered molecule.
                related = [dict(parent=p, child=c, relation=rel) for p, c, rel in self.db.execute("""
                    SELECT l.parent,l.child,l.relation FROM annotation_origin a
                    JOIN replay_active_instance l ON l.parent=a.prior_id WHERE a.source=? AND a.accession=?
                    AND l.relation IN ('r18_missing_form','r18_finite_family','r18_withdrawn_form',
                                       'r19_bigg','r19_family')
                    ORDER BY 1,2""", (source, accession))]
                if related:
                    recovery["related_recoveries"] = related
        if not target and direct:
            target, state = self._direct_source_review(source, accession, recovery)
            if state:
                if decision is not None:
                    recovery["prior_decision"] = decision
                decision = state
            elif row is None:
                raise KeyError((source, accession))
        if source == "Rhea" and self._has_table("unlabelled_family"):
            matches = self.find_unlabelled_equations(master=accession)
            if matches:
                recovery["unlabelled_members"] = matches
        return dict(source=source, accession=accession, decision=decision,
                    equation=self.get_annotation_equation(target) if target else None,
                    instances=self.find_structural_instances(target) if target else [], **recovery)

    def find_unlabelled_equations(self, *, equation_id=None, metabolite_id=None, smiles=None,
                                  master=None, partition=None):
        """R36 exact lookups, independent of EC. These are not direction or activity calls.

        An origin lacks an in-scope EC. Its separately registered strict child
        can have its own EC. Never transfer that EC to the origin. SMILES use the
        canonical isomeric form as stored, without protonation or tautomer edits.
        """
        if not self._has_table("unlabelled_route"):
            raise ValueError("Expected an AGD R36 structural index")
        if not any((equation_id, metabolite_id, smiles, master)):
            raise ValueError("Provide an equation, metabolite, exact SMILES or a Rhea master")
        if partition not in (None, "metabolic", "transport"):
            raise ValueError("Unknown partition")
        filters, params = [], []
        if equation_id is not None:
            filters.append("u.origin=?")
            params.append(equation_id)
        if partition is not None:
            filters.append("u.partition=?")
            params.append(partition)
        if master is not None:
            filters.append("u.member IN (SELECT member FROM unlabelled_family WHERE master=?)")
            params.append(str(master))
        if metabolite_id is not None or smiles is not None:
            where = []
            for field, value in (("mid", metabolite_id), ("smiles", smiles)):
                if value is not None:
                    where.append(field + "=?")
                    params.append(value)
            filters.append("u.member IN (SELECT member FROM unlabelled_term WHERE " + " AND ".join(where) + ")")
        sql = """SELECT u.origin,u.member,u.partition,u.relation,o.structure
                 FROM unlabelled_route u JOIN acid_outcome o ON o.id=u.origin WHERE """
        result = []
        for origin, member, part, relation, state in self.db.execute(
                sql + " AND ".join(filters) + " ORDER BY u.origin,u.member", params):
            families = [dict(master=code, family=family, evidence=json.loads(raw))
                        for code, family, raw in self.db.execute(
                            "SELECT master,family,detail FROM unlabelled_family WHERE member=? ORDER BY master",
                            (member,))]
            result.append(dict(origin=origin, member=member or None, partition=part, relation=relation,
                               structure=state, classes=families, ec_transfer=False, direction_inferred=False,
                               specific_activity_inferred=False))
        return result

    def find_structural_instances(self, equation_id):
        """Return R7 concrete children with their substitution evidence."""
        if not self._has_table("expansion_instance"):
            raise ValueError("Expected the AGD R7 evidence release")
        parent = self.get_annotation_equation(equation_id)["equation_id"]
        links = "replay_active_instance" if self._has_table("replay_space") else "expansion_instance"
        return [dict(parent=parent, equation=self.get_annotation_equation(child),
                     relation=relation, substitutions=json.loads(change), proof=json.loads(proof))
                for child, relation, change, proof in self.db.execute(f"""
                    SELECT child,relation,substitutions,proof FROM {links}
                    WHERE parent=? ORDER BY child,substitutions""", (parent,))]

    def structural_assignments(self, equation_id, *, start=0, limit=100, historical=False):
        """Inspect current combinations. historical=True returns original R8 addresses."""
        from .agd_variant_space import variants

        if not self._has_table("variant_space"):
            raise ValueError("Expected the AGD R8 structural audit")
        parent = self.get_annotation_equation(equation_id)["equation_id"]
        if not historical and self._has_table("replay_space") and self.db.execute(
                "SELECT 1 FROM replay_space WHERE parent=?", (parent,)).fetchone():
            from .agd_replay_assignments import page
            return page(self.db, parent, start, limit)
        return variants(self.db, parent, start, limit)

    def annotation_sides(self, equation_id):
        """Inspect both sides independently. The sign is not an assay direction."""
        from .agd_expand_sides import get_sides

        if not self._has_table("expansion_side"):
            raise ValueError("Expected the AGD R7 evidence release")
        return get_sides(self.db, self.get_annotation_equation(equation_id)["equation_id"])

    def source_reconciliation(self, equation_id):
        """Inspect R9 decisions, including rejected assignments and source-only alternatives."""
        if not self._has_table("reconcile_decision"):
            raise ValueError("Expected the AGD R9 source reconciliation")
        rid = self.get_annotation_equation(equation_id)["equation_id"]
        decision = self.db.execute("SELECT decision,detail FROM reconcile_decision WHERE equation_id=?",
                                   (rid,)).fetchone()
        if not decision and self._has_table("acid_equation") and self.db.execute(
                "SELECT 1 FROM acid_equation WHERE id=?", (rid,)).fetchone():
            raise KeyError("Ionic instance is outside the R9 snapshot: " + rid)
        if not decision and self._has_table("paired_equation") and self.db.execute(
                "SELECT 1 FROM paired_equation WHERE id=?", (rid,)).fetchone():
            raise KeyError("Paired instance is outside the R9 snapshot: " + rid)
        if not decision and self._has_table("relative_equation") and self.db.execute(
                "SELECT 1 FROM relative_equation WHERE id=?", (rid,)).fetchone():
            raise KeyError("Relative instance is outside the R9 snapshot: " + rid)
        trials = [dict(method=method, changes=json.loads(changes), child=child, decision=label,
                       detail=json.loads(raw)) for method, changes, child, label, raw in self.db.execute(
            """SELECT method,changes,child,decision,detail FROM reconcile_trial
               WHERE parent=? ORDER BY method,changes""", (rid,))]
        reviews = [dict(ec=ec, decision=label, detail=json.loads(raw))
                   for ec, label, raw in self.db.execute(
                       "SELECT ec,decision,detail FROM reconcile_ec WHERE equation_id=? ORDER BY ec", (rid,))]
        activities = [dict(ec=ec, source=source, proof=json.loads(raw))
                      for ec, source, raw in self.db.execute(
                          "SELECT ec,source_id,detail FROM reconcile_activity WHERE equation_id=? ORDER BY ec,source_id",
                          (rid,))]
        split = [dict(previous=previous, successor=ec, decision=label, checks=json.loads(raw))
                 for previous, ec, label, raw in self.db.execute(
                     """SELECT previous_ec,successor,decision,detail FROM reconcile_split
                         WHERE equation_id=? ORDER BY previous_ec,successor""", (rid,))]
        chemical = self.db.execute("SELECT decision,detail FROM reconcile_inorganic_equation WHERE parent=?",
                                   (rid,)).fetchone()
        return dict(equation_id=rid, decision=decision[0] if decision else "r9_new_instance",
                    detail=json.loads(decision[1]) if decision else {}, trials=trials,
                    ec_reviews=reviews, verified_activities=activities, split_checks=split,
                    inorganic=dict(decision=chemical[0], detail=json.loads(chemical[1])) if chemical else None)

    def ionic_reconciliation(self, equation_id):
        """Return the R10 joint checks without treating a parent as its own child."""
        if not self._has_table("ionic_decision"):
            raise ValueError("Expected the AGD R10 source audit")
        rid = self.get_annotation_equation(equation_id)["equation_id"]
        row = self.db.execute("SELECT decision,detail FROM ionic_decision WHERE parent=?", (rid,)).fetchone()
        if row is None:
            raise KeyError("Not an unresolved R9 parent: " + rid)
        trials = [dict(target=target, decision=decision, detail=json.loads(detail))
                  for target, decision, detail in self.db.execute(
                      "SELECT target,decision,detail FROM ionic_trial WHERE parent=? ORDER BY target", (rid,))]
        form = self.db.execute("SELECT decision,detail FROM ionic_phosphate WHERE parent=?", (rid,)).fetchone()
        return dict(parent=rid, decision=row[0], detail=json.loads(row[1]), trials=trials,
                    phosphate=dict(decision=form[0], detail=json.loads(form[1])) if form else None)

    def alternative_assignments(self, equation_id, *, start=0, limit=100, historical=False):
        """Read separately numbered structural hypotheses, not EC or activity evidence."""
        from .agd_ionic_assignments import page

        if not self._has_table("ionic_assignment"):
            raise ValueError("Expected the AGD R10 assignment ledger")
        rid = self.get_annotation_equation(equation_id)["equation_id"]
        if not historical and self._has_table("replay_space"):
            from .agd_replay_assignments import page as replay_page
            return replay_page(self.db, rid, start, limit)
        return page(self.db, rid, start=start, limit=limit)

    def annotation_decision(self, equation_id):
        """Return the current resolution, EC scope and exact blocker from R14 onwards."""
        if not self._has_table("boundary_outcome"):
            raise ValueError("Expected an AGD R14 decision ledger")
        equation = self.get_annotation_equation(equation_id)
        rid = equation["equation_id"]
        snapshots = ("acid_outcome", "broad_outcome", "direct_outcome", "cross_outcome", "finite_outcome",
                     "original_outcome", "domain_outcome",
                     "witness_outcome", "boundary_outcome")
        table = next(t for t in snapshots if self._has_table(t))
        row = self.db.execute(f"SELECT * FROM {table} WHERE id=?", (rid,))
        result = dict(zip((v[0] for v in row.description), row.fetchone(), strict=True))
        result["detail"] = json.loads(result["detail"])
        if not result.get("ec") and self._has_table("unlabelled_route"):
            result["unlabelled_routes"] = self.find_unlabelled_equations(equation_id=rid)
        if "conditional_observations" in equation:
            result["conditional_observations"] = equation["conditional_observations"]
        if self._has_table("class_review"):
            reviews = "all_class_reviews" if self._has_table("supplement_review") else "class_review"
            edges = [dict(accession=code, parent=parent, ec=ec, decision=state, proof=json.loads(raw))
                     for code, parent, ec, state, raw in self.db.execute(
                         f"""SELECT accession,parent,ec,decision,detail FROM {reviews}
                             WHERE equation_id=? ORDER BY accession,parent,ec,json_extract(detail,'$.release')""",
                         (rid,))]
            if edges:
                result["class_reviews"] = edges
        if self._has_table("discrepancy_review"):
            audits = {ec: dict(decision=reason, action=action, proof=json.loads(raw))
                      for ec, reason, action, raw in self.db.execute(
                          """SELECT ec,decision,action,detail FROM discrepancy_review
                             WHERE equation_id=? ORDER BY ec""", (rid,))}
            if audits:
                result["discrepancy_reviews"] = audits
        if self._has_table("parent_review"):
            parents = [dict(accession=code, parent=parent or None, decision=state, proof=json.loads(raw))
                       for code, parent, state, raw in self.db.execute(
                           """SELECT accession,parent,decision,detail FROM parent_review
                              WHERE equation_id=? ORDER BY accession,parent""", (rid,))]
            if parents:
                result["parent_reviews"] = parents
        if self._has_table("alternative_review"):
            reviews = {ec: dict(decision=state, eligible=bool(ready), detail=json.loads(raw))
                       for ec, state, ready, raw in self.db.execute("""SELECT ec,decision,ready,detail
                           FROM alternative_review WHERE equation_id=? ORDER BY ec""", (rid,))}
            if reviews:
                result["alternative_reviews"] = reviews
        if self._has_table("primary_review"):
            review = self.db.execute("SELECT decision,detail FROM primary_review WHERE parent=?", (rid,)).fetchone()
            if review:
                slots = {m: dict(decision=state, **json.loads(raw)) for m, state, raw in self.db.execute(
                    "SELECT mid,decision,detail FROM primary_slot WHERE parent=? ORDER BY mid", (rid,))}
                result["primary_review"] = dict(decision=review[0], slots=slots, **json.loads(review[1]))
        return result

    def get_structure_assignment(self, assignment_id):
        """Get a stored chemical drawing and all of its materialized origins."""
        from .agd_witness_registry import read_assignment

        if not self._has_table("witness_variant"):
            raise ValueError("Expected an AGD R15 structure registry")
        if self._has_table("domain_record"):
            from .agd_domain_indexed import read_record

            if result := read_record(self.db, assignment_id):
                return result
        broad = self._has_table("broad_receipt")
        if broad:
            from .agd_broad_overlay import read_broad
            if not self.db.execute("SELECT 1 FROM witness_variant WHERE id=?", (assignment_id,)).fetchone():
                if result := read_broad(self.db, assignment_id, None):
                    return result
                raise KeyError(assignment_id)
        result = read_assignment(self.db, assignment_id)
        if self._has_table("original_form"):
            from .agd_original_outcomes import attach

            for origin in result["origins"]:
                origin["assignment_id"] = assignment_id
                attach(self.db, origin["parent"], origin["ordinal"], origin)
        if self._has_table("direct_receipt"):
            from .agd_direct_overlay import attach as direct_attach

            for origin in result["origins"]:
                direct_attach(self.db, origin["parent"], origin)
                if "prior_r19" in origin:
                    result["verified_count"] += 1
                    result["same_graph"] = origin.get("verified_equation") or origin.get("verified_child")
        if broad:
            result = read_broad(self.db, assignment_id, result)
        if self._has_table("acid_added"):
            from .agd_acid_overlay import attach as acid_attach

            for origin in result["origins"]:
                acid_attach(self.db, origin["parent"], origin)
                if "prior_r21" in origin:
                    if result["same_graph"] not in (None, origin["verified_child"]):
                        raise ValueError("Competing ion projection: " + assignment_id)
                    result["same_graph"] = origin["verified_child"]
                    result["verified_count"] += 1
        return result

    def get_structure_address(self, address):
        """Reproduce any one R11 address, including a rejection or a very large ordinal."""
        from .agd_replay_assignments import page

        if not self._has_table("replay_space"):
            raise ValueError("Expected the AGD R11 address space")
        match = re.fullmatch(r"R11:([^@]+)@(0|[1-9][0-9]*)", address)
        if not match:
            raise ValueError("Expected R11:<parent>@<zero-based ordinal>")
        data = page(self.db, match[1], start=int(match[2]), limit=1)
        if not data["items"] or data["items"][0]["id"] != address:
            raise KeyError(address)
        return data["items"][0]

    def structural_domain(self, parent):
        """Get the exact screening bounds and passing digits, independent of EC."""
        if not self._has_table("domain_factor"):
            raise ValueError("Expected the AGD R16 factor ledger")
        row = self.db.execute("""SELECT f.decision,f.detail,s.detail FROM domain_factor f
            JOIN domain_space s USING(parent) WHERE f.parent=?""", (parent,)).fetchone()
        if not row:
            raise KeyError(parent)
        status, screen, sources = row
        addresses = {i: child for i, child in self.db.execute(
            "SELECT ordinal,child FROM domain_address WHERE parent=? AND decision='exact'", (parent,))}
        result = dict(parent=parent, decision=status, screening=json.loads(screen),
                      source_scope=json.loads(sources), exact_children=addresses)
        if self._has_table("finite_domain"):
            row = self.db.execute("""SELECT d.decision,d.detail,i.decision,i.detail
                FROM finite_domain d JOIN finite_inverse i USING(parent) WHERE d.parent=?""",
                                  (parent,)).fetchone()
            if row is None:
                raise ValueError("Incomplete R18 structural domain: " + parent)
            result["prior_screen"] = dict(decision=status, screening=result["screening"])
            result.update(decision=row[0], screening=json.loads(row[1]),
                          inverse=dict(decision=row[2], detail=json.loads(row[3])))
        if self._has_table("broad_domain"):
            row = self.db.execute("""SELECT d.decision,d.detail,i.decision,i.detail
                FROM broad_domain d JOIN broad_inverse i USING(parent) WHERE d.parent=?""",
                                  (parent,)).fetchone()
            if row:
                result["r18_screen"] = {k: result[k] for k in ("decision", "screening", "inverse")}
                result.update(decision=row[0], screening=json.loads(row[1]),
                              inverse=dict(decision=row[2], detail=json.loads(row[3])))
                result["exact_originals"] = dict(self.db.execute(
                    "SELECT ordinal,parent FROM broad_receipt WHERE parent=?", (parent,)))
        return result

    def screened_addresses(self, parent, *, start=0, limit=100):
        """Page by rank after known exclusions. Original R11 ordinals stay unchanged."""
        from .agd_finite_domains import page

        if not self._has_table("finite_domain"):
            raise ValueError("Expected the AGD R18 digit ledger")
        return page(self.db, parent, start, limit)

    def find_generic_instances(self, *, parent_id=None, ec=None):
        """List inherited annotations, including links to reused native equations.

        A reused reaction can be open, but the *link* is annotation-only.
        This query does not add inherited evidence to ordinary model lookups.
        """
        if not self._has_table("generic_instance"):
            raise ValueError("Expected a generic-annotation AGD snapshot")
        if not parent_id and not ec:
            raise ValueError("Supply a parent AGD ID or a complete EC number")
        if ec is not None and not re.fullmatch(r"[1-7]\.\d+\.\d+\.\d+", ec):
            raise ValueError(f"Expected a complete EC number: {ec}")
        clauses, args = [], []
        if parent_id is not None:
            clauses.append("parent_id=?")
            args.append(parent_id)
        if ec is not None:
            clauses.append("ec=?")
            args.append(ec)
        rows = self.db.execute(
            "SELECT * FROM generic_lookup WHERE " + " AND ".join(clauses) +
            " ORDER BY parent_id,child_id,ec", args)
        return [dict(r, proof=json.loads(r["proof"])) for r in rows]

    def retention_status(self, reaction_id):
        """Return the R5 decision for an original ID, keeping its own EC separate."""
        if not self._has_table("retention"):
            raise ValueError("Expected an AGD retention snapshot")
        row = self.db.execute("""
            SELECT t.*,CASE WHEN decision='open' THEN coalesce(a.representative_id,reaction_id) END matrix_id,
                   p.outcome AS protein_check,d.child_id AS direct_original,f.outcome AS fatty_check
            FROM retention t LEFT JOIN pool_alias a ON a.alias_id=t.reaction_id
            LEFT JOIN protein_decision p ON p.parent_id=t.reaction_id
            LEFT JOIN direct_link d ON d.parent_id=t.reaction_id
            LEFT JOIN fatty_decision f ON f.parent_id=t.reaction_id WHERE t.reaction_id=?""",
            (reaction_id,)).fetchone()
        if not row:
            raise KeyError(reaction_id)
        return dict(row, strict_structure=bool(row["strict_structure"]))

    def find_fatty_instances(self, parent_id, *, label=None):
        """Read all witnessed chains for this parent, never granting a parent EC or flux."""
        self.retention_status(parent_id)
        rows = self.db.execute("""
            SELECT * FROM fatty_lookup WHERE parent_id=? AND (? IS NULL OR label=?)
            ORDER BY label,equation_id""", (parent_id, label, label))
        return [dict(r, proof=json.loads(r["proof"]), terms=json.loads(r["terms"])) for r in rows]

    def find_rescues(self, parent_id, *, include_alternatives=False):
        """Return distinct open R4 targets, without transferring parent annotations.

        Only explicit authority family links are returned by default. Alternate
        chemistry (including changed electron carriers) must be opted into.
        Supply the selected target's own ID and model sites to prepare_for_model.
        """
        if not self._has_table("rescue_decision"):
            raise ValueError("Expected an AGD rescue snapshot")
        if not self.db.execute("SELECT 1 FROM rescue_decision WHERE parent_id=?", (parent_id,)).fetchone():
            raise KeyError(parent_id)
        return [dict(row, methods=json.loads(row["methods"]), ec=json.loads(row["ec"]))
                for row in self.db.execute("""
            SELECT l.child_id AS reaction_id,l.relation,l.methods,r.partition,r.name,
                   r.lower_bound,r.upper_bound,
                   (SELECT json_group_array(accession) FROM reaction_accession
                    WHERE reaction_id=l.child_id AND namespace='ec') AS ec
            FROM rescue_link l JOIN reaction r ON l.child_id=r.id
            WHERE l.parent_id=? AND (? OR l.relation='authority_instance')
              AND (r.lower_bound<>0 OR r.upper_bound<>0)
              AND NOT coalesce(json_extract(r.annotations,'$.annotation_only'),0)
            ORDER BY l.child_id""", (parent_id, include_alternatives))]

    def organic_source(self, source_id):
        """Return the frozen source record and any organic, metabolic or citation IDs."""
        if not self._has_table("organic_catalogue_source"):
            raise KeyError(source_id)
        row = self.db.execute("SELECT * FROM organic_catalogue_source WHERE source_id=?", (source_id,)).fetchone()
        if row is None:
            raise KeyError(source_id)
        result = dict(row)
        result["provenance"] = json.loads(result["provenance"])
        return result

    def _reference_matches(self, namespace, canonical_ids, model_nodes):
        if not namespace or not canonical_ids:
            return {}
        result = {}
        for canonical in canonical_ids:
            rows = self.db.execute(
                """SELECT DISTINCT source_id FROM reference_metabolite
                   WHERE model=? AND metabolite_id=? AND level='same_graph'""",
                (namespace, canonical),
            )
            for row in rows:
                source_id = row["source_id"]
                if source_id not in model_nodes:
                    continue
                candidates = {
                    r[0] for r in self.db.execute(
                        """SELECT metabolite_id FROM reference_metabolite
                           WHERE model=? AND source_id=? AND level='same_graph'""",
                        (namespace, source_id),
                    )
                }
                if candidates == {canonical}:
                    result[source_id] = canonical
        return result

    def _linked_reactions(self, namespace, reaction_id, model):
        if not namespace:
            return []
        rows = self.db.execute(
            """SELECT DISTINCT source_id FROM reference_reaction
               WHERE model=? AND reaction_id=? AND level IN (
                  'previous_accepted_reference_link','signed_current_graph_and_site','signed_relative_transport')
               ORDER BY source_id""",
            (namespace, reaction_id),
        )
        return [model.reactions.get_by_id(row[0]) for row in rows if row[0] in model.reactions]

    @staticmethod
    def _scoped_participants(existing, prototypes, metadata, by_identity):
        """Use curated whole-equation lineage only within the linked model reaction."""
        if len(existing.metabolites) != len(prototypes):
            return None
        scoped = {}
        for (mid, site), node in prototypes.items():
            explicit = {m.id for m, _ in by_identity.get((mid, site), [])}
            # Aliases can explain an old accession within this already linked
            # whole equation. They do not create general model metabolite links.
            crossrefs = metadata[mid]["annotations"]["cross_references"]
            candidates = [
                m for m in existing.metabolites
                if m.compartment == site and composition_key(node) is not None
                and composition_key(node) == composition_key(m) and not _contradictory_structures(node, m)
                and (m.id in explicit or any(
                    _accessions(crossrefs, key) & _accessions(m.annotation or {}, key)
                    for key in ("chebi", "bigg.metabolite")
                ))
            ]
            if len(candidates) != 1 or candidates[0].id in scoped:
                return None
            scoped[candidates[0].id] = mid
        return scoped

    def prepare_for_model(self, reaction_id, model, role_to_site, *, reference_model=None, gpr="",
                          bounds=None, reference_template=None):
        """Return add, reuse, or conflict after binding roles to known model sites.

        A reference_model opts into graph-confirmed model aliases when the caller
        knows the namespace. Matching checks identity, composition and signed
        stoichiometry. Supplied bounds can narrow the catalogue interval, not
        widen it. They never change a matched reaction's existing interval.
        For a missing template reaction, optional reference_template permits
        scoped participant matching after validating that entire equation.
        """
        record = self.get_reaction(reaction_id)
        if record["annotations"].get("annotation_only"):
            return PreparedReaction("conflict", reason="reaction_is_for_annotation_only")
        if record["lower_bound"] == record["upper_bound"] == 0:
            return PreparedReaction("conflict", reason="closed_catalogue_reaction")
        if self._has_table("retention"):
            retained = self.retention_status(reaction_id)
            if retained["decision"] != "open":
                return PreparedReaction("conflict", reason="excluded_by_retention_audit")
            if self._has_table("unlabelled_route") and retained["matrix_id"] != reaction_id:
                return PreparedReaction("conflict", reason="noncanonical_flux_alias",
                                        existing_ids=(retained["matrix_id"],))
        roles = set(range(record["role_count"]))
        if set(role_to_site) != roles or any(not isinstance(site, str) for site in role_to_site.values()):
            return PreparedReaction("conflict", reason="model_sites_required_for_every_role")
        sites = set(role_to_site.values())
        if len(sites) != len(roles):
            return PreparedReaction("conflict", reason="collapsed_transport_roles")
        try:
            rid = model_id(reaction_id, sites)
        except ValueError:
            return PreparedReaction("conflict", reason="invalid_model_site")
        term_sites = [(t["metabolite_id"], role_to_site[t["role"]]) for t in record["terms"]]
        if len(set(term_sites)) != len(term_sites):
            return PreparedReaction("conflict", reason="separate_legacy_nodes_share_a_canonical_id_at_one_site")

        metadata = {mid: self.get_metabolite(mid) for mid, _ in term_sites}
        nodes = {m.id: m for m in model.metabolites}
        references = self._reference_matches(reference_model, metadata.keys(), nodes)
        legacy = {alias: mid for mid, m in metadata.items() for alias in m["annotations"]["original_ids"]}
        relevant_ids = {model_id(mid, (site,)): mid for mid, site in term_sites}
        prototypes = {(mid, site): _metabolite_prototype(metadata[mid], site) for mid, site in term_sites}
        unresolved = ()
        if reference_model and reference_template is not None:
            mapped, conflicts = resolve_native_identity(
                self.db, reference_model, prototypes, nodes, reference_template,
            )
            unresolved = tuple(c for c in conflicts if c.startswith("unresolved_native_identity:"))
            if len(unresolved) != len(conflicts):
                return PreparedReaction("conflict", reason="native_identity_conflict",
                                        existing_ids=tuple(conflicts))
            for key, mid in mapped.items():
                if references.get(key, mid) != mid:
                    return PreparedReaction("conflict", reason=f"contradictory_reference_map:{key}")
                references[key] = mid
        claims_by_node = {}
        by_identity = {}
        for m in nodes.values():
            raw = (m.annotation or {}).get("alphagem.compound") or ()
            annotated = {raw} if isinstance(raw, str) else set(raw)
            claims = annotated | {mid for mid in (legacy.get(m.id), references.get(m.id), relevant_ids.get(m.id)) if mid}
            claims_by_node[m.id] = claims
            for mid in claims & metadata.keys():
                by_identity.setdefault((mid, m.compartment), []).append((m, claims))

        linked = self._linked_reactions(reference_model, reaction_id, model)
        linked_ids = tuple(r.id for r in linked)
        if len(linked) > 1:
            return PreparedReaction("conflict", reason="multiple_curated_model_reactions", existing_ids=linked_ids)
        donor = None
        restored = {}
        if reference_template is not None and not linked:
            matches = self._linked_reactions(reference_model, reaction_id, reference_template)
            if matches:
                donor_check = self.prepare_for_model(
                    reaction_id, reference_template, role_to_site,
                    reference_model=reference_model, bounds=bounds, reference_template=reference_template,
                )
                if donor_check.status != "reuse":
                    if len(matches) == 1 and set(matches[0].compartments) != sites:
                        return PreparedReaction("conflict", reason="template_site_mismatch",
                                                existing_ids=(matches[0].id,))
                    return PreparedReaction("conflict", reason="unverified_template_equation:" + donor_check.reason,
                                            existing_ids=donor_check.existing_ids)
                donor = donor_check.reaction
        if linked or donor is not None:
            source = linked[0] if linked else donor
            scoped = self._scoped_participants(source, prototypes, metadata, by_identity)
            if scoped is None:
                return PreparedReaction("conflict", reason="curated_model_participants_conflict", existing_ids=linked_ids)
            if donor is not None:
                interval = _native_interval(record, donor, scoped, role_to_site)
                if interval is None:
                    return PreparedReaction("conflict", reason="incompatible_native_interval")
                if bounds is None:
                    bounds = interval
            for model_mid, mid in scoped.items():
                if model_mid not in nodes:
                    original = donor.metabolites if donor is not None else {}
                    absent = next((m for m in original if m.id == model_mid), None)
                    if absent is None:
                        return PreparedReaction("conflict", reason=f"missing_template_participant:{model_mid}")
                    key = (mid, absent.compartment)
                    prototype = prototypes[key]
                    graph = native_graph(reference_model, absent)
                    if (not graph or graph != _single_graph(prototype)
                            or by_identity.get(key) or prototype.id in nodes):
                        return PreparedReaction("conflict", reason=f"missing_template_participant:{model_mid}")
                    # Restore the verified native ID so a later template
                    # import cannot create a second node for this participant.
                    restored[key] = absent.copy()
                    restored[key].annotation["alphagem.compound"] = mid
                    continue
                node = nodes[model_mid]
                if reference_template is not None and model_mid in reference_template.metabolites:
                    # A reference accession alone is not evidence in the target.
                    original = reference_template.metabolites.get_by_id(model_mid)
                    if (node.compartment != original.compartment
                            or composition_key(node) != composition_key(original)
                            or _contradictory_structures(node, original)
                            or any(_accessions(node.annotation, key) != _accessions(original.annotation, key)
                                   for key in ("chebi", "bigg.metabolite", "metanetx.chemical",
                                               "kegg.compound", "inchi", "inchikey", "smiles"))
                            or (donor is not None and not any(
                                _accessions(node.annotation, key) & _accessions(original.annotation, key)
                                & _accessions(metadata[mid]["annotations"]["cross_references"], key)
                                for key in ("chebi", "bigg.metabolite")
                            ))):
                        return PreparedReaction("conflict", reason=f"template_participant_mismatch:{model_mid}")
                items = by_identity.setdefault((mid, node.compartment), [])
                if all(existing.id != model_mid for existing, _ in items):
                    items.append((node, claims_by_node[model_mid] | {mid}))

        prepared = Reaction(rid, name=record["name"], lower_bound=record["lower_bound"], upper_bound=record["upper_bound"])
        if bounds is not None:
            if (not isinstance(bounds, (tuple, list)) or len(bounds) != 2
                    or any(type(v) not in (int, float) or not math.isfinite(v) for v in bounds)
                    or not prepared.lower_bound <= bounds[0] <= 0 <= bounds[1] <= prepared.upper_bound
                    or bounds[0] == bounds[1]):
                return PreparedReaction("conflict", reason="incompatible_model_bounds")
            prepared.bounds = tuple(bounds)
        prepared.annotation = cobra_annotations("reaction", record["annotations"])
        prepared.gene_reaction_rule = gpr
        coefficients = {}
        for term, (mid, site) in zip(record["terms"], term_sites):
            m = restored.get((mid, site), prototypes[(mid, site)])
            expected = m.id
            entries = by_identity.get((mid, site), [])
            if expected in nodes and all(option.id != expected for option, _ in entries):
                return PreparedReaction("conflict", reason=f"occupied_metabolite_id:{expected}")
            if len(entries) > 1:
                return PreparedReaction("conflict", reason=f"multiple_model_nodes_for:{expected}",
                                        existing_ids=tuple(sorted(option.id for option, _ in entries)))
            if entries:
                option, claims = entries[0]
                if claims != {mid} or _contradictory_structures(m, option):
                    return PreparedReaction("conflict", reason=f"metabolite_identity_conflict:{option.id}")
                if composition_key(m) is None or composition_key(m) != composition_key(option):
                    return PreparedReaction("conflict", reason=f"metabolite_composition_conflict:{option.id}")
                m = option.copy()
            if composition_key(m) is None:
                return PreparedReaction("conflict", reason=f"missing_metabolite_composition:{m.id}")
            coefficients[m] = float(term["coefficient"])

        prepared.add_metabolites(coefficients)
        index = _MappedIdentityIndex(model)
        match = index.match(prepared)
        # A presence query does not request that the target acquire every
        # catalogue direction. Narrow only the temporary probe to the signed
        # direction already active in the unique, linked native instance.
        # Never do this for a donor, explicit bounds, or a closed reaction.
        if (bounds is None and not gpr and reference_template is not None
                and len(linked) == 1 and match.existing_ids == linked_ids
                and match.reason == "equivalent_stoichiometry_direction_conflict"
                and prepared.lower_bound < 0 < prepared.upper_bound
                and linked[0].id in reference_template.reactions):
            existing = linked[0]
            native = reference_template.reactions.get_by_id(existing.id)
            def equation(r):
                return {(m.id, m.compartment): c for m, c in r.metabolites.items()}

            if (equation(existing) == equation(native) and existing.bounds == native.bounds
                    and (existing.lower_bound == 0 < existing.upper_bound
                         or existing.lower_bound < 0 == existing.upper_bound)):
                pivot, coefficient = next(iter(coefficients.items()))
                sign = coefficient * existing.get_coefficient(pivot.id)
                if (sign > 0) == (existing.upper_bound > 0):
                    prepared.lower_bound = 0
                else:
                    prepared.upper_bound = 0
                match = index.match(prepared)
        if rid in model.reactions and (match.reaction is None or match.reaction.id != rid):
            return PreparedReaction("conflict", reason=f"occupied_reaction_id:{rid}",
                                    existing_ids=match.existing_ids)
        if linked and (match.reaction is None or match.reaction.id != linked[0].id):
            return PreparedReaction("conflict", reason=match.reason or "curated_model_equation_conflict",
                                    existing_ids=linked_ids)
        if match.status == "matched":
            if bounds is not None:
                # Re-express requested flux limits in the matched reaction's
                # units. A reversed or scaled column changes that conversion.
                pivot, coefficient = next(iter(coefficients.items()))
                scale = coefficient / match.reaction.get_coefficient(pivot.id)
                low, high = sorted(bound * scale for bound in bounds)
                if low < match.reaction.lower_bound or high > match.reaction.upper_bound:
                    return PreparedReaction("conflict", reason="requested_bounds_widen_existing",
                                            existing_ids=match.existing_ids)
            return PreparedReaction("reuse", match.reaction, match.reason, match.existing_ids,
                                    (low, high) if bounds is not None else ())
        if match.status != "none":
            return PreparedReaction("conflict", reason=match.reason, existing_ids=match.existing_ids)
        if unresolved and donor is None:
            return PreparedReaction("conflict", reason=unresolved[0], existing_ids=unresolved)
        if prepared.check_mass_balance():
            return PreparedReaction("conflict", reason="element_or_charge_imbalance")
        if not prepared.reactants or not prepared.products or prepared.boundary:
            return PreparedReaction("conflict", reason="not_an_internal_reaction")
        # An exact match was already checked above. Different node IDs can
        # hide an existing equation, even when no new participant is linked.
        other = _possible_overlap(prepared, model, reference_model if reference_template is not None else None)
        if other is not None:
            return PreparedReaction("conflict", reason=f"unresolved_equation_overlap:{other}",
                                    existing_ids=(other,))
        if not any(m.id in nodes for m in prepared.metabolites):
            return PreparedReaction("conflict", reason="no_existing_model_connection")
        return PreparedReaction("add", prepared)
