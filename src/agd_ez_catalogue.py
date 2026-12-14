"""Map tool assertions to concrete AGD equations and assay-side structures.

Reference directions propose a side to test, never an organism flux interval.
An EC lookup keeps all competing equations, including unscorable ones. A Rhea
family is restricted to validated descendants even if the EC also occurs on
unrelated equations. The caller owns and verifies both frozen connections.
"""

from collections import defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
import io
from pathlib import Path
import re
from xml.etree import ElementTree

from .agd_ec_evidence import _RDF, _RDF_FILE, _RDF_SHA, _RHEA, _SUBCLASS, _normalize
from .agd_ec_index import _eligible, lookup
from .agd_ez_index import _molecule
from .agd_source_resolution import _AUDIT_FILE, _audit_index, resolve_rhea


_SPROT = "var/reaction-integration/rhea-143/raw/rhea2uniprot_sprot.tsv"
_SPROT_SHA = "2f15e14aeb1a8b98e9e6a9bb654e244999e59063cd77bf04eed8965d7191d1c7"
_SEE_ALSO = "{http://www.w3.org/2000/01/rdf-schema#}seeAlso"
_KEGG = re.compile(r"http://identifiers\.org/kegg\.reaction/(R[0-9]{5})")
_DIRECTIONS = ("UN", "LR", "RL", "BI")
# ChEBI identities in Rhea, not species-specific metabolite IDs. These are
# excluded from specificity tests, never deleted from the underlying equation.
_CURRENCY = {
    "15377", "15378", "15379", "43474", "33019",  # water, proton, O2, Pi, PPi
    "57540", "57945", "58349", "57783",            # NAD(H), NADP(H)
    "57692", "58307", "58210", "57618",            # FAD(H2), FMN(H2)
    "30616", "456216", "456215", "37565", "58189",  # ATP, ADP, AMP, GTP, GDP
    "37563", "58069", "46398", "58223",            # CTP, CDP, UTP, UDP
    "57287", "59789", "57856",                     # free CoA, SAM, SAH
}


def _read(root, filename, expected):
    raw = (root / filename).read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"Unexpected Rhea 143 resource: {filename}")
    return raw


def _directions(root, ledger):
    raw = _read(root, _SPROT, _SPROT_SHA)
    result = defaultdict(set)
    for row in csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"):
        direction, master = row["DIRECTION"], row["MASTER_ID"]
        if ledger[master]["direction_aliases"][_DIRECTIONS.index(direction)] != row["RHEA_ID"]:
            raise ValueError("Swiss-Prot and Rhea direction IDs disagree")
        if direction != "UN":
            result[master].add(direction)
    return result


def _links(root, ledger):
    # KEGG xrefs are usually attached to a bidirectional Rhea ID. The link
    # establishes a master mapping only; never take that ID as a target call.
    kegg, edges = defaultdict(set), []
    raw = _read(root, _RDF_FILE, _RDF_SHA)
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        for _, element in ElementTree.iterparse(stream):
            if element.tag != _RDF + "Description":
                continue
            child = _RHEA.fullmatch(element.get(_RDF + "about", ""))
            if child:
                for edge in element.findall(_SUBCLASS):
                    parent = _RHEA.fullmatch(edge.get(_RDF + "resource", ""))
                    if parent:
                        edges.append((parent[1], child[1]))
                for ref in element.findall(_SEE_ALSO):
                    key = _KEGG.fullmatch(ref.get(_RDF + "resource", ""))
                    if key:
                        kegg[key[1]].add(ledger[child[1]]["master_id"])
            element.clear()
    signs = {(p["master_id"], c["master_id"]): s for p, c, s in _normalize(edges, ledger)}
    return kegg, signs


def _assay(direction, reference):
    if direction == "BI" or "BI" in reference or len(reference) > 1:
        return None, "bidirectional_evidence"
    if direction in ("LR", "RL"):
        if reference and direction not in reference:
            return None, "direction_conflict"
        return direction, "ok"
    if not reference:
        return None, "no_assay_direction"
    return next(iter(reference)), "ok"


@lru_cache(maxsize=32768)
def _ligand_issue(graph):
    mol, status = _molecule(graph)
    if mol is None:
        return "unsupported_substrate_" + status
    if not 2 <= mol.GetNumAtoms() <= 280:
        return "unsupported_substrate_atom_count"
    if mol.GetNumHeavyAtoms() != mol.GetNumAtoms():
        return "unsupported_substrate_hydrogen"
    # EZSpecificity Structure.transforms.FeaturizeLigandAtom vocabulary,
    # excluding explicit H (the complex adapter accepts heavy atoms only).
    if any(a.GetAtomicNum() not in {6, 7, 8, 9, 15, 16, 17, 26, 35, 53} for a in mol.GetAtoms()):
        return "unsupported_substrate_element"
    return None


def _substrates(terms, graphs, direction):
    # source_terms carry signed Rhea coefficients even when AGD reversed the
    # equation. Never infer a side from AGD lower/upper bounds or slot order.
    sign = {"LR": 1, "RL": -1}[direction]
    substrates, excluded, invalid = [], [], []
    for term in terms:
        if sign * Fraction(term["coefficient"]) >= 0:
            continue
        mid, chebi = term["metabolite_id"], term["chebi"]
        graph = graphs[mid]
        if chebi in _CURRENCY:
            excluded.append(chebi)
        elif issue := _ligand_issue(graph):
            invalid.append(dict(metabolite_id=mid, chebi=chebi, reason=issue))
        else:
            substrates.append(dict(metabolite_id=mid, chebi=chebi, smiles=graph))
    if invalid:
        return dict(substrates=[], excluded_chebi=sorted(excluded), unsupported=invalid,
                    reason=invalid[0]["reason"])
    return dict(substrates=substrates, excluded_chebi=sorted(excluded),
                reason="ok" if substrates else "no_non_currency_substrate")


class Catalogue:
    """Reusable read-only resolver over an open verified #20 index and AGD master."""

    def __init__(self, index, database, resource_root):
        self.index, self.database, self.root = index, database, Path(resource_root)
        ledger = self.root / _AUDIT_FILE
        info = ledger.stat()
        self.ledger = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
        self.directions = _directions(self.root, self.ledger)
        self.kegg, self.signs = _links(self.root, self.ledger)
        self.eligible = _eligible(index)
        self.graphs = dict(index.execute("SELECT metabolite_id,smiles FROM compound WHERE status='ok'"))
        self._cache = {}
        self.verified = {}
        self.masters = defaultdict(set)
        known = set()
        for source, rid in database.db.execute(
                "SELECT source_id,reaction_id FROM source_reaction WHERE source='rhea'"):
            record = self.ledger.get(source)
            if record and record["rhea_status"] == "Approved" and record["complete_structure"]:
                self.masters[rid].add(record["master_id"])
                known.add(source)
        # Include verified whole-equation bridges without a direct catalogue ID.
        for key, row in self.ledger.items():
            if (key == row["master_id"] and key not in known and row["rhea_status"] == "Approved"
                    and row["complete_structure"] and row["recommended_disposition"] == "existing_equivalent"):
                resolved = self._source(key)
                if resolved["status"] == "resolved":
                    self.masters[resolved["reaction_id"]].add(key)

    def _source(self, key):
        if key not in self.verified:
            self.verified[key] = resolve_rhea(self.database, key, resource_root=self.root)
        return self.verified[key]

    def _candidate(self, option, master=None, direction="UN"):
        rid = option["reaction_id"]
        item = dict(option, substrates=[])
        if rid not in self.eligible:
            return dict(item, reason="ineligible_equation")
        if not master:
            keys = {p["child"] for p in option["paths"]} or self.masters.get(rid, set())
            if not keys:
                return dict(item, reason="no_rhea_equation")
            if len(keys) > 1:
                return dict(item, reason="ambiguous_rhea_equation", rhea_options=sorted(keys))
            master, = keys
        item["rhea"] = master
        checked = self._source(master)
        if checked["status"] != "resolved" or checked["equation_check"] != "verified":
            return dict(item, reason=checked["reason"])
        if checked["reaction_id"] != rid:
            raise ValueError("Rhea trace disagrees with AGD equation")
        reference = self.directions.get(master, set())
        side, reason = _assay(direction, reference)
        item.update(requested_direction=direction, swissprot_directions=sorted(reference))
        if not side:
            return dict(item, reason=reason)
        item.update(_substrates(checked["source_terms"], self.graphs, side), assay_direction=side)
        return item

    def _family(self, record, direction):
        master = record["master_id"]
        ecs = set(record["ec"])
        if len(ecs) != 1 or not re.fullmatch(r"[1-7]\.\d+\.\d+\.\d+", next(iter(ecs))):
            return dict(reason="no_unique_complete_parent_ec", candidates=[])
        options = lookup(self.index, next(iter(ecs)), master, terms=False)
        candidates = []
        for opt in options:
            path, = opt["paths"]
            side = direction
            if direction in {"LR", "RL"}:
                key = master, path["child"]
                if path["basis"] == "rhea_subclass":
                    orientation = self.signs[key]
                else:
                    orientation, = self.index.execute(
                        "SELECT json_extract(detail,'$.orientation') FROM ec_trace "
                        "WHERE parent=? AND child=? AND reason='ok' AND basis='structure_substitution'",
                        key).fetchone()
                if orientation not in {1, -1}:
                    raise ValueError("Missing parent-child orientation")
                if orientation < 0:
                    side = {"LR": "RL", "RL": "LR"}[direction]
            candidates.append(self._candidate(opt, path["child"], side))
        return dict(reason="ok" if candidates else "no_verified_child", candidates=candidates)

    def _rhea(self, key):
        record = self.ledger.get(key)
        if not record or record["rhea_status"] != "Approved":
            return dict(reason="unknown_or_unapproved_rhea", candidates=[])
        direction = _DIRECTIONS[record["direction_aliases"].index(key)]
        if not record["complete_structure"]:
            return self._family(record, direction)
        checked = self._source(key)
        if checked["status"] != "resolved":
            return dict(reason=checked["reason"], candidates=[])
        opt = dict(reaction_id=checked["reaction_id"], basis="rhea_equation", paths=[])
        return dict(reason="ok", candidates=[self._candidate(opt, record["master_id"], direction)])

    def _kegg(self, key):
        masters = self.kegg.get(key, set())
        if not masters:
            return dict(reason="no_rhea_xref", candidates=[])
        if len(masters) != 1:
            return dict(reason="ambiguous_rhea_xref", candidates=[], rhea_options=sorted(masters))
        master, = masters
        result = self._rhea(master)
        # Disallow conflicting direct AGD cross-references. A family can have
        # several children; the KEGG link cannot narrow it to one by fiat.
        links = {rid for rid, in self.database.db.execute(
            "SELECT reaction_id FROM reaction_accession WHERE namespace='kegg' AND accession=?", (key,))}
        if result["candidates"] and links and links != {c["reaction_id"] for c in result["candidates"]}:
            return dict(reason="kegg_catalogue_conflict", candidates=[], rhea=master)
        return dict(result, rhea=master)

    def _ambiguity(self, candidates):
        # A missing reference direction must not make a competitor disappear.
        # For such an equation either side could be the side under test.
        if len(candidates) < 2:
            return
        sides = {}
        for item in candidates:
            rid = item["reaction_id"]
            if item["substrates"]:
                sides[rid] = [{s["smiles"] for s in item["substrates"]}]
            else:
                possible = defaultdict(set)
                for mid, coefficient in self.index.execute(
                        "SELECT metabolite_id, coefficient FROM term WHERE reaction_id=?", (rid,)):
                    if mid in self.graphs:
                        possible[Fraction(coefficient) > 0].add(self.graphs[mid])
                sides[rid] = list(possible.values())
        for item in candidates:
            if item["substrates"]:
                rid = item["reaction_id"]
                tested = sides[rid][0]
                others = [k for k, options in sides.items()
                          if k != rid and any(tested <= option for option in options)]
                if others:
                    item["overlapping_reactions"] = sorted(others)

    def resolve(self, namespace, identifier):
        """Return a shared, read-only result. Group 'ok' means found only."""
        key = namespace, identifier
        if key in self._cache:
            return self._cache[key]
        if namespace == "ec":
            options = lookup(self.index, identifier, terms=False)
            result = dict(reason="ok" if options else "no_specific_equation",
                          candidates=[self._candidate(opt) for opt in options])
        elif namespace == "rhea":
            result = self._rhea(identifier)
        elif namespace == "kegg.reaction":
            result = self._kegg(identifier)
        else:
            raise ValueError(f"Unsupported assertion namespace: {namespace}")
        self._ambiguity(result["candidates"])
        self._cache[key] = dict(result, namespace=namespace, identifier=identifier)
        return self._cache[key]
