"""Audit explicit Rhea 143 subclass links as proposed EC lookup evidence.

Only direct parent/child edges count. Neither an EC co-occurrence nor an
absent structure establishes a hierarchy or a target-protein assignment.
"""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import io
from pathlib import Path
import re
from xml.etree import ElementTree

from .agd_source_resolution import _AUDIT_FILE, _audit_index, resolve_rhea


_RDF_FILE = "var/reaction-integration/rhea-143/raw/rhea.rdf.gz"
_RDF_SHA = "8f858aff8d984d8e882b90fac0d81d6980589fb819b460da388ccb796195fa25"
_RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
_SUBCLASS = "{http://www.w3.org/2000/01/rdf-schema#}subClassOf"
_RHEA = re.compile(r"http://rdf\.rhea-db\.org/([1-9][0-9]*)")
_EC = re.compile(r"[1-7]\.[0-9]+\.[0-9]+\.[0-9]+")


def _links(stream):
    for _, element in ElementTree.iterparse(stream):
        if element.tag != _RDF + "Description":
            continue
        child = _RHEA.fullmatch(element.get(_RDF + "about", ""))
        if child:
            for edge in element.findall(_SUBCLASS):
                parent = _RHEA.fullmatch(edge.get(_RDF + "resource", ""))
                if parent:
                    yield parent[1], child[1]
        element.clear()


def _normalize(links, index):
    """Rhea emits master, LR, RL and bidirectional links, sometimes LR→RL."""
    groups = defaultdict(set)
    for parent, child in links:
        p, c = index[parent], index[child]
        groups[p["master_id"], c["master_id"]].add((
            p["direction_aliases"].index(parent), c["direction_aliases"].index(child)
        ))
    for (parent, child), pairs in sorted(groups.items()):
        if pairs == {(0, 0), (1, 1), (2, 2), (3, 3)}:
            sign = 1
        elif pairs == {(0, 0), (1, 2), (2, 1), (3, 3)}:
            sign = -1
        else:
            raise ValueError(f"Inconsistent Rhea subclass directions: {parent} -> {child}")
        yield index[parent], index[child], sign


def _edges(root):
    raw = (Path(root) / _RDF_FILE).read_bytes()
    if sha256(raw).hexdigest() != _RDF_SHA:
        raise ValueError("Rhea 143 RDF SHA-256 mismatch")
    ledger = Path(root) / _AUDIT_FILE
    info = ledger.stat()
    index = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        yield from _normalize(_links(stream), index)


def _compatible(parent, child, sign, ec):
    if parent["rhea_status"] != "Approved" or child["rhea_status"] != "Approved":
        return "unapproved_source"
    if not ec:
        return "no_unique_complete_parent_ec"
    if set(child["ec"]) - {ec}:
        return "child_ec_conflict"
    if any(r["source_transport"] or r["known_source_locations"] for r in (parent, child)):
        return "topology_required"
    if not child["complete_structure"]:
        return "nonconcrete_child"
    if (not parent["source_balance"] or parent["source_parse_issues"]
            or set(parent["chemistry_issues"]) - {"missing_or_unsupported_composition",
                                                   "nonconcrete_participant"}):
        return "invalid_parent_chemistry"

    terms = parent["participants"]
    variable = [t for t in terms if not t["inchikey"]]
    if parent["complete_structure"] or not variable or not all(
        t["accession"].startswith(("GENERIC:", "POLYMER:"))
        or re.search(r"R(?![a-z])", t["formula"] or "") for t in variable
    ):
        return "no_explicit_variable"
    if len(variable) == len(terms):
        return "no_fixed_participant"

    def column(items, direction):
        # Verify every fixed ChEBI participant on the correct side at the
        # same multiplicity. Variable positions still retain signed counts.
        shape, fixed = Counter(), Counter()
        for term in items:
            coefficient = direction * Fraction(term["signed_coefficient"])
            shape[coefficient] += 1
            if term["inchikey"]:
                fixed[term["accession"], term["inchikey"], term["formula"],
                      term["charge"], coefficient] += 1
        return shape, fixed

    shape, fixed = column(terms, 1)
    specific, concrete = column(child["participants"], sign)
    if shape != specific or 0 in shape:
        return "coefficient_mismatch"
    if not fixed <= concrete:
        return "fixed_participant_mismatch"
    return "ok"


def evidence(root, database):
    """Yield one provenance record per direct master pair, including rejects.

    The caller still needs to reconcile competing parents and existing AGD
    claims; an 'ok' only validates this individual edge.
    """
    for parent, child, sign in _edges(root):
        codes = set(parent["ec"])
        ec = next(iter(codes)) if len(codes) == 1 else ""
        if not _EC.fullmatch(ec):
            ec = ""
        complete = sorted(k for k in codes if _EC.fullmatch(k)) if parent["rhea_status"] == "Approved" else []
        reason = _compatible(parent, child, sign, ec)
        rid = ""
        if reason == "ok":
            result = resolve_rhea(database, child["master_id"], resource_root=root)
            if result["status"] != "resolved":
                reason = result["reason"]
            elif result["equation_check"] != "verified":
                reason = "unverified_child_equation"
            else:
                rid = result["reaction_id"]
        yield dict(parent=parent["master_id"], child=child["master_id"], ec=ec,
                   reaction_id=rid, reason=reason, basis="rhea_subclass", parent_ecs=complete)
