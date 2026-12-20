"""R19: compare source-limited projections with original, compartmented BiGG columns.

The historical MNX ID in a BiGG XML record can split. A split is never
resolved by its formula, a name, or an old cross-reference on its own.
Do not transfer an EC, assign a child to a class, or infer flux bounds.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import re

from rdkit import rdBase

from .agd_expand_witness import _strict
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check, _rows
from .agd_reconcile_aliases import _DEPR, PINS
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_models import (
    _ARCHIVE, _BIGG, _PINS, _XML, _XREF, _bigg_terms, _read_xml,
)
from .agd_union_prepare import dump


_INPUTS = {path: _PINS[path] for path in (_BIGG, _XML, _ARCHIVE + _XREF)}
_INPUTS[_DEPR] = PINS[_DEPR]
_TABLE = """CREATE TABLE cross_bigg(parent TEXT REFERENCES annotation_equation,
    child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
    substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,child),
    CHECK(parent<>child)) WITHOUT ROWID"""


def _references(files, species):
    """Index current primary mappings separately from obsolete ID branches."""
    old = {ref for _, _, _, links in species.values() for ref in links.get("metanetx.chemical", ())}
    paths, direct, links = defaultdict(set), defaultdict(set), defaultdict(set)
    with files[_DEPR].open() as stream:
        for line in stream:
            if line.startswith("MNXM"):
                before, after, *_ = line.split("\t")
                if before in old:
                    paths[before].add(after)
    wanted = old | {m for group in paths.values() for m in group}
    with files[_ARCHIVE + _XREF].open() as stream:
        for line in stream:
            if not line.startswith(("biggM:", "bigg.metabolite:", "keggC:", "chebi:")):
                continue
            ref, mid, *fields = line.rstrip("\n").split("\t")
            if "secondary/obsolete/fantasy identifier" in fields:
                continue
            if ref.startswith("bigg"):
                direct[ref].add(mid)
            elif mid in wanted:
                links[mid].add(ref)
    return paths, direct, links


def _addresses(base, legacy, refs):
    """Require both current BiGG aliases to select the same published branch."""
    paths, direct, links = refs
    candidates = direct.get("biggM:" + base, set())
    if len(legacy) != 1 or len(candidates) != 1 or candidates != direct.get("bigg.metabolite:" + base):
        return None
    mid, = candidates
    before, = legacy
    if mid not in paths.get(before, {before}):
        return None
    aliases = links.get(mid, ())
    kegg = {r[6:] for r in aliases if re.fullmatch("keggC:C[0-9]{5}", r)}
    if len(kegg) != 1:
        return None
    return mid, next(iter(kegg)), aliases


def _packet(db, namespace, code):
    row = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                     (namespace, code)).fetchone()
    return json.loads(row[0]) if row else {}


def _cross(db, code, spec, read, refs):
    name, f, z, xml = spec
    legacy, keys = xml.get("metanetx.chemical", set()), xml.get("inchikey", set())
    branch = _addresses(code.rsplit("_", 1)[0], legacy, refs)
    if not branch or len(keys) > 1 or not name:
        return
    mid, kid, linked = branch
    mnx = _packet(db, "MNX", mid)
    preferred = mnx.get("preferred", "")
    if not preferred.startswith("chebi:") or preferred not in linked:
        return
    cid = preferred.upper()
    record = read("MNX", mid)
    if (not record or record[1:] != (f, z)
            or record != read("KEGG", kid) or record != read("Rhea", cid)):
        return
    graph = record[0]
    key = mnx.get("inchikey")
    chebi = _packet(db, "Rhea", cid)
    kegg = _packet(db, "KEGG", kid)
    if (not key or key != chebi.get("inchikey") or key != kegg.get("historical_inchikey")
            or (keys and keys != {key}) or _strict(graph, f, z, key) != graph
            or (not keys and name.casefold() != chebi["name"].casefold())):
        return
    return record, dict(mnx=mid, legacy=sorted(legacy), branches=sorted(refs[0].get(next(iter(legacy)), legacy)),
                        chebi=cid, kegg=kid, inchikey=key)

_SOURCES = """CREATE TABLE cross_bigg_source(accession TEXT PRIMARY KEY,
    child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    CHECK((child IS NOT NULL)=(decision='exact_column'))) WITHOUT ROWID"""


def _resolve(db, code, spec, read, refs):
    packet = _packet(db, "BiGG", code)
    name, f, z, xml = spec
    if ((packet.get("source"), packet.get("id"), packet.get("name")) != ("BiGG", code, name)
            or (packet["xml_formula"], packet["xml_charge"]) != (f, z)
            or set(packet["mnx"]) != xml.get("metanetx.chemical", set())
            or set(packet["inchikey"]) != xml.get("inchikey", set())):
        raise ValueError("Changed BiGG XML identity: " + code)
    proof = dict(provenance=packet.get("structure_source"))
    value = read("BiGG", code)
    if value:
        g, formula, charge = value
        key = packet.get("graph_inchikey")
        if (not key or (f and f != formula) or (z is not None and z != charge)
                or _strict(g, formula, charge, key) != g
                or packet["inchikey"] and packet["inchikey"] != [key]):
            return
        if not f or z is None:
            if (packet.get("structure_source") != "publisher_key"
                    or packet["inchikey"] != [key] or xml.get("inchikey") != {key}):
                return
            proof.update(provenance="verified_xml_key_missing_composition", xml_formula=f, xml_charge=z)
            f, z = formula, charge
        proof.update(inchikey=key)
    elif f and z is not None and not packet["smiles"] and packet.get("structure_issue") in {
            "competing_graphs", "no_joint_graph_support", "no_matching_graph"}:
        link = _cross(db, code, spec, read, refs)
        if not link:
            return
        value, extra = link
        proof.update(extra, provenance="current_bigg_mnx_chebi_kegg")
    else:
        return
    return dict(proof, graph=value[0], formula=f, charge=z, name=name)


def _check_source(packet, xml, resolve, lookup):
    if issue := _scope(packet):
        return issue, None, {}
    rid = packet["id"]
    if not packet["xml_confirmed"] or rid not in xml or packet.get("projection"):
        return "no_bigg_original", None, {}
    terms = _bigg_terms(packet["equation"])
    if ([list(t) for t in terms] != packet["terms"] or sorted(terms) != sorted(xml[rid][0])
            or packet["ec"] != xml[rid][1]):
        raise ValueError("BiGG TSV and XML disagree: " + rid)
    issue, typed = _typed_terms(packet)
    if issue:
        return issue, None, {}
    drawings = {k: resolve(k) for k, _, _ in typed}
    if not all(drawings.values()):
        return "unresolved_compound", None, dict(missing=sorted(k for k, d in drawings.items() if not d))
    if balance([(drawings[m]["formula"], drawings[m]["charge"], q) for m, _, q in typed]):
        return "unbalanced_source", None, {}
    key = signature([(drawings[m]["graph"], site, q) for m, site, q in typed])
    if not key:
        return "degenerate_column", None, {}
    digest = _encode_key(key)
    detail = dict(source="BiGG", accession=rid, equation=packet["equation"], terms=packet["terms"],
                  packet=packet, molecules=drawings, chemical_key=digest, annotation_transfer=False)
    if digest not in lookup:
        return "no_strict_target", None, detail
    return "exact_column", lookup[digest], detail


def _sources(db, files):
    species, xml = _read_xml(files[_XML])
    refs = _references(files, species)
    read = _source_reader(db, {})
    lookup = {}
    for key, child in db.execute("SELECT chemical_key,id FROM replay_equation WHERE strict_structure"):
        if not key or key in lookup:
            raise ValueError("Missing or duplicate strict registration")
        lookup[key] = child

    @lru_cache(None)
    def resolve(code):
        return _resolve(db, code, species[code], read, refs)

    counts, rescued = Counter(), Counter()
    ids = set()
    for row in _rows(files[_BIGG], csv.QUOTE_NONE):
        acc = row["bigg_id"]
        raw, existing = db.execute("""SELECT packet,equation_id FROM annotation_source
            WHERE source='BiGG' AND accession=?""", (acc,)).fetchone()
        packet = json.loads(raw)
        if ((packet["source"], packet["id"], packet["equation"]) != ("BiGG", acc, row["reaction_string"])
                or packet["xml_confirmed"] != (acc in xml)):
            raise ValueError("BiGG raw record has changed: " + acc)
        status, child, proof = _check_source(packet, xml, resolve, lookup)
        if child and existing and child != existing:
            status, child, proof = "competing_registration", None, dict(existing=existing, target=child)
        if child:
            crossed = [k for k, v in proof["molecules"].items()
                       if v["provenance"] == "current_bigg_mnx_chebi_kegg"]
            proof["crossed"] = sorted(crossed)
            rescued.update(crossed)
        counts[status] += 1
        ids.add(acc)
        db.execute("INSERT INTO cross_bigg_source VALUES(?,?,?,?)", (acc, child, status, dump(proof)))
    n, = db.execute("""SELECT count(*) FROM annotation_source WHERE source='BiGG'
                     AND json_extract(packet,'$.projection') IS NULL""").fetchone()
    if len(ids) != n or not xml.keys() <= ids:
        raise ValueError("Incomplete BiGG review")
    db.execute("CREATE INDEX cross_bigg_by_child ON cross_bigg_source(child)")
    return dict(records=n, decisions=dict(counts), cross_checked_molecules=len(rescued))


def _cases(db):
    """Revisit R18 pairs blocked on originals; preserve other rejection causes."""
    for p, subs, raw in db.execute("""SELECT parent,substitutions,detail FROM finite_missing_trial
            WHERE decision='no_independent_target_original' ORDER BY parent"""):
        d = json.loads(raw)
        yield p, d["target"], "finite_missing_trial", json.loads(subs), d
    for p, c, raw in db.execute("""SELECT parent,child,detail FROM finite_legacy
            WHERE decision='no_independent_original_pair' ORDER BY parent,child"""):
        d = json.loads(raw)
        yield p, c, "finite_legacy", d["substitutions"], d
    for p, raw in db.execute("""SELECT parent,detail FROM domain_fragment
            WHERE decision='no_independent_original' ORDER BY parent"""):
        for t in json.loads(raw)["trials"]:
            if t["decision"] == "no_independent_original":
                yield p, t["target"], "domain_fragment", {}, t


def _terms(db, rid, changes):
    rows = db.execute("""SELECT mid,role,q,smiles,formula,charge FROM annotation_term t
        JOIN finite_compound c ON c.id=t.mid WHERE equation_id=? ORDER BY slot""", (rid,))
    slots, ledger = [], []
    for mid, role, q, graph, f, z in rows:
        g = changes.get(mid, graph)
        if not g or _strict(g, f, z) != g:
            raise ValueError("Non-strict graph in replay: " + mid)
        slots.append([mid, role, q, g])
        ledger.append((f, z, Fraction(q)))
    key = signature([(g, r, Fraction(q)) for _, r, q, g in slots])
    if not key or balance(ledger):
        raise ValueError("Invalid column in replay: " + rid)
    return slots, key


def _redirect(db, parent, sub, proof, key):
    """Recheck both the historical source and the complete R18 substitution."""
    if not sub:
        raise ValueError("Empty historical redirect")
    for mid, graph in sub.items():
        row = db.execute("""SELECT a.decision,b.decision FROM finite_missing a
            JOIN finite_missing_member b USING(mid) WHERE a.mid=? AND b.graph=?""", (mid, graph)).fetchone()
        if not row or tuple(row) != ("supported_redirect", "supported_redirect"):
            raise ValueError("Unverified substitution: " + mid)
    slots, actual = _terms(db, parent, sub)
    if (actual != key or slots != proof["terms"] or not set(sub) <= {t[0] for t in slots}
            or not proof["parent_originals"]):
        raise ValueError("Inconsistent historical substitution: " + parent)
    originals = []
    for entry in proof["parent_originals"]:
        if entry["decision"] != "verified_column":
            continue
        raw = db.execute("""SELECT packet FROM annotation_origin JOIN annotation_source
            USING(source,accession) WHERE source='ModelSEED' AND prior_id=? AND accession=?""",
                         (parent, entry["accession"])).fetchone()
        if (not raw or entry["packet"] != json.loads(raw[0])
                or entry["packet"]["id"] != entry["accession"] or not entry["proof"].get("slots")):
            raise ValueError("Inconsistent historical source: " + parent)
        originals.append(entry)
    if not originals:
        raise ValueError("Missing historical source: " + parent)
    return originals


def _decision(origin, original, evidence):
    if origin == "domain_fragment" and original["compensations"]:
        return "membrane_proton_shift"
    if not evidence:
        return "no_independent_bigg_original"
    if origin == "finite_legacy":
        return "child_only_no_class_proof"
    if origin == "domain_fragment":
        return "separate_fragment_review_required"
    if origin != "finite_missing_trial":
        raise ValueError("Unexpected relation origin: " + origin)
    return "registered"


def _compare(db, p, c, origin, changes, proof):
    row = db.execute("""SELECT a.partition,b.partition,b.chemical_key FROM replay_equation a,
            replay_equation b WHERE a.id=? AND b.id=? AND b.strict_structure""", (p, c)).fetchone()
    if not row or p == c or row[0] != row[1] or row[2] != proof["chemical_key"]:
        raise ValueError("Invalid earlier proposed column: " + p)
    info = dict(origin=origin, annotation_transfer=False, target=c, chemical_key=row[2],
                parent_originals=[], originals=[])
    if origin == "finite_missing_trial":
        slots, key = _terms(db, c, {})
        if slots != proof["target_terms"] or _encode_key(key) != row[2]:
            raise ValueError("Changed target: " + c)
        info["parent_originals"] = _redirect(db, p, changes, proof, key)
        info.update(target_terms=slots, terms=proof["terms"], partition=row[0])
    for acc, raw in db.execute("""SELECT accession,detail FROM cross_bigg_source s
            WHERE child=? AND decision='exact_column' AND NOT EXISTS (
            SELECT 1 FROM annotation_origin o WHERE o.prior_id=? AND o.source='BiGG'
            AND o.accession=s.accession) ORDER BY accession""", (c, p)):
        data = json.loads(raw)
        if p in data["packet"]["prior_targets"]:
            continue
        if data["chemical_key"] != row[2]:
            raise ValueError("Source graph signature changed: " + acc)
        if origin == "finite_missing_trial":
            def read(ns, code):
                item = data["molecules"][code]
                return item["graph"], item["formula"], item["charge"]

            if _original(data["packet"], key, read) != "exact_column":
                raise ValueError("Original does not match target slots: " + acc)
            info["originals"].append(data)
        else:
            info["originals"].append(dict(source="BiGG", accession=acc))
    return _decision(origin, proof, info["originals"]), info


def audit(root, db):
    files = {path: _check(Path(root) / path, sha) for path, sha in _INPUTS.items()}
    db.execute(_SOURCES)
    db.execute(_TABLE)
    counts, origins = Counter(), Counter()
    with rdBase.BlockLogs():
        sources = _sources(db, files)
        for p, c, origin, changes, proof in _cases(db):
            decision, info = _compare(db, p, c, origin, changes, proof)
            counts[decision] += 1
            origins[origin] += 1
            db.execute("INSERT INTO cross_bigg VALUES(?,?,?,?,?)", (p, c, decision, dump(changes), dump(info)))
    if (db.execute("""SELECT parent FROM cross_bigg WHERE decision='registered'
                GROUP BY parent HAVING count(*)>1""").fetchone()
            or db.execute("""SELECT parent,child FROM cross_bigg WHERE decision='registered'
                INTERSECT SELECT parent,child FROM replay_active_instance""").fetchone()):
        raise ValueError("Competing or previously registered relation")
    return dict(sources=sources, origins=dict(origins), pairs=sum(counts.values()),
                decisions=dict(counts), registered=counts["registered"], sha256=_INPUTS)
