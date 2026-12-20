"""R20: restore blocked BiGG XML columns from primary compound drawings.

A historical accession is only a locator. The XML key, or a uniquely
reciprocal identifier plus two matching published drawings and the exact
name, is required. No direction, EC, parent reassignment, or flux is inferred.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path
import re

from rdkit import rdBase

from .agd_cross_bigg import _check_source, _INPUTS, _references, _resolve
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_witness import _OWL, _strict
from .agd_ez_index import _composition
from .agd_formula_graph import _concrete
from .agd_formula_trace import _check, _rows
from .agd_ionic_sites import prove
from .agd_position_rules import assess
from .agd_reconcile_inorganic import _source_reader
from .agd_replay_forms import _screen
from .agd_union_models import _BIGG, _XML, _read_xml
from .agd_union_prepare import dump
from .agd_variant_sources import _ontology
from .agd_witness_labels import _same_owl


_FILES = {**_INPUTS, _CHEBI: _CHEBI_SHA}
_NAMESPACES = {"chebi": "ChEBI", "metanetx.chemical": "MNX", "seed.compound": "ModelSEED",
               "kegg.compound": "KEGG", "biocyc": "MetaCyc"}
_SCHEMA = (
    """CREATE TABLE direct_xml_member(mid TEXT PRIMARY KEY,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE direct_xml(accession TEXT PRIMARY KEY REFERENCES cross_bigg_source,
        child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        CHECK((child IS NOT NULL)=(decision='exact_column'))) WITHOUT ROWID""",
)


def _addresses(mid, fields, refs):
    """Retain a split only if both primary BiGG namespaces point to the same branch."""
    branches, reverse, linked = refs
    base = mid.rsplit("_", 1)[0]
    old = fields.get("metanetx.chemical", set())
    current = reverse.get("biggM:" + base, set())
    direct = {(ns, key.removeprefix("META:")) for field, ns in _NAMESPACES.items()
              for key in fields.get(field, ())}
    address = None
    if len(old) == len(current) == 1 and current == reverse.get("bigg.metabolite:" + base):
        before, = old
        after, = current
        if after in branches.get(before, {before}):
            address = after
            direct.add(("MNX", after))
            for value in linked.get(after, ()):
                if value.startswith("keggC:"):
                    direct.add(("KEGG", value[6:]))
                elif value.startswith("chebi:"):
                    direct.add(("ChEBI", value.upper()))
    return address, direct


def _chebi_ids(path, wanted):
    """The same full key can hide distinct ionic or tautomeric drawings."""
    ids = set()
    header = re.compile(f'<rdf:Description rdf:about="{re.escape(_OWL)}([0-9]+)">')
    cid = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                match = header.match(line)
                cid = "CHEBI:" + match[1] if match else None
            elif cid and line.startswith("<chemrof:inchi_key_string"):
                if line.partition(">")[2].partition("<")[0] in wanted:
                    ids.add(cid)
    return ids


def _bank(db, path, tokens, wanted):
    """Strict, non-projected originals. Deduplicate by full graph, not by key."""
    records, indexed, seen = defaultdict(dict), defaultdict(set), defaultdict(set)

    def add(source, code, graph, f, z, key, names, owl=None):
        token = source, code
        if (token not in tokens and key not in wanted) or not key or not f or not re.fullmatch(r"-?[0-9]+", str(z)):
            return
        z = int(z)
        if key in wanted:
            seen[key].add((f, z))
        g = _strict(graph, f, z, key)
        if not g or owl is not None and not _same_owl(owl, g, f, z, key):
            return
        record = dict(source=source, accession=code, graph=g, formula=f, charge=z, inchikey=key,
                      names=sorted(n for n in names if n))
        records[token][g] = record
        if key in wanted:
            indexed[key].add(token)

    for ns, mid, text in db.execute("""SELECT source,accession,packet FROM annotation_molecule
        WHERE source IN ('MNX','KEGG','MetaCyc','ModelSEED')"""):
        obj = json.loads(text)
        if (obj["source"], obj["id"]) != (ns, mid):
            raise ValueError("Molecule accession changed: " + mid)
        if obj.get("obsolete") or obj.get("projection") or mid in {"MNXM01", "MNXM02", "MNXM03"}:
            continue
        key = obj.get("inchikey") or obj.get("graph_inchikey") or obj.get("historical_inchikey")
        add(ns, mid, obj.get("smiles"), obj.get("formula"), obj.get("charge"), key, [obj.get("name")])
    codes = {m for ns, m in tokens if ns == "ChEBI"} | _chebi_ids(path, wanted)
    owl, _ = _ontology(path, codes)
    for cid, row in owl.items():
        add("ChEBI", cid, row.get("smiles_string"), row.get("generalized_empirical_formula"),
            row.get("charge"), row.get("inchi_key_string"), row.get("names", ()), row)
    return records, indexed, seen


def _label_conflict(name, evidence):
    """A full key on the wrong enantiomer/epimer label is not a certificate."""
    names = [n.casefold() for r in evidence for n in r["names"]]
    label = name.casefold()
    if label.startswith(("l-", "d-")):
        opposite = ("d-" if label.startswith("l-") else "l-") + label[2:]
        if opposite in names:
            return "opposing_stereo_series"
    pattern = r"(\d+)[ -]epi[ -]([^()]+)"
    parent = re.fullmatch(pattern, label)
    if parent and any(m[1] != parent[1] and m[2].strip() == parent[2].strip()
                      for n in names if (m := re.match(pattern, n))):
        return "opposing_epimer_position"
    return ""


def _decide(packet, current, direct, bank):
    """Check every eligible record. Never rank competing structures by popularity."""
    records, indexed, seen = bank
    name, f, z = packet["name"], packet["xml_formula"], packet["xml_charge"]
    keys = packet["inchikey"]
    info = dict(original=packet, current_mnx=current, addresses=sorted(direct), evidence=[])
    if len(keys) > 1:
        return "competing_xml_keys", info
    if f and re.search(r"[*]|[RX](?![a-z])", f):
        return "class_or_unknown_formula", info
    key = keys[0] if keys else ""
    if not key and not direct:
        return "no_xml_structure_link", info
    if not key and (not f or z is None):
        return "missing_xml_composition", info
    matches = defaultdict(list)
    for token in sorted(direct | indexed.get(key, set())):
        for graph, record in records.get(token, {}).items():
            if ((key and key != record["inchikey"])
                    or (f and _composition(f) != _composition(record["formula"]))
                    or (z is not None and z != record["charge"])):
                continue
            matches[graph].append(record)
    info["evidence"] = [s for records_for_graph in matches.values() for s in records_for_graph]
    original = packet["smiles"]
    if not matches:
        if original:
            return "original_" + _concrete(original), info
        if key:
            forms = sorted(seen.get(key, ()))
            info["published_forms"] = forms
            if not forms:
                return "unavailable_full_key", info
            if all((f and _composition(f) != _composition(sf)) or (z is not None and z != sz)
                   for sf, sz in forms):
                return "key_composition_conflict", info
            return "key_without_strict_drawing", info
        return "no_compatible_linked_graph", info
    if len(matches) != 1:
        return "competing_graphs", info
    graph, = matches
    evidence = matches[graph]
    if conflict := _label_conflict(name, evidence):
        return conflict, info
    if not key:
        if not current or not any(r["source"] == "MNX" and r["accession"] == current for r in evidence):
            return "unverified_mnx_branch", info
        primary = [r for r in evidence if r["source"] != "MNX"]
        if not primary:
            return "no_non_mnx_original", info
        if not name or not any(name.casefold() == n.casefold() for r in primary for n in r["names"]):
            return "no_original_name_match", info
    chosen = evidence[0]
    formula, charge, full_key = chosen["formula"], chosen["charge"], chosen["inchikey"]
    if original and graph != original:
        ledger = prove(name, (original, packet["formula"], packet["charge"]), (graph, formula, charge))
        if not ledger or ledger["delta"] or ledger["stereo"] or not ledger["ionic"]:
            return "original_drawing_conflict", info
        info["ionic_replay"] = ledger
    reason = _screen((name, formula, charge, ""), graph, True)
    position, report = assess(name, graph, graph)
    info.update(position=position, position_check=report)
    if reason or position == "conflict":
        return reason or "name_position_conflict", info
    info.update(graph=graph, formula=formula, charge=charge, inchikey=full_key, name=name,
                provenance="direct_xml_full_key" if key else "reciprocal_xml_named_graph")
    return "verified", info


def _members(db, files, species, refs, ids):
    addresses = {m: _addresses(m, species[m][3], refs) for m in ids}
    bank = _bank(db, files[_CHEBI], {token for current, tokens in addresses.values() for token in tokens},
                 {key for m in ids for key in species[m][3].get("inchikey", ())})
    checked, counts = {}, Counter()
    for mid in sorted(ids):
        name, f, z, xml = species[mid]
        raw, = db.execute("SELECT packet FROM annotation_molecule WHERE source='BiGG' AND accession=?",
                          (mid,)).fetchone()
        obj = json.loads(raw)
        if ((obj["source"], obj["id"], obj["name"], obj["xml_formula"], obj["xml_charge"])
                != ("BiGG", mid, name, f, z) or set(obj["inchikey"]) != xml.get("inchikey", set())
                or set(obj["mnx"]) != xml.get("metanetx.chemical", set())):
            raise ValueError("XML source changed: " + mid)
        state, info = _decide(obj, *addresses[mid], bank)
        if state == "verified":
            checked[mid] = info
        db.execute("INSERT INTO direct_xml_member VALUES(?,?,?)", (mid, state, dump(info)))
        counts[state] += 1
    return checked, dict(counts)


def _columns(db, files, species, xml, refs, missing, verified):
    read = _source_reader(db, {})
    strict = {}
    for rid, key in db.execute("SELECT id,chemical_key FROM replay_equation WHERE strict_structure"):
        if not key or key in strict:
            raise ValueError("Duplicate or absent strict key: " + rid)
        strict[key] = rid
    prior = {r for r, in db.execute("SELECT id FROM cross_outcome WHERE NOT strict_structure AND NOT children")}
    ids = {m for group in missing.values() for m in group}

    @lru_cache(None)
    def old(mid):
        return _resolve(db, mid, species[mid], read, refs)

    def resolve(mid):
        return verified.get(mid) if mid in ids else old(mid)

    states, affected, children, labels = Counter(), set(), set(), defaultdict(set)
    visited = set()
    for row in _rows(files[_BIGG], csv.QUOTE_NONE):
        acc = row["bigg_id"]
        if acc not in missing:
            continue
        visited.add(acc)
        raw, existing = db.execute("""SELECT packet,equation_id FROM annotation_source
            WHERE source='BiGG' AND accession=?""", (acc,)).fetchone()
        packet = json.loads(raw)
        mids = {m for m, _, _ in packet["terms"]}
        if ((packet["source"], packet["id"], packet["equation"]) != ("BiGG", acc, row["reaction_string"])
                or not packet["xml_confirmed"] or acc not in xml or packet.get("projection")
                or {m for m in mids if not old(m)} != set(missing[acc])):
            raise ValueError("Changed R19 source issue: " + acc)
        status, child, proof = _check_source(packet, xml, resolve, strict)
        if status == "exact_column" and existing and existing != child:
            proof.update(existing=existing, rejected_target=child)
            status, child = "competing_registration", None
        if status == "exact_column":
            children.add(child)
        if status != "unresolved_compound":
            proof.update(molecules={m: resolve(m) for m in sorted(mids)}, terms=packet["terms"], packet=packet,
                         equation=packet["equation"], crossed=missing[acc])
        origins = [p for p, in db.execute("""SELECT prior_id FROM annotation_origin
            WHERE source='BiGG' AND accession=? ORDER BY prior_id""", (acc,))]
        parents = sorted(prior.intersection(origins))
        affected.update(parents)
        labels[status].update(parents)
        proof.update(source="BiGG", accession=acc, prior_ids=origins, unresolved_parents=parents,
                     previous_missing=missing[acc], annotation_transfer=False)
        db.execute("INSERT INTO direct_xml VALUES(?,?,?,?)", (acc, child, status, dump(proof)))
        states[status] += 1
    if visited != missing.keys() or len(affected) != 1891:
        raise ValueError("Incomplete BiGG R19 review")
    db.execute("CREATE INDEX direct_xml_child ON direct_xml(child)")
    return dict(decisions=dict(states), unique_children=len(children), exact=states["exact_column"],
                affected=len(affected), affected_by_decision={k: len(v) for k, v in labels.items()})


def audit(root, db):
    """Append separate evidence tables to a working copy. Never relabel a parent."""
    files = {p: _check(Path(root) / p, sha) for p, sha in _FILES.items()}
    missing = {a: json.loads(raw)["missing"] for a, raw in db.execute(
        "SELECT accession,detail FROM cross_bigg_source WHERE decision='unresolved_compound'")}
    ids = {m for group in missing.values() for m in group}
    if len(missing) != 18497 or len(ids) != 11617:
        raise ValueError("Unexpected R19 BiGG intake")
    for sql in _SCHEMA:
        db.execute(sql)
    species, xml = _read_xml(files[_XML])
    refs = _references(files, species)
    with rdBase.BlockLogs():
        verified, counts = _members(db, files, species, refs, ids)
        summary = _columns(db, files, species, xml, refs, missing, verified)
    return dict(summary, molecules=len(ids), members=counts, records=len(missing), sha256=_FILES)
