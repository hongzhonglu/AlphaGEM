"""R19: retain complete BiGG originals without an existing strict column.

A source drawing is available for inspection only. Other compartments in
the same release, prior assignment addresses and projected copies cannot
supply an independent source or grant an EC or a model reaction.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_cross_bigg import _BIGG, _INPUTS, _XML
from .agd_expand_witness import _compatible, _strict
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_original_forms import _ledger
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_union_catalogue import _encode_key, _typed_terms
from .agd_union_models import _bigg_terms
from .agd_union_prepare import dump


_TABLE = """CREATE TABLE cross_drawing(accession TEXT PRIMARY KEY REFERENCES cross_bigg_source,
    chemical_key TEXT NOT NULL, decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID"""


def _verify(acc, data, packet):
    if (packet != data["packet"] or (packet["source"], packet["id"]) != ("BiGG", acc)
            or not packet.get("xml_confirmed") or packet.get("projection")
            or packet["equation"] != data["equation"] or packet["terms"] != data["terms"]
            or [list(t) for t in _bigg_terms(packet["equation"])] != packet["terms"]):
        raise ValueError("Changed BiGG original: " + acc)
    err, column = _typed_terms(packet)
    if err or set(data["molecules"]) != {cid for cid, _, _ in column}:
        raise ValueError("Inconsistent molecular coverage: " + acc)
    spec = {}
    for cid, value in data["molecules"].items():
        g, f, z = value["graph"], value["formula"], value["charge"]
        if not g or not value["inchikey"] or _strict(g, f, z, value["inchikey"]) != g:
            raise ValueError("Invalid source structure: " + cid)
        spec[cid] = g, f, z
    key = signature([(spec[m][0], k, q) for m, k, q in column])
    if (not key or _encode_key(key) != data["chemical_key"]
            or balance([(*spec[m][1:], q) for m, _, q in column])
            or _original(packet, key, lambda ns, cid: spec[cid]) != "exact_column"):
        raise ValueError("Inconsistent full source column: " + acc)
    return key, column, spec


def _skeleton(graph):
    mol = Chem.MolFromSmiles(graph) if graph else None
    return Chem.MolToSmiles(mol, isomericSmiles=False) if mol else None


def _prior(column, spec, historical):
    """Determine whether known stereochemistry conflicts with this original."""
    by_core = defaultdict(set)
    for g, _, _ in spec.values():
        by_core[_skeleton(g)].add(g)
    if any(len(gs) != 1 for gs in by_core.values()):
        return "ambiguous_alignment", {}
    changes, issues, old = {}, {}, []
    for mid, role, q, graph in historical:
        core = _skeleton(graph)
        if not core or core not in by_core:
            return "different_skeleton", {}
        candidate, = by_core[core]
        old.append((candidate, role, Fraction(q)))
        if candidate != graph:
            changes[mid] = dict(before=graph, source=candidate)
            if not _compatible(graph, candidate):
                issues[mid] = "stereo_conflict"
    if signature(old) != signature([(spec[m][0], k, q) for m, k, q in column]):
        return "different_stoichiometry_or_site", {}
    if issues:
        return "stereo_conflict", dict(changes=changes, issues=issues)
    return ("unassigned_stereo" if changes else "same_graph"), dict(changes=changes)


def _addresses(db, digest):
    records = []

    def add(table, key, query):
        for row in db.execute(query, (key,)):
            records.append(dict(table=table, parent=row[0], ordinal=row[1], decision=row[2]))

    add("variant_assignment", digest, """SELECT parent,ordinal,decision FROM variant_assignment
        WHERE chemical_key=? ORDER BY parent,ordinal""")
    add("replay_trial", digest, """SELECT parent,ordinal,decision FROM replay_trial
        WHERE assignment_id=(SELECT id FROM replay_assignment WHERE chemical_key=?)
        ORDER BY parent,ordinal""")
    add("witness_origin", digest, """SELECT parent,ordinal,decision FROM witness_origin
        WHERE assignment_id IN (SELECT id FROM replay_assignment WHERE chemical_key=?1
        UNION SELECT id FROM witness_extra WHERE chemical_key=?1) ORDER BY parent,ordinal""")
    add("domain_record", digest, """SELECT parent,ordinal,decision FROM domain_record
        WHERE chemical_key=? ORDER BY parent,ordinal""")
    add("finite_inverse_match", digest, """SELECT parent,ordinal,decision FROM finite_inverse_match
        WHERE chemical_key=? ORDER BY parent,ordinal""")
    for p, origin, ident in db.execute("""SELECT parent,source,source_id FROM ionic_assignment_origin
            WHERE assignment_id=(SELECT id FROM ionic_assignment WHERE chemical_key=?)
            ORDER BY parent,source,source_id""", (digest,)):
        records.append(dict(table="ionic_assignment_origin", parent=p, origin=origin, source_id=ident))
    return records


def _reason(packet, exemplar, read, aliases):
    """An exact primary drawing is required. Record near matches separately."""
    key, column, spec = exemplar
    if packet.get("projection"):
        return "projection", {}
    if packet["source"] == "MNX":
        return "cross_reference_only", {}
    status = _original(packet, key, read)
    if status == "exact_column":
        if set(packet.get("refs", {}).get("BiGG", ())) & aliases:
            return "shared_bigg_lineage", {}
        return "independent_column", {}
    if status == "different_column":
        err, left = _typed_terms(packet)
        if not err:
            other = {m: read(packet["source"], m) for m, _, _ in left}
            if set(other).isdisjoint(spec) and all(other.values()):
                check, proof = _ledger(left, column, {**other, **spec})
                if check == "verified_column":
                    return "distinct_ionic_form", dict(ledger=proof)
    return status, {}


def _other_sources(db, groups, direct):
    """Search all non-BiGG packets by primary links and graphs on both sides.

    Two rare graphs only limit *near* matches. Any full matching original
    necessarily contains both selected graphs, including their stereochemistry.
    """
    read = _source_reader(db, {})
    by_graph = defaultdict(set)
    for ns, cid, g in db.execute("""SELECT source,accession,graph FROM annotation_molecule
            WHERE source!='BiGG' AND graph!=''"""):
        by_graph[g].add((ns, cid))
    anchors = defaultdict(set)
    backward = {}
    for digest, group in groups.items():
        key, column, spec = group["example"]
        for sign in (False, True):
            g = min((spec[m][0] for m, _, q in column if (q > 0) == sign),
                    key=lambda s: (len(by_graph[s]), s))
            for ns, code in by_graph[g]:
                anchors[ns, code].add((digest, sign))
        for alias in group["aliases"]:
            backward[alias] = digest
    counts = Counter()
    for ns, acc, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
            WHERE source!='BiGG' ORDER BY source,accession"""):
        packet = json.loads(raw)
        counts[ns] += 1
        matches = set()
        for code, _, _ in packet["terms"]:
            matches.update(anchors.get((ns, code), ()))
        addresses = {dg for dg, sign in matches if sign and (dg, False) in matches}
        addresses.update(direct.get((ns, acc), ()))
        addresses.update(backward[a] for a in packet.get("refs", {}).get("BiGG", ()) if a in backward)
        for digest in addresses:
            group = groups[digest]
            if packet["source"] != ns or packet["id"] != acc:
                raise ValueError("Unexpected source accession")
            decision, checked = _reason(packet, group["example"], read, group["aliases"])
            item = dict(source=ns, accession=acc, decision=decision, equation=packet["equation"], **checked)
            if decision == "independent_column":
                group["originals"].append(dict(item, terms=packet["terms"]))
            else:
                group["related_sources"].append(item)
    return dict(counts)


def _status(originals, prior, locations):
    if originals:
        return "corroborated_source_only"
    if any(x["decision"] == "stereo_conflict" for x in prior):
        return "prior_stereo_conflict"
    if locations:
        return "address_without_independent_original"
    if prior:
        return "prior_without_independent_original"
    return "no_prior_or_independent_original"


def audit(root, db):
    files = {f: _INPUTS[f] for f in (_XML, _BIGG)}
    for path, sha in files.items():
        _check(Path(root) / path, sha)
    db.execute(_TABLE)
    db.execute("CREATE INDEX cross_drawing_by_key ON cross_drawing(chemical_key)")
    groups, direct = {}, defaultdict(set)
    drawings = {}
    states, other = Counter(), Counter()
    with rdBase.BlockLogs():
        for acc, raw, original in db.execute("""SELECT b.accession,b.detail,s.packet
                FROM cross_bigg_source b JOIN annotation_source s USING(accession)
                WHERE b.decision='no_strict_target' AND s.source='BiGG' AND s.equation_id IS NULL
                ORDER BY b.accession"""):
            data, packet = json.loads(raw), json.loads(original)
            verified = _verify(acc, data, packet)
            key, column, spec = verified
            digest = data["chemical_key"]
            if digest not in groups:
                if db.execute("SELECT id FROM replay_equation WHERE strict_structure AND chemical_key=?",
                              (digest,)).fetchone():
                    raise ValueError("Existing strict target claimed absent: " + acc)
                groups[digest] = dict(aliases=set(), example=verified, addresses=_addresses(db, digest),
                                      originals=[], related_sources=[])
            group = groups[digest]
            if group["example"][0] != key:
                raise ValueError("Conflicting source signatures")
            group["aliases"].add(acc)
            detail = {k: data[k] for k in ("source", "accession", "terms", "equation", "molecules", "chemical_key")}
            detail.update(prior=[], registered=False, annotation_transfer=False)
            for ns, links in packet["refs"].items():
                for item in links:
                    direct[ns, item].add(digest)
            for parent, in db.execute("""SELECT prior_id FROM annotation_origin
                    WHERE source='BiGG' AND accession=? ORDER BY prior_id""", (acc,)):
                old = list(db.execute("""SELECT t.mid,t.role,t.q,c.smiles FROM annotation_term t
                    JOIN finite_compound c ON c.id=t.mid WHERE equation_id=? ORDER BY slot""", (parent,)))
                label, result = _prior(column, spec, old) if old else ("historical_id_only", {})
                detail["prior"].append(dict(parent=parent, decision=label, **result))
                for ns, sid in db.execute("SELECT source,accession FROM annotation_origin WHERE prior_id=?", (parent,)):
                    direct[ns, sid].add(digest)
            drawings[acc] = detail
        scanned = _other_sources(db, groups, direct)
        for digest, group in groups.items():
            other.update(x["decision"] for x in group["related_sources"])
            for acc in sorted(group["aliases"]):
                detail = drawings[acc]
                detail.update(aliases=sorted(group["aliases"]), addresses=group["addresses"],
                              originals=group["originals"], related_sources=group["related_sources"])
                status = _status(group["originals"], detail["prior"], group["addresses"])
                states[status] += 1
                db.execute("INSERT INTO cross_drawing VALUES(?,?,?,?)", (acc, digest, status, dump(detail)))
    return dict(records=len(drawings), signatures=len(groups), decisions=dict(states),
                corroborated=sum(bool(x["originals"]) for x in groups.values()), scanned=scanned,
                related=dict(other), sha256=files)
