"""R20: replay Human-GEM and BiGG originals at exact R19 chemical addresses.

The two models can share a publication lineage. Neither their common VMH
identifiers nor a VMH projection is counted as independent chemical support.
The changed molecules need separate primary KEGG and ChEBI drawings.
No reaction, EC, compartment assignment or flux bound is modified here.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase

from .agd_expand_witness import _CHEBI, _FROZEN, _chebi, _strict
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_position_columns import positions
from .agd_reconcile_inorganic import _source_reader
from .agd_references import _REFERENCES
from .agd_replay_forms import _screen
from .agd_union_catalogue import _encode_key, _scope
from .agd_union_models import _PINS, _XML, _bigg_terms, _links, _read_xml
from .agd_union_prepare import dump


_, _HUMAN, _HUMAN_SHA = _REFERENCES["human"]
_OWL = "var/reaction-integration/" + _CHEBI
_INPUTS = {_HUMAN: _HUMAN_SHA, _OWL: _FROZEN[_CHEBI], _XML: _PINS[_XML]}
_TABLE = """CREATE TABLE direct_original(parent TEXT REFERENCES annotation_equation,
    ordinal INTEGER,source TEXT,accession TEXT,chemical_key TEXT NOT NULL,
    child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
    substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(parent,ordinal,source,accession),
    CHECK((child IS NOT NULL)=(decision='registered')),CHECK(parent<>child)) WITHOUT ROWID"""


def _read_human(path):
    compounds, reactions = {}, {}
    for _, node in ET.iterparse(path):
        if not node.tag.endswith(("}species", "}reaction")):
            continue
        fields = {k.split("}")[-1]: v for k, v in node.attrib.items()}
        sid = fields["id"]
        links = _links(v for t in node.iter() for v in t.attrib.values() if "identifiers.org" in v)
        if sid in compounds or sid in reactions:
            raise ValueError("Duplicate Human-GEM accession: " + sid)
        if node.tag.endswith("}species"):
            compounds[sid] = (fields.get("name", ""), fields.get("chemicalFormula", ""),
                              int(fields["charge"]) if "charge" in fields else None, fields["compartment"], links)
        else:
            terms = []
            for sign, side in ((-1, "listOfReactants"), (1, "listOfProducts")):
                for item in node.findall("{*}" + side + "/{*}speciesReference"):
                    q = Fraction(item.get("stoichiometry"))
                    if q <= 0 or item.get("constant") != "true":
                        raise ValueError("Non-fixed Human-GEM coefficient: " + sid)
                    terms.append((item.get("species"), sign * q))
            reactions[sid] = (fields.get("name", ""), terms, links)
        node.clear()
    return compounds, reactions


def _graphs(specs, read):
    """Use direct publisher links. Resolve no name-only or formula-only matches."""
    resolved = {}
    for mid, (_, f, z, site, refs) in specs.items():
        evidence = defaultdict(list)
        for ns, source in (("chebi", "Rhea"), ("kegg.compound", "KEGG"),
                           ("metanetx.chemical", "MNX"), ("vmhmetabolite", "BiGG")):
            for code in sorted(refs.get(ns, ())):
                acc = code + "_" + site if source == "BiGG" else code
                row = read(source, acc)
                if row and row[1:] == (f, z) and _strict(*row) == row[0]:
                    evidence[row[0]].append([source, acc])
        if len(evidence) == 1:
            resolved[mid] = next(iter(evidence.items()))
    return resolved


def _index(db, specs, reactions, graphs):
    addresses = defaultdict(list)
    for p, i, uid in db.execute("""SELECT w.parent,w.ordinal,w.assignment_id FROM witness_origin w
            JOIN cross_outcome o ON o.id=w.parent JOIN replay_origin a USING(parent,ordinal,assignment_id)
            WHERE o.structure='hypotheses_only' AND NOT o.children AND NOT o.strict_structure
            AND w.decision IN ('no_complete_molecular_evidence','no_joint_confirmation','unconfirmed_origin')
            ORDER BY w.parent,w.ordinal"""):
        addresses[uid].append((p, i))
    counts, hits = Counter(), []
    for sid, (name, terms, refs) in reactions.items():
        if not terms or not all(m in graphs for m, _ in terms):
            continue
        counts["complete"] += 1
        if balance([(*specs[m][1:3], q) for m, q in terms]):
            continue
        counts["balanced"] += 1
        key = signature([(graphs[m][0], specs[m][3], q) for m, q in terms])
        if not key:
            continue
        digest = _encode_key(key)
        for p, i in addresses.get("IA10_" + digest, ()):
            hits.append((p, i, sid, digest))
    return hits, dict(counts)


def _align(terms, specs, publisher):
    """Keep real compartments, all coefficients and the two sides together."""
    expected, mapping = [], {}
    for mid, q in terms:
        _, _, _, site, refs = specs[mid]
        if len(refs.get("vmhmetabolite", ())) != 1:
            return
        bid = next(iter(refs["vmhmetabolite"])) + "_" + site
        if bid in mapping.values():
            return
        mapping[mid] = bid
        expected.append((bid, site, q))
    actual = sorted((a, site, Fraction(q)) for a, site, q in publisher)
    for sign in (1, -1):
        if sorted((a, site, q * sign) for a, site, q in expected) == actual:
            return sign, mapping


def _publisher(db, human, packet, bigg, parent, info):
    _, terms, links = packet
    origin = {(s, acc) for s, acc in db.execute(
        "SELECT source,accession FROM annotation_origin WHERE prior_id=?", (parent,))}
    linked = [(ns, c) for ns, c in sorted(origin)
              if ns in ("BiGG", "VMH") and c in links.get("vmhreaction", ())]
    if len(linked) != 1:
        return "no_unique_publisher_link", None
    ns, acc = linked[0]
    info["via"] = [ns, acc]
    row = db.execute("""SELECT packet FROM annotation_source
                     WHERE source='BiGG' AND accession=?""", (acc,)).fetchone()
    if not row or acc not in bigg:
        return "no_bigg_primary", None
    source = json.loads(row[0])
    if (source["source"] != "BiGG" or source["id"] != acc or _scope(source)
            or not source.get("xml_confirmed") or source.get("projection")
            or source["terms"] != [list(t) for t in _bigg_terms(source["equation"])]
            or sorted(_bigg_terms(source["equation"])) != sorted(bigg[acc][0])):
        return "unconfirmed_bigg_primary", None
    match = _align(terms, human, source["terms"])
    if not match:
        return "publisher_site_or_coefficient_conflict", None
    sign, mapping = match
    if ns == "VMH":
        # Only a locator. Also demand both original models above.
        raw, = db.execute("""SELECT packet FROM annotation_source
                          WHERE source='VMH' AND accession=?""", (acc,)).fetchone()
        projected = json.loads(raw)
        decoded = [[a.removeprefix("vmhM:") + "_" + k.removeprefix("biggC:"),
                    k.removeprefix("biggC:"), q] for a, k, q in projected["terms"]]
        if (projected["id"] != acc or projected["source"] != ns or not projected.get("projection")
                or _align(terms, human, decoded) != match):
            return "projected_column_conflict", None
    info["originals"].append(dict(source="BiGG", accession=acc, equation=source["equation"],
                                  terms=source["terms"], orientation=sign, slots=mapping))
    return "", mapping


def _verify_changed(db, site, graph, owl):
    """Do not use parent or descendant cross-references as stereochemical proof."""
    _, f, z, _, refs = site
    ids, codes = refs.get("chebi", ()), refs.get("kegg.compound", ())
    if len(ids) != 1 or len(codes) != 1:
        return "missing_independent_drawings", {}
    cid, kid = next(iter(ids)), next(iter(codes))
    entry = owl.get(cid)
    data = dict(chebi=cid, kegg=kid)
    if (not entry or not entry[3] or entry[1:3] != (f, z) or _strict(*entry) != graph):
        return "different_or_incomplete_chebi", data
    row = db.execute("""SELECT packet,issue FROM annotation_molecule
                       WHERE source='KEGG' AND accession=?""", (kid,)).fetchone()
    if not row or row[1]:
        return "no_kegg_original", data
    record = json.loads(row[0])
    key = entry[3]
    data.update(chebi_original=entry, kegg_original=record)
    if (record["source"] != "KEGG" or record["id"] != kid or record.get("origin") != "structure_archive"
            or (record["formula"], record["charge"]) != (f, z)
            or _strict(record["smiles"], f, z, key) != graph):
        return "different_or_incomplete_kegg", data
    if record["historical_inchikey"] != key:
        return "historical_charge_or_key_conflict", data
    return "", data


def _replay(db, p, i, digest, specs):
    row = db.execute("""SELECT r.terms,a.terms,a.partition FROM replay_origin r
            JOIN replay_equation a ON a.id=r.parent
            WHERE r.parent=? AND r.ordinal=? AND r.assignment_id=?""", (p, i, "IA10_" + digest)).fetchone()
    terms, original, part = json.loads(row[0]), json.loads(row[1]), row[2]
    if sorted(t[:3] for t in terms) != sorted(original):
        return "changed_terms", {}, {}
    by_mid = {}
    for m, k, q, g in terms:
        if by_mid.setdefault(m, g) != g or _screen(specs[m], g, True):
            return "source_structure_conflict", {}, {}
    terms = [[m, k, q, by_mid[m]] for m, k, q in original]
    sub = {m: g for m, g in by_mid.items() if g != specs[m][3]}
    proof = dict(original_terms=original, terms=terms, partition=part)
    key = signature([(g, k, Fraction(q)) for m, k, q, g in terms])
    if (not key or _encode_key(key) != digest or not sub
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q, g in terms])):
        raise ValueError("Changed assignment signature: " + p)
    if any(status == "conflict" for status, _ in positions(specs, terms).values()):
        return "position_conflict", sub, proof
    return "", sub, proof


def _inspect(db, hit, stock):
    p, i, rid, digest = hit
    human, rxns, graphs, xml, bigg, owl, specs = stock
    name, terms, refs = rxns[rid]
    err, sub, info = _replay(db, p, i, digest, specs)
    info.update(chemical_key=digest, annotation_transfer=False, molecules={}, originals=[
        dict(source="Human-GEM", accession=rid, name=name,
             terms=[[m, human[m][3], str(q)] for m, q in terms])])
    if err:
        return err, sub, info
    err, mapping = _publisher(db, human, rxns[rid], bigg, p, info)
    if err:
        return err, sub, info
    confirmed = set()
    for mid, q in terms:
        name, f, z, site, links = human[mid]
        code = mapping[mid]
        old_name, bf, bz, old_links = xml[code]
        g, evidence = graphs[mid]
        key = Chem.MolToInchiKey(Chem.MolFromSmiles(g))
        item = info["molecules"][mid] = dict(name=name, formula=f, charge=z, site=site,
             graph=g, inchikey=key, links=evidence, bigg_id=code, bigg_name=old_name)
        if (bf, bz) != (f, z) or _strict(g, f, z, key) != g:
            return "publisher_composition_conflict", sub, info
        if old_links.get("inchikey") and old_links["inchikey"] != {key}:
            item["bigg_keys"] = sorted(old_links["inchikey"])
            return "publisher_key_conflict", sub, info
        if g in sub.values():
            issue, proof = _verify_changed(db, human[mid], g, owl)
            item["independent_drawings"] = proof
            if issue:
                return issue, sub, info
            confirmed.add(g)
        elif not any(ns != "MNX" for ns, _ in evidence):
            return "no_original_fixed_slot", sub, info
    if confirmed != set(sub.values()):
        raise ValueError("Unconfirmed substituted participant: " + p)
    registered = db.execute("""SELECT id FROM replay_equation
            WHERE chemical_key=? AND strict_structure""", (digest,)).fetchone()
    if registered:
        info["target"] = registered[0]
        return "registered", sub, info
    if info["partition"] == "transport" and db.execute("""SELECT 1 FROM ionic_trial
            WHERE parent=? AND decision='proton_mismatch'""", (p,)).fetchone():
        return "transport_proton_conflict", sub, info
    if db.execute("SELECT decision FROM ionic_decision WHERE parent=?", (p,)).fetchone()[0] != "no_registered_skeleton":
        return "possible_registered_ion_form", sub, info
    return "verified_drawing", sub, info


def _assign(results):
    """One structure per parent, one anchor per structure. Projections never anchor."""
    parents, groups = defaultdict(set), defaultdict(list)
    for hit, (state, _, proof) in results.items():
        parent, _, _, digest = hit
        if state in {"registered", "verified_drawing"}:
            parents[parent].add(digest)
        if state == "verified_drawing" and proof["via"][0] == "BiGG":
            groups[digest].append(hit)
    for hit, (state, sub, info) in sorted(results.items()):
        parent, _, _, digest = hit
        if state in {"registered", "verified_drawing"} and len(parents[parent]) != 1:
            state = "competing_originals"
        if state == "verified_drawing":
            eligible = [h for h in groups[digest] if len(parents[h[0]]) == 1]
            if len(eligible) != 1:
                state = "no_unique_direct_original"
            elif hit != eligible[0]:
                primary = eligible[0]
                other = results[primary][2]
                if info["partition"] != other["partition"] or info["originals"] != other["originals"]:
                    state = "different_primary_record"
                elif parent == primary[0]:
                    state = "competing_addresses"
                else:
                    info["target"] = primary[0]
                    state = "registered"
        yield hit, state, sub, info


def audit(root, db):
    files = {name: _check(Path(root) / name, sha) for name, sha in _INPUTS.items()}
    db.execute(_TABLE)
    with rdBase.BlockLogs():
        human, rxns = _read_human(files[_HUMAN])
        graphs = _graphs(human, _source_reader(db, {}))
        hits, stats = _index(db, human, rxns, graphs)
        xml, bigg = _read_xml(files[_XML])
        ids = {cid for _, _, r, _ in hits for m, _ in rxns[r][1] for cid in human[m][4].get("chebi", ())}
        owl = {cid: (graph, f, int(z), key) for cid, graph, f, z, key, _ in _chebi(files[_OWL], ids)
               if cid in ids and z and graph}
        specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM finite_compound")}
        stock = human, rxns, graphs, xml, bigg, owl, specs
        results = {hit: _inspect(db, hit, stock) for hit in hits}
    counts = Counter()
    if len(results) != len(hits):
        raise ValueError("Duplicate Human-GEM address")
    for (p, i, rid, digest), state, sub, info in _assign(results):
        counts[state] += 1
        target = info["target"] if state == "registered" else None
        db.execute("INSERT INTO direct_original VALUES(?,?,?,?,?,?,?,?,?)",
                   (p, i, "Human-GEM", rid, digest, target, state, dump(sub), dump(info)))
    db.execute("""CREATE UNIQUE INDEX direct_anchor_key ON direct_original(chemical_key)
               WHERE decision='verified_drawing'""")
    return dict(reactions=len(rxns), compounds=len(human), resolved=len(graphs), hits=len(hits),
                decisions=dict(counts), verified_drawing=counts["verified_drawing"],
                registered=counts["registered"], sha256=_INPUTS, **stats)
