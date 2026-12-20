"""Recover only documentary structural relationships from R12 unresolved labels.

An optical sign is a literal part of a name, never a rule for predicting a
configuration. Evidence in one publisher's scope does not rename a compound.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import html
import json
import re

from rdkit import Chem, rdBase

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_stereo import refines
from .agd_expand_witness import _strict
from .agd_formula_join import balance
from .agd_formula_trace import _check
from .agd_ionic_assignments import _signature
from .agd_ionic_columns import match
from .agd_ionic_sites import prove
from .agd_replay_ec import _key, _member
from .agd_union_catalogue import _scope, _typed_terms
from .agd_union_prepare import dump
from .agd_variant_sources import _ontology


_TABLE = """CREATE TABLE recovery_label(
    parent TEXT,ordinal INTEGER,child TEXT NOT NULL REFERENCES annotation_equation,
    decision TEXT NOT NULL CHECK(decision IN ('registered','source_specific','unresolved')),
    detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(parent,ordinal),FOREIGN KEY(parent,ordinal) REFERENCES position_match
) WITHOUT ROWID"""


def _clean(text):
    return re.sub(r"</?(?:i|sub|sup)>", "", html.unescape(text)).strip().casefold().replace("−", "-")


def _optical(name):
    """Normalize CAS inverted names, retaining locants, signs and cis/trans."""
    text = _clean(name)
    cas = re.fullmatch(r"(.+),\s*((?:cis-|trans-)?)\(([+-])\)-isomer", text)
    if cas:
        text = f"({cas[3]})-{cas[2]}{cas[1]}"
    hit = re.fullmatch(r"\(([+-])\)-(?:(cis|trans)-)?(.+)", text)
    if hit:
        return hit[1], hit[2] or "", re.sub(r"\s+", "", hit[3])
    return None


def _named_path(name, path, entries):
    """An unqualified synonym on the same *child* cannot supply a sign.

    For an explicitly cis/trans class, allow a second spelling only when a
    separate intermediate class documents both the base and the signed alias.
    """
    label = _optical(name)
    if not label:
        return None
    for cid in (path[0], path[-1]):
        for alias in sorted(entries[cid]["names"]):
            if _optical(alias) == label:
                return dict(named_class=cid, alias=alias)
    if len(path) != 3 or not label[1]:
        return None
    aliases = sorted(entries[path[1]]["names"])
    bases = [a for a in aliases if re.sub(r"\s+", "", _clean(a)) == label[2]]
    for alias in sorted(entries[path[-1]]["names"]):
        other = _optical(alias)
        if not other or other[:2] != label[:2] or not bases:
            continue
        for signed in aliases:
            if _optical(signed) == (label[0], "", other[2]):
                return dict(named_class=path[-1], alias=alias, bridge=[bases[0], signed])
    return None


def _paths(roots, children):
    for root in sorted(roots):
        for child in sorted(children.get(root, ())):
            if child == root:
                continue
            yield [root, child]
            for leaf in sorted(children.get(child, ())):
                if leaf not in {root, child}:
                    yield [root, child, leaf]


def _owl(name, formula, charge, original, graph, refs, entries, children):
    if not _optical(name):
        return None
    record = dict(formula=formula, charge=charge, smiles=original)
    named = []
    for path in _paths(refs.get("chebi", ()), children):
        if any(c not in entries or not entries[c].get("names") for c in path):
            continue
        label = _named_path(name, path, entries)
        if not label:
            continue
        drawings = [entries[c].get("smiles_string", "") for c in path]
        if not all(drawings):
            continue
        if not all(_member(record, path[0], c, g, entries)
                   for c, g in zip(path[1:], drawings[1:], strict=True)):
            continue
        if not all(refines(a, b) for a, b in zip(drawings, drawings[1:])):
            continue
        leaf = _strict(drawings[-1], formula, charge)
        if not leaf:
            continue
        named.append(dict(path=path, relation="rdfs:subClassOf", interpretation=label, graph=leaf,
                          intermediate_graphs=drawings[1:-1],
                          keys=[entries[c]["inchi_key_string"] for c in path]))
    selected = [hit for hit in named if hit["graph"] == graph]
    if selected:
        # A class-level name can have several members. A name construed as a
        # specific leaf must not identify two distinct concrete drawings.
        exact = {r["graph"] for r in named if r["interpretation"]["named_class"] == r["path"][-1]}
        if len(exact) > 1:
            return dict(rule="ambiguous_named_members", candidates=named)
        return dict(rule="named_member", proofs=selected)
    if named:
        return dict(rule="different_named_member", candidates=named)
    return dict(rule="no_named_member")


def _archive_molecule(db, source, code):
    row = db.execute("SELECT packet,graph,issue FROM annotation_molecule WHERE source=? AND accession=?",
                     (source, code)).fetchone()
    if not row or row[2]:
        return None
    packet, stored, _ = row
    data = json.loads(packet)
    if data.get("obsolete") or data["source"] != source or data["id"] != code:
        return None
    graph, f, z = data.get("smiles"), data.get("formula"), data.get("charge")
    if not graph or not stored or _strict(graph, f, z) != stored:
        return None
    key = _key(stored)
    if not key:
        return None
    if source == "BiGG":
        if (data.get("structure_source") != "publisher_key" or data.get("inchikey") != [key]
                or data.get("graph_inchikey") != key or data.get("xml_formula") != f or data.get("xml_charge") != z):
            return None
    elif source == "ModelSEED":
        if data.get("structure_source") != "publisher" or data.get("inchikey") != key:
            return None
    elif source == "MetaCyc":
        if data.get("historical_inchikey") != key or data.get("origin") != "structure_archive":
            return None
    else:
        return None
    return (stored, f, z), dict(code=code, name=data.get("name"), key=key, formula=f, charge=z, graph=stored)



def _archive(db, parent, child, target, specs, required):
    """Replay every signed slot and the compartment proton counts independently."""
    found = []
    for source, code, raw, status in db.execute("""SELECT source,accession,packet,decision
            FROM annotation_source WHERE equation_id=? AND source IN ('BiGG','ModelSEED','MetaCyc')
            ORDER BY source,accession""", (child,)):
        if status not in {"exact", "verified_form", "new_closed"}:
            continue
        packet = json.loads(raw)
        if (packet.get("projection") or packet["source"] != source or packet["id"] != code
                or _scope(packet) or source == "BiGG" and not packet.get("xml_confirmed")):
            continue
        problem, original = _typed_terms(packet)
        if problem:
            continue
        archive = {m: _archive_molecule(db, source, m) for m, _, _ in original}
        if not all(archive.values()):
            continue
        graphs = {m: (specs[m][3], specs[m][1], specs[m][2]) for m, _, _ in target}
        if set(archive) & set(graphs):
            continue
        graphs.update({m: item[0] for m, item in archive.items()})
        if balance([(*graphs[m][1:], q) for m, k, q in original]):
            continue

        def verify(m, t):
            if graphs[m] == graphs[t]:
                return dict(identical=True)
            proof = prove(archive[m][1]["name"], graphs[m], graphs[t])
            return proof if proof and not proof["stereo"] else None

        outcome, proof = match(original, target, graphs, verify)
        if outcome != "verified_column":
            continue
        direct = bool(db.execute("""SELECT 1 FROM annotation_origin
            WHERE prior_id=? AND source=? AND accession=?""", (parent, source, code)).fetchone())
        by_graph = defaultdict(list)
        for m, (_, entry) in archive.items():
            by_graph[entry["graph"]].append(entry)
        if not all(g in by_graph for g in required.values()):
            continue
        found.append(dict(source=source, accession=code, decision=status, prior=direct, equation=packet["equation"],
                          terms=packet["terms"], proof=proof, providers={m: by_graph[g] for m, g in required.items()}))
    return found


def _archive_check(proofs, required, specs, metadata):
    """A single exact catalogue source must link both the original *and* its child.

    Otherwise two distinct full records must name every affected structure.
    Never use these spelling comparisons to infer an optical sign or repair a salt.
    """
    if any(_optical(specs[m][0]) for m in required):
        return "unresolved"
    if any(re.search(r"\b(?:monobrosylate|salt|hydrochloride|hydrobromide)\b", _clean(specs[m][0]))
           for m in required):
        return "source_specific" if any(p["prior"] for p in proofs) else "unresolved"

    def named(mid, item):
        names = {_clean(n) for n in [specs[mid][0], *metadata[mid].get("original_names", [])]}
        label = _clean(item["name"] or "")
        # Only permit a space or hyphen before a numbered substituent.
        return bool(label and any(re.sub(r"(?<=\w)[ -](?=\d+-)", "-", s) ==
                                  re.sub(r"(?<=\w)[ -](?=\d+-)", "-", label) for s in names))

    validated = []
    for p in proofs:
        if not all(all(named(m, entry) for entry in p["providers"][m]) for m in required):
            continue
        if p["prior"] and p["source"] == "ModelSEED" and all(
            all(entry["code"] in metadata[m]["cross_references"].get("seed.compound", ())
                for entry in p["providers"][m]) for m in required
        ):
            return "registered"
        validated.append(p["source"])
    return "registered" if len(set(validated)) >= 2 else "unresolved"


def _review(db, row, specs, metadata, entries, children):
    p, ordinal, child, raw, info, original, dest, key, active = row
    proof, sub = json.loads(info), json.loads(raw)
    needed = {m: sub[m] for m in proof["unresolved"]}
    source = json.loads(original)
    target = [(m, k, Fraction(q)) for m, k, q in json.loads(dest)]
    committed = _signature([(m, k, q, specs[m][3]) for m, k, q in target])
    if (not active or not needed or not committed or committed != _signature(source)
            or committed[0] != proof["id"] or committed[1] != key or ordinal != proof["address"]
            or {m: g for m, k, q, g in source if g != specs[m][3]} != sub
            or proof["conflicts"] or proof["prior"] != "structure_or_sign"):
        raise ValueError(f"Inconsistent unresolved R12 record: {p}@{ordinal}")
    details = dict(sites={}, column=key, previous=proof["evidence"])
    for mid, graph in sub.items():
        name, f, z, old = specs[mid]
        if mid not in needed:
            if not proof["evidence"].get(mid):
                return "unresolved", dict(details, reason="unwitnessed additional change")
            continue
        if not old or not refines(old, graph) or _strict(graph, f, z) != graph:
            return "unresolved", dict(details, reason="incompatible structural refinement")
        evidence = _owl(name, f, z, old, graph, metadata[mid]["cross_references"], entries, children)
        details["sites"][mid] = dict(name=name, graph=graph, original=old, key=_key(graph),
                                      formula=f, charge=z, owl=evidence, original_key=_key(old),
                                      original_names=metadata[mid].get("original_names", []),
                                      source_refs={k: metadata[mid]["cross_references"].get(k, [])
                                                   for k in ("chebi", "seed.compound")})
    branches = {v["owl"]["rule"] if v["owl"] else "archive" for v in details["sites"].values()}
    if branches == {"named_member"}:
        return "registered", dict(details, method="chebi_membership")
    if branches != {"archive"}:
        return "unresolved", dict(details, reason="name and structural membership not jointly established")
    matches = _archive(db, p, child, target, specs, needed)
    result = _archive_check(matches, needed, specs, metadata)
    scope = {"registered": "supported_structural_relationship",
             "source_specific": "publisher_equation_only_not_salt_identity",
             "unresolved": "insufficient_concordant_equation_evidence"}
    return result, dict(details, method="archived_equations", matches=matches, scope=scope[result])


def audit(root, db):
    """Write only label decisions against the fixed R12 unresolved cohort."""
    rows = list(db.execute("""SELECT p.parent,p.ordinal,p.child,p.substitutions,p.proof,
            o.terms,c.terms,c.chemical_key,c.strict_structure AND a.decision='retained'
        FROM position_match p JOIN replay_origin o USING(parent,ordinal)
        JOIN position_origin a USING(parent,ordinal) JOIN annotation_equation c ON c.id=p.child
        WHERE p.decision='unresolved' ORDER BY 1,2"""))
    if len(rows) != 35:
        raise ValueError("Missing R12 position evidence")
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    needed = {m for row in rows for m in json.loads(row[4])["unresolved"]}
    metadata = {m: json.loads(db.execute("SELECT annotations FROM metabolite WHERE id=?", (m,)).fetchone()[0])
                for m in needed}
    roots = {c for ann in metadata.values() for c in ann["cross_references"].get("chebi", ())}
    path = _check(root / _CHEBI, _CHEBI_SHA)
    _, direct = _ontology(path, roots)
    entries, children = _ontology(path, roots | set().union(*direct.values()))
    tally, methods = Counter(), Counter()
    db.execute(_TABLE)
    with rdBase.BlockLogs():
        for row in rows:
            decision, detail = _review(db, row, specs, metadata, entries, children)
            tally[decision] += 1
            if decision == "registered":
                methods[detail["method"]] += 1
            db.execute("INSERT INTO recovery_label VALUES(?,?,?,?,?)", (*row[:3], decision, dump(detail)))
    return dict(reviewed=len(rows), decisions=dict(tally), registered=dict(methods), chebi_sha256=_CHEBI_SHA)
