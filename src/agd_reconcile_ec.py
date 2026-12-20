"""R9 non-destructive audit of every R8 equation–EC label.

A different EC on the same reaction, a historical transfer or the absence of
an equation is not counterevidence. Only an explicit publisher exclusion
without a competing primary witness can suppress a previously indexed pair.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import re

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS, _definitions, _resolve
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read
from .agd_fatty_collisions import _bucket
from .agd_formula_join import balance, signature
from .agd_formula_residual import _replay
from .agd_union_catalogue import _typed_terms
from .agd_union_prepare import dump
from .agd_variant_cofactors import _authorities, _clauses, _compare, _molecules
from .agd_variant_ec import _acid, _column, _links


# IDs denote the paired chemical forms in the frozen ChEBI release.
_PAIRS = {
    "NAD": ("CHEBI:57540", "CHEBI:57945"),
    "NADP": ("CHEBI:58349", "CHEBI:57783"),
    "FAD": ("CHEBI:57692", "CHEBI:58307"),
    "FMN": ("CHEBI:58210", "CHEBI:57618"),
    "oxygen_peroxide": ("CHEBI:15379", "CHEBI:16240"),
}
_CARRIERS = {cid for pair in _PAIRS.values() for cid in pair}
_EXCLUSION = re.compile(r"^(?:The enzyme |It )?(?:shows no activity (?:with|on)|does not (?:accept|act on|oxidize|hydrolyze)) ([^.]+)\.$")
_BROAD = re.compile(r"\b(?:also|either|both|range|broad|various|wide|other|can|may|some|accepts|"
                    r"acts on|acts,|cis- and|trans- and|alternative|preferred|prefers)\b", re.I)


def _notes(text):
    for block in text.split("\n//\n"):
        code = re.search(r"^ID   (.+)$", block, re.M)
        if code:
            lines = [s.strip() for s in re.findall(r"^CC   (.+)$", block, re.M)]
            yield code[1], "\n".join(lines).replace("-\n", "-").replace("\n", " ")


def _cohort(rows):
    # Reconstruct the old 597-equation discrepancy exactly, without consuming
    # a hand-edited CSV, and without counting historical aliases twice.
    own, external = defaultdict(set), defaultdict(set)
    for (rid, ec), evidence in rows.items():
        for basis, source, raw, status in evidence:
            if status == "unverified":
                continue
            if basis == "own":
                own[rid].add(ec)
            if basis.startswith("source_") and source.startswith(("KEGG:", "Rhea:")):
                external[rid].add(ec)
    return {(rid, ec) for rid in own.keys() & external.keys() for ec in own[rid] - external[rid]}


def _direct(source, code, record, ec, links, versions):
    """Only a current publisher assertion on an original equation counts."""
    if (ec not in record["ec"] or record["issue"] or record.get("projection")
            or record["id"] != code or record["source"] != source):
        return False
    if source == "Rhea":
        return record["status"] == "Approved" and not record["transport"]
    if source == "KEGG":
        if code in versions:
            return versions[code] == "confirmed" and ec in links.get(code, ())
        return bool(record.get("receipt") and record.get("selected") == "rest"
                    and record.get("listed_20261216") and ec in links.get(code, ())
                    and ec in record["ec_evidence"]["rest"])
    if source == "ModelSEED":
        return record.get("status") == "OK" and ec in record.get("publisher_ec", ())
    return False


def _source_lookup(root, db, molecules):
    links = _links(root)
    versions = dict(db.execute("SELECT accession,decision FROM variant_kegg"))
    sources = {"Rhea": molecules}
    for source in ("KEGG", "ModelSEED"):
        records = sources[source] = {}
        for mid, packet, g, issue in db.execute("""SELECT accession,packet,graph,issue
                FROM annotation_molecule WHERE source=? AND issue IN ('','graph_formula_charge_or_stereo')""",
                                                (source,)):
            item = json.loads(packet)
            if item.get("obsolete"):
                continue
            if issue:
                g = _acid(item)
            if g:
                records[mid] = g, item["formula"], int(item["charge"])

    @lru_cache(None)
    def find(reference, ec):
        source, _, code = reference.partition(":")
        if source not in sources:
            return
        row = db.execute("SELECT packet FROM annotation_source WHERE source=? AND accession=?",
                         (source, code)).fetchone()
        if not row:
            return
        record = json.loads(row[0])
        if _direct(source, code, record, ec, links, versions):
            issue, terms = _typed_terms(record)
            if not issue and not any(k for _, k, _ in terms):
                return terms, sources[source]
    # A second publisher can document a valid activity outside its principal
    # CA. Check such records even when AGD never stored their cross-link.
    alternatives = defaultdict(list)
    for source, code, labels in db.execute("""SELECT source,accession,json_extract(packet,'$.ec')
            FROM annotation_source WHERE source IN ('Rhea','ModelSEED','KEGG')
            AND json_array_length(packet,'$.ec')>0 ORDER BY source,accession"""):
        for ec in set(json.loads(labels)):
            alternatives[ec].append(source + ":" + code)
    return find, alternatives


def _profiles(terms):
    positions = {m: q for m, _, q in terms}
    # A single carrier compound is not a redox pair. E.g., FAD synthesis
    # does not imply a flavin-dependent oxidoreductase.
    return {key for key, (ox, red) in _PAIRS.items()
            if ox in positions and red in positions and positions[ox] == -positions[red]}


def _counterpair(required, observed, notes):
    if len(required) != 1 or len(observed) != 1 or required == observed:
        return False
    # The catalytic equation can describe a preferred acceptor. If the
    # authority documents alternative carriers, do not silently narrow it.
    if _BROAD.search(notes) or re.search(r"NAD|FAD|FMN|acceptor|donor|flavin|peroxide|oxygen", notes, re.I):
        return False
    return True


def _carrier_map(compounds, molecules):
    by_formula = defaultdict(list)
    for cid in sorted(_CARRIERS):
        if cid in molecules:
            g, f, z = molecules[cid]
            by_formula[_bucket(f, z)].append((cid, g, z))
    result = {}
    for mid, (graph, f, z) in compounds.items():
        if not graph:
            continue
        hits = set()
        for cid, ref, charge in by_formula.get(_bucket(f, z), ()):
            if graph == ref:
                hits.add(cid)
            elif charge != z:
                old, new = Chem.MolFromSmiles(ref), Chem.MolFromSmiles(graph)
                proof = _replay(old, new) if old and new else None
                if (proof and sum(e[-1] for e in proof["forward"]) == z - charge
                        and sum(e[-1] for e in proof["reverse"]) == charge - z):
                    hits.add(cid)
        if len(hits) == 1:
            result[mid] = next(iter(hits))
    return result


@lru_cache(None)
def _flat(graph):
    mol = Chem.MolFromSmiles(graph)
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


@lru_cache(None)
def _stereospecific(graph):
    mol = Chem.MolFromSmiles(graph)
    # Free cyclic hemiacetals can interconvert via ring opening. Do not
    # exclude their anomers just from the configuration of a frozen drawing.
    if mol.HasSubstructMatch(Chem.MolFromSmarts("[O;R][C;R]([O;H1])")):
        return False
    stereo = Chem.FindPotentialStereo(mol)
    return bool(stereo) and all(x.specified == Chem.StereoSpecified.Specified for x in stereo)


def _stereo_only(source, target, materials, compounds):
    """All signed slots must coincide after removing stereo, and only then."""
    if any(m not in materials for m, _, _ in source):
        return False
    a = [(materials[m][0], k, q) for m, k, q in source]
    b = [(compounds[m][0], k, q) for m, k, q in target]
    if len(a) != len(b) or signature(a) == signature(b):
        return False
    # Formula is a prefilter only. An achiral column collapsing distinct
    # substrates and products is not an interpretable correspondence.
    if Counter(materials[m][1:] for m, k, q in source) != Counter(compounds[m][1:] for m, k, q in target):
        return False
    col = signature([(_flat(g), k, q) for g, k, q in a])
    changed = {g for g, k, q in a} ^ {g for g, k, q in b}
    return bool(col and col == signature([(_flat(g), k, q) for g, k, q in b])
                and changed and all(_stereospecific(g) for g in changed))


def _excluded(notes, names, materials, target, compounds):
    for sentence in re.split(r" -!- |(?<=\.) ", notes.removeprefix("-!- ")):
        match = _EXCLUSION.fullmatch(sentence)
        if not match:
            continue
        matches = names.get(match[1], ())
        if len(matches) == 1:
            cid, = matches
            for mid, _, _ in target:
                if cid in materials and compounds[mid] == materials[cid]:
                    return dict(statement=sentence, compound=cid, mid=mid)


def _verdict(primary, excluded, pending, fallback, different=False):
    if excluded:
        return "disputed_primary" if primary or pending else "contradicted"
    if different:
        return "disputed_primary" if primary or pending else "different_principal_equation"
    return "confirmed" if primary else fallback


def _one(ec, labels, target, activities, current, comments, names, molecules, compounds, carriers, find,
         alternatives):
    observed = [(carriers[m], k, q) for m, k, q in target if m in carriers]
    found = _profiles(observed)
    verified, pending, checks = [], [], []
    for basis, reference, raw, normalization in labels:
        if (not (basis.startswith("source_") or basis == "r8_source")
                or raw != ec or normalization != "current"):
            continue
        witness = find(reference, ec)
        if witness:
            terms, source = witness
            reason, info = _compare(terms, target, source, compounds)
            if reason == "allow":
                verified.append(dict(source=reference, match=info))
            else:
                pending.append(dict(source=reference, reason=reason))
    excluded = _excluded(comments, names, molecules, target, compounds)
    for code, clause, source in activities:
        verdict, info = _compare(source, target, molecules, compounds)
        required = _profiles(source)
        check = dict(source="Rhea:" + code, clause=clause, comparison=verdict,
                     required=sorted(required), unresolved=info["unresolved"])
        if verdict == "allow":
            verified.append(dict(source=check["source"], clause=clause, match=info))
        elif _counterpair(required, found, comments):
            check["opposition"] = "different_redox_pair"
        elif not _BROAD.search(comments) and _stereo_only(source, target, molecules, compounds):
            check["opposition"] = "opposite_stereochemistry"
        checks.append(check)
    complete = bool(current) and current == {r["clause"] for r in checks}
    # CA lists principal reactions, not a closed set of possible substrates.
    different = complete and all("opposition" in r for r in checks)
    if (excluded or different) and not verified and not pending:
        right = _column(target, compounds)
        for reference in alternatives.get(ec, ()):
            witness = find(reference, ec)
            if not witness:
                continue
            terms, source = witness
            left = _column(terms, source)
            if not left or not right or left[0] != right[0]:
                continue
            verdict, info = _compare(terms, target, source, compounds)
            if verdict == "allow":
                verified.append(dict(source=reference, match=info))
    fallback = ("unreplayed_primary" if pending else "no_current_ca" if not current
                else "incomplete_ca_authority" if not complete
                else "incomplete_ca_structure" if any(r["unresolved"] for r in checks)
                else "other_activity_not_excluded")
    detail = dict(observed=sorted(found), confirmed=verified, pending=pending, excluded=excluded,
                  checks=checks, unmatched_ca=sorted(current - {r["clause"] for r in checks}))
    if excluded or different or _BROAD.search(comments):
        detail["publisher_notes"] = comments
    return _verdict(verified, excluded, pending, fallback, different), detail


def audit(root, db):
    """Append decisions without rewriting any original AGD tables or labels."""
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions = _definitions(text)
    clauses, notes = _clauses(text), dict(_notes(text))
    pairs = defaultdict(list)
    for rid, ec, basis, reference, raw, status in db.execute(
            "SELECT * FROM annotation_ec ORDER BY equation_id,ec,basis,source_id,raw_ec"):
        pairs[rid, ec].append((basis, reference, raw, status))
    initial = _cohort(pairs)
    activities = _authorities(db, {ec for rid, ec in pairs}, clauses)
    compounds = {mid: (g, f, z) for mid, g, f, z in db.execute(
        "SELECT id,smiles,formula,charge FROM annotation_compound")}
    names = defaultdict(set)
    for cid, name in db.execute("""SELECT accession,json_extract(packet,'$.name')
            FROM annotation_molecule WHERE source='Rhea'"""):
        names[name].add(cid)
    db.execute("""CREATE TABLE reconcile_ec(
        equation_id TEXT NOT NULL REFERENCES annotation_equation, ec TEXT NOT NULL,
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""")
    counts, discrepancy = Counter(), Counter()
    with rdBase.BlockLogs():
        molecules = _molecules(db)
        carriers = _carrier_map(compounds, molecules)
        find, alternatives = _source_lookup(root, db, molecules)
        previous = None
        for (rid, ec), rows in pairs.items():
            if previous != rid:
                part, strict, raw = db.execute("""SELECT partition,strict_structure,terms
                        FROM annotation_equation WHERE id=?""", (rid,)).fetchone()
                target = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
                if balance([(*compounds[m][1:], q) for m, k, q in target]):
                    raise ValueError("Unbalanced input: " + rid)
                previous = rid
            detail = {}
            if _resolve(definitions, ec) != (ec, "current"):
                decision = "unverified_number"
            elif part == "transport" or ec.startswith("7.") or any(k for m, k, q in target):
                decision = "requires_topology_review"
            elif not strict:
                decision = "incomplete_structure"
            else:
                decision, detail = _one(ec, rows, target, activities.get(ec, ()), clauses.get(ec, set()),
                                        notes.get(ec, ""), names, molecules, compounds, carriers, find,
                                        alternatives)
            original = (rid, ec) in initial
            detail.update(previous_discrepancy=original, evidence=rows)
            db.execute("INSERT INTO reconcile_ec VALUES(?,?,?,?)", (rid, ec, decision, dump(detail)))
            counts[decision] += 1
            if original:
                discrepancy[decision] += 1
    return dict(pairs=len(pairs), decisions=dict(counts), previous_pairs=len(initial),
                previous_equations=len({r for r, ec in initial}), previous_decisions=dict(discrepancy),
                enzyme_sha256=_PINS["enzyme.dat"], kegg_sha256=_PINS["kegg-ec-reaction.tsv"])
