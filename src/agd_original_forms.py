"""Recover R16 class links obscured by registration of a different ionic form.

Index publisher equations before normalization. A matching full drawing is
only a locator: require the parent record, a one-slot publisher refinement
and a second, exact MetaCyc equation. Never create an equation or change flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase

from .agd_domain_glycans import _ring
from .agd_expand_stereo import refines
from .agd_formula_join import balance, signature
from .agd_formula_residual import _form
from .agd_ionic_assignments import _signature
from .agd_ionic_columns import match
from .agd_ionic_sites import _validated
from .agd_position_rules import Unclear, check, letter, unique
from .agd_recovery_labels import _archive_molecule
from .agd_replay_ec import _key
from .agd_replay_forms import _screen
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_witness_molecules import _column


_TABLE = """CREATE TABLE original_form(
    parent TEXT, ordinal INTEGER, child TEXT REFERENCES annotation_equation,
    decision TEXT NOT NULL, substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,ordinal),
    FOREIGN KEY(parent,ordinal) REFERENCES witness_origin,
    CHECK((decision='registered')=(child IS NOT NULL)), CHECK(parent!=child)
) WITHOUT ROWID"""


def _locate(db):
    """Include scoped-out sources and prior refusals in the audit, not in admissions."""
    weak = {p for p, in db.execute("SELECT id FROM domain_outcome WHERE structure='hypotheses_only'")}
    addresses = defaultdict(list)
    for p, i, uid, decision, raw in db.execute("""SELECT parent,ordinal,assignment_id,decision,detail
            FROM witness_origin WHERE assignment_id IS NOT NULL"""):
        if p in weak and decision != "coupling_changed":
            addresses[uid].append((p, i, decision, raw))

    graphs = {(s, m): g for s, m, g in db.execute(
        "SELECT source,accession,graph FROM annotation_molecule WHERE graph!=''")}
    counts = Counter(parents=len(weak), drawings=len(addresses), addresses=sum(map(len, addresses.values())))
    hits = defaultdict(list)
    for source, code, raw, prior, target in db.execute("""SELECT source,accession,packet,decision,equation_id
            FROM annotation_source ORDER BY source,accession"""):
        counts["sources"] += 1
        packet = json.loads(raw)
        if not all((source, m) in graphs for m, _, _ in packet["terms"]):
            continue
        issue, terms = _typed_terms(packet)
        if issue:
            continue
        counts["complete_drawings"] += 1
        key = signature([(graphs[source, m], k, q) for m, k, q in terms])
        if key and (uid := "IA10_" + _encode_key(key)) in addresses:
            hits[uid].append(dict(source=source, accession=code, decision=prior, target=target,
                                  issue=_scope(packet), projection=packet.get("projection"),
                                  equation=packet["equation"], terms=packet["terms"]))
            counts["matching_sources"] += 1
    return sorted((p, i, uid, prior, raw, rows) for uid, rows in hits.items()
                  for p, i, prior, raw in addresses[uid]), dict(counts)


def _source(db, source, code):
    raw, decision, target, info = db.execute("""SELECT packet,decision,equation_id,detail
        FROM annotation_source WHERE source=? AND accession=?""", (source, code)).fetchone()
    packet = json.loads(raw)
    if packet["id"] != code or packet["source"] != source:
        raise ValueError("Changed publisher identifier: " + code)
    return packet, decision, target, json.loads(info)


def _seed_column(packet):
    if (_scope(packet) or packet.get("projection") or packet["status"] != "OK"
            or packet["source"] != "ModelSEED"):
        return None
    written, problem = _parse(packet["equation"], "history")
    issue, terms = _typed_terms(packet)
    if not problem and not issue and written == packet["terms"] and all(k == 0 for _, k, _ in terms):
        return terms
    return None


def _single_slot(old, new):
    """Preserve signed coefficients, roles and all fixed publisher identifiers."""
    removed, added = set(old) - set(new), set(new) - set(old)
    if len(removed) == len(added) == 1:
        before, after = next(iter(removed)), next(iter(added))
        if before[0] != after[0] and before[1:] == after[1:]:
            return before[0], after[0]
    return None


def _signed(terms, compounds):
    if balance([(*compounds[m][1:], q) for m, _, q in terms]):
        return None
    return signature([(compounds[m][0], k, q) for m, k, q in terms])


def _ledger(left, right, compounds):
    """R10 signed bijection, with the R6 reversible resonance-aware site proof."""
    def verify(m, t):
        if compounds[m] == compounds[t]:
            return dict(identical=True)
        g, f, z = compounds[m]
        other, _, charge = compounds[t]
        status, proof = _form(g, other, f, z)
        if status != "verified_form":
            return None
        if (sum(e[-1] for e in proof["forward"]) != charge - z
                or sorted(proof["reverse"]) != sorted([j, i, a, -d] for i, j, a, d in proof["forward"])):
            return None
        return proof

    def protons(column):
        return str(sum(q for m, _, q in column if compounds[m][0] == "[H+]"))

    if not _signed(left, compounds) or not _signed(right, compounds):
        return "invalid_balance_or_slots", {}
    status, proof = match(left, right, compounds, verify)
    return status, dict(proof, source_h=protons(left), target_h=protons(right))


def _pyranose(name, graph):
    """Number C1 from its O linkage and check the C1 face and Fischer series.

    Alpha C1 is on the same Fischer side as the D/L reference centre; beta
    is opposite. No assumption about transfer with retention or inversion.
    """
    label = re.search(r"(?:(alpha|beta|α|β)-)?([dl])-(arabino|fuco)(?:pyrano)?s(?:e|ide|yl)\b",
                      name.casefold())
    if not label:
        return None
    anomer, series, family = label.groups()
    arabinose = family == "arabino"
    expected = "lrr" if arabinose else "rllr"
    if series == "l":
        expected = expected.translate(str.maketrans("lr", "rl"))
    if anomer:
        alpha = anomer in {"alpha", "α"}
        expected = ("r" if alpha == (series == "d") else "l") + expected
    try:
        mol = Chem.MolFromSmiles(graph)
        tail = "[CH2:5]" if arabinose else "[CH:5]([CH3:6])"
        pattern = "[O;D2:7][CH:1]1[O:8]" + tail + "[CH:4]([OH])[CH:3]([OH])[CH:2]1[OH]"
        query = Chem.MolFromSmarts(pattern)
        hit = unique(mol.GetSubstructMatches(query))
        atoms = {a.GetAtomMapNum(): hit[a.GetIdx()] for a in query.GetAtoms() if a.GetAtomMapNum()}
        face, body = _ring(mol, atoms, 0, 5 if arabinose else 6)
        return dict(check("pyranose_configuration", expected, (face if anomer else "") + body),
                    projection=face + body, name=name)
    except Unclear as err:
        return dict(state="unverified", name=name, reason=str(err))


def _registered(db, rid):
    row = db.execute("""SELECT e.terms,e.chemical_key,e.name FROM annotation_equation e JOIN domain_outcome d
        USING(id) WHERE e.id=? AND e.strict_structure AND d.strict_structure AND e.partition='metabolic'""",
                     (rid,)).fetchone()
    if not row:
        return None
    raw, key, name = row
    terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
    return terms, key, name


def _inositol(name, graph):
    """Locate a named glycoside relative to myo C2, allowing either numbering sense."""
    label = re.search(r"myo-inositol\s+([1-6])-(?:[dl]-)?\w+oside\b", name.casefold())
    if not label:
        return None
    result = dict(rule="myo_inositol_glycosyl_site", name=name, expected=int(label[1]))
    try:
        mol = Chem.MolFromSmiles(graph)
        ring = unique(r for r in mol.GetRingInfo().AtomRings() if len(r) == 6 and all(
            mol.GetAtomWithIdx(i).GetAtomicNum() == 6 and not mol.GetAtomWithIdx(i).GetIsAromatic() for i in r))
        arms = [unique(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors()
                       if n.GetAtomicNum() == 8) for i in ring]
        faces = "".join(letter(mol, i, [ring[j - 1], ring[(j + 1) % 6], arms[j]])
                        for j, i in enumerate(ring))
        # In myo-inositol, C2 is the middle of the sole same-face triple.
        # This invariant is independent of which end bears an acyl group.
        c2 = unique(j for j in range(6) if faces[j - 1] == faces[j] == faces[(j + 1) % 6])
        if sum(faces[j - 1] == faces[j] for j in range(6)) != 2:
            raise Unclear("not the myo pattern")
        sugar = Chem.MolFromSmarts("[O;D2;!R]-[CH;R]-[O;R]")
        link = unique(hit[0] for hit in mol.GetSubstructMatches(sugar) if hit[0] in arms)
        offset = (arms.index(link) - c2) % 6
        positions = sorted({(1 + d) % 6 + 1 for d in (offset, -offset)})
        return dict(result, ring=ring, faces=faces, c2=ring[c2], glycosyl_carbon=ring[arms.index(link)],
                    distance=min(offset, 6 - offset), possible_positions=positions,
                    state="conflict" if int(label[1]) not in positions else "not_excluded")
    except Unclear as err:
        return dict(result, state="unverified", reason=str(err))


def _labels(names, compounds, title):
    checks, notes = {}, []
    for m, name in names.items():
        graph = compounds[m][0]
        if test := _pyranose(name, graph):
            checks[m] = test
        if test := _inositol(name, graph):
            checks[m + ":locant"] = test
        if "inositol" in name.casefold() and "acetyl" in name.casefold():
            notes.append(dict(issue="absolute_acyl_locant_not_verified", mid=m, name=name))
    if re.search(r"\bUTP\b", title, re.I) and "UDP" in names.values():
        notes.append(dict(issue="utp_title_udp_equation", name=title))
    return checks, notes


def _attempt(db, parent, specific, old, assigned, member, specs, info):
    """Verify two actual ModelSEED records and the shared MetaCyc source, not an alias alone."""
    originals = [(code, json.loads(raw)) for code, raw in db.execute("""SELECT accession,basis
        FROM annotation_origin WHERE source='ModelSEED' AND prior_id=? ORDER BY accession""", (parent,))]
    if len(originals) != 1 or "source_records" not in originals[0][1]:
        return "missing_or_ambiguous_parent_record", None
    original, state, _, gaps = _source(db, "ModelSEED", originals[0][0])
    child, _, default, prior = _source(db, "ModelSEED", specific)
    before, after = _seed_column(original), _seed_column(child)
    info.update(parent_source=original, specific_source=child, basis=originals[0][1], default=default)
    if (state != "unresolved_compound" or parent not in original["prior_targets"] or not before or not after):
        return "unconfirmed_original", None
    slot = _single_slot(before, after)
    if not slot or gaps.get("gaps") != [[slot[0], "graph_formula_charge_or_stereo"]]:
        return "not_one_stereo_refinement", None
    src, dst = slot
    shared = set(original["refs"].get("MetaCyc", [])) & set(child["refs"].get("MetaCyc", []))
    if len(shared) != 1:
        return "missing_or_ambiguous_shared_source", None
    code, = shared
    meta, state, rid, _ = _source(db, "MetaCyc", code)
    primary = _column(meta, code)
    info.update(primary=meta, exact=rid)
    if state != "exact" or not rid or not primary:
        return "unverified_primary_equation", None

    packet, graph, issue = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
        WHERE source='ModelSEED' AND accession=?""", (src,)).fetchone()
    p = json.loads(packet)
    info["original_molecule"] = p
    spec = specs[member]
    base = (p["smiles"], p["formula"], p["charge"])
    if (graph or issue != "graph_formula_charge_or_stereo" or p["source"] != "ModelSEED" or p["id"] != src
            or p["obsolete"] or p["structure_source"] != "publisher" or not _validated(base, False)
            or not p["inchikey"] or _key(p["smiles"]) != p["inchikey"]
            or base != (spec[3], spec[1], spec[2])):
        return "original_graph_mismatch", None

    compounds, names, archive = {}, {}, {}
    for source, terms in (("ModelSEED", after), ("MetaCyc", primary)):
        for m, _, _ in terms:
            receipt = _archive_molecule(db, source, m)
            if not receipt or m in compounds:
                return "unconfirmed_source_participant", None
            compounds[m], archive[m] = receipt
            names[m] = archive[m]["name"]
    info.update(archive=archive, replacement=[src, dst])
    compounds[src] = base
    if compounds[dst][1:] != base[1:] or not refines(base[0], compounds[dst][0]):
        return "wrong_publisher_member", None
    if not old or _signed(before, compounds) != old or _signed(after, compounds) != assigned:
        return "source_column_mismatch", None
    status, proof = _ledger(after, primary, compounds)
    info["source_to_primary"] = proof
    if status != "verified_column":
        return "primary_" + status, None

    # Replay *all* stored ionic alternatives. Only the shared exact primary
    # registration is eligible; never take the first matching alias.
    choices = {default} | {t for t, _ in prior.get("alternatives", [])}
    if rid not in choices:
        return "primary_not_in_registered_forms", None
    info["forms"] = {}
    for target in sorted(choices):
        record = _registered(db, target)
        if not record:
            return "missing_strict_registered_form", None
        terms, key, title = record
        for m, _, _ in terms:
            name, f, z, g = specs[m]
            if _screen(specs[m], g, True):
                return "registered_graph_conflict", None
            compounds[m], names[m] = (g, f, z), name
        sig = _signed(terms, compounds)
        if not sig or _encode_key(sig) != key or (target == rid and sig != _signed(primary, compounds)):
            return "registration_key_mismatch", None
        status, proof = _ledger(after, terms, compounds)
        info["forms"][target] = dict(key=key, title=title, status=status, proof=proof)
        if status != "verified_column":
            return "registered_" + status, None
        if target == rid:
            info["exact_title"] = title

    checks, notes = _labels(names, compounds, info["exact_title"])
    info.update(configurations=checks, notes=notes)
    for key, row in checks.items():
        if key.endswith(":locant"):
            return ("inositol_glycosyl_locant_conflict" if row["state"] == "conflict"
                    else "inositol_glycosyl_locant_unverified"), None
    if any(row["state"] == "conflict" for row in checks.values()):
        return "pyranose_configuration_conflict", None
    if any(row["state"] != "compatible" for row in checks.values()):
        return "pyranose_configuration_unverified", None
    return "registered", rid


def _review(db, row, specs):
    parent, i, uid, prior, raw, sources = row
    evidence = json.loads(raw)
    info = dict(assignment_id=uid, chemical_key=uid.removeprefix("IA10_"),
                previous=prior, previous_detail=evidence, sources=sources)
    entry = db.execute("""SELECT terms FROM replay_origin
        WHERE parent=? AND ordinal=? AND assignment_id=?""", (parent, i, uid)).fetchone()
    if not entry:
        return "not_original_address", None, {}, info
    terms = json.loads(entry[0])
    sub = {m: g for m, _, _, g in terms if g != specs[m][3]}
    part, orig, desc = db.execute("""SELECT e.partition,e.terms,s.detail FROM annotation_equation e
        JOIN replay_space s ON e.id=s.parent WHERE e.id=?""", (parent,)).fetchone()
    original, space = json.loads(orig), json.loads(desc)
    result = _signature(terms)
    if not result or result[0] != uid:
        raise ValueError(f"Invalid address: {parent}@{i}")
    if prior != "no_complete_molecular_evidence" or evidence:
        return evidence.get("witness_match") or evidence.get("witness_molecule_trial") or prior, None, sub, info
    veto = db.execute("""SELECT decision FROM domain_terminal WHERE parent=? AND ordinal=?""",
                      (parent, i)).fetchone()
    if veto:
        return "terminal_" + veto[0], None, sub, info
    if (space["coupling"] or space["edits"] or sorted(original) != sorted(t[:3] for t in terms)
            or any(g != sub.get(m, specs[m][3]) for m, _, _, g in terms)):
        return "changed_parent_column", None, sub, info
    if len(sources) != 1:
        return "ambiguous_publisher_equations", None, sub, info
    hit, = sources
    if hit["issue"] or hit["projection"]:
        return hit["issue"] or "unconfirmed_projection", None, sub, info
    if any(re.search(r"\b(monobrosylate|salt|hydrochloride|hydrobromide)\b", specs[m][0], re.I) for m in sub):
        return "unverified_salt_identity", None, sub, info
    if part != "metabolic" or hit["source"] != "ModelSEED" or hit["decision"] != "verified_form":
        return "not_publisher_metabolic_form", None, sub, info
    if len(sub) != 1 or any(_screen(specs[m], g, True) for m, _, _, g in terms):
        return "unsupported_member", None, sub, info
    old = signature([(specs[m][3], k, Fraction(q)) for m, k, q in original])
    assigned = signature([(g, k, Fraction(q)) for _, k, q, g in terms])
    decision, target = _attempt(db, parent, hit["accession"], old, assigned, next(iter(sub)), specs, info)
    return decision, target, sub, info


def audit(db):
    """Write only the new address ledger. Refuse to overwrite prior decisions."""
    rows, stats = _locate(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    db.execute(_TABLE)
    decisions = Counter()
    with rdBase.BlockLogs():
        for row in rows:
            decision, child, sub, info = _review(db, row, specs)
            db.execute("INSERT INTO original_form VALUES(?,?,?,?,?,?)",
                       (*row[:2], child, decision, dump(sub), dump(info)))
            decisions[decision] += 1
    return dict(**stats, reviewed=len(rows), reviewed_parents=len({r[0] for r in rows}), decisions=dict(decisions))
