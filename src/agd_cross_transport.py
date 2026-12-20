"""R19: classify transport EC labels on original *relative* Rhea roles.

A missing location remains missing.  A separate two-site BiGG or MetaCyc
equation can support the cargo class, never rewrite a third relative role.
This ledger is not a route to EZS, physical compartments or flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import rdBase

from .agd_domain_references import _activities, _labels, _originals, _rows
from .agd_ec_coverage import _definitions, _PINS, _resolve
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read, _SPROT, _SPROT_SHA
from .agd_expand_witness import _strict
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_reconcile_ec import _notes
from .agd_reconcile_inorganic import _source_reader
from .agd_replay_ec import _NEGATIVE
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_mnx import _rhea_record
from .agd_union_prepare import dump
from .agd_variant_cofactors import _clauses
from .agd_variant_sources import _equal, _ontology
from .agd_witness_labels import _same_owl


_FOLDER = "outputs/agd-cross-transport-20261221/"
_RECEIPT = "fecbebba19cca4a8d51f2e5bfd96e0bc892c30efb01ae2abb4f67011f2d6ae49"
_INPUTS = {_ENZYME: _PINS["enzyme.dat"], _AUDIT_FILE: _AUDIT_SHA, _CHEBI: _CHEBI_SHA,
           _SPROT: _SPROT_SHA, _FOLDER + "swiss.json": _RECEIPT}
_ROLES = {"In": 0, "Out": 1, "unassigned": 2}
_SCHEMA = (
    """CREATE TABLE cross_unassigned(equation_id TEXT REFERENCES annotation_equation,
        source TEXT,accession TEXT,raw_ec TEXT,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,source,accession,raw_ec),
        FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID""",
    """CREATE TABLE cross_transport(equation_id TEXT REFERENCES annotation_equation,
        ec TEXT,accession TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,ec,accession)) WITHOUT ROWID""",
)


def _locate(db):
    """Recompute the gap set, including unlinked, rejected and stale sources."""
    known = {}
    for rid, key in db.execute("""SELECT o.id,r.chemical_key FROM finite_outcome o
            JOIN replay_equation r USING(id) WHERE o.strict_structure AND r.strict_structure AND o.ec=''"""):
        if not key or key in known:
            raise ValueError("Nonunique strict R18 gap")
        known[key] = rid
    graphs = {(s, m): g for s, m, g in db.execute("""SELECT source,accession,graph
        FROM annotation_molecule WHERE issue='' AND graph!=''""")}
    authority = {(r, s, a, e) for r, s, a, e in db.execute(
        "SELECT equation_id,source,accession,raw_ec FROM domain_authority")}
    hits = {}
    for s, a, prior, raw in db.execute("""SELECT source,accession,decision,packet
            FROM annotation_source WHERE json_array_length(packet,'$.ec')>0"""):
        packet = json.loads(raw)
        problem, terms = _typed_terms(packet)
        if problem or any((s, m) not in graphs for m, k, q in terms):
            continue
        sig = signature([(graphs[s, m], k, q) for m, k, q in terms])
        if sig and (rid := known.get(_encode_key(sig))):
            if (packet["id"], packet["source"]) != (a, s):
                raise ValueError("Changed publisher identity: " + a)
            for ec in packet["ec"]:
                hits[rid, s, a, ec] = prior, packet
    result = {k: hits[k] for k in sorted(hits.keys() - authority)}
    if (len(known), len(hits), len(result)) != (28652, 2142, 162):
        raise ValueError("Unexpected R18 gap cohort")
    return result


def _supplement(root, linked, refs):
    """Swiss-Prot support must name the same activity, full equation, and EC."""
    receipt = json.loads(_read(root, _FOLDER + "swiss.json", _RECEIPT))
    content = _read(root, _FOLDER + "swiss.tsv", receipt["sha256"])
    expected = {entry for code in linked for entry in refs[code]}
    rows = list(_rows(content))
    if (receipt["release"] != "2026_04" or set(receipt["requested"]) != expected
            or len(expected) != len(rows) or len(expected) != int(receipt["count"])
            or {row["Entry"] for row in rows} != expected):
        raise ValueError("Changed Swiss-Prot supplement")
    result = defaultdict(list)
    for row in rows:
        entry = row["Entry"]
        for code, ordinal, equation, labels, block in _activities(row["Catalytic activity"]):
            if code in linked and entry in refs[code]:
                result[code].append(dict(ordinal=ordinal, entry=entry, equation=equation,
                                         labels=labels, block=block))
    return result, receipt["sha256"]


def _molecules(root, db, primary):
    codes = {p["accession"] for row in primary.values() for p in row["participants"]}
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), codes)
    read = _source_reader(db, {})
    specs = {}
    for row in primary.values():
        for p in row["participants"]:
            cid = p["accession"]
            item = read("Rhea", cid)
            if (not item or cid not in owl or not _same_owl(owl[cid], *item, p["inchikey"])
                    or not _equal(*item[1:], p["formula"], p["charge"])):
                raise ValueError("Changed ChEBI drawing: " + cid)
            specs[cid] = item
    return specs


def _warning(block, transported):
    """Permit only complete mechanism/family statements or explicit ion valence contrast."""
    if re.fullmatch(r"(?:Unlike P-type ATPases, it )?does not undergo phosphorylation "
                    r"during the transport(?: process)?\.", block, re.I):
        return "phosphorylation_mechanism"
    if re.fullmatch(r"This bacterial transporter does not belong to the ABC superfamily, "
                    r"and instead is a member of its own family, referred to as the \w+ family\.", block):
        return "family_membership"
    match = re.fullmatch(r"This enzyme transports (.+?), and cannot transport the divalent ions, "
                         r"contrary to EC [\d.]+, which mainly transports the divalent \w+ ion\.", block)
    if (match and len(transported) == 1 and transported[0][0] in match[1].split(" or ")
            and transported[0][1] == 1):
        return "excludes_other_valence"
    return "unresolved_adverse_note"


_FLOW = re.compile(
    r"\b(?P<in>import(?:s|ed|er|ers|ing)?|uptake|influx)\b|"
    r"\b(?P<out>export(?:s|ed|er|ers|ing)?|efflux)\b", re.I)
_CARGO = re.compile(
    r"\b(?:cargo|solute|substrate|species|transported (?:compound|ion|molecule)|"
    r"chemical (?:form|state|identity))\b", re.I)
_UNCERTAIN = re.compile(
    r"\b(?:unknown|uncertain|unconfirmed|unresolved|unclear|unidentified|undetermined|"
    r"(?:not|never) (?:\w+ ){0,4}(?:known|established|determined|identified|confirmed|verified|proven))\b",
    re.I)
# ChEBI identities at the reaction's recorded protonation state. Sum across
# all roles so e.g. phosphate transport can include a hydrolytic phosphate.
_HYDROLYSIS = {"CHEBI:30616": -1, "CHEBI:15377": -1, "CHEBI:456216": 1,
               "CHEBI:43474": 1, "CHEBI:15378": 1}


def _transport_scope(participants, definition, notes):
    """Veto contradictory labels; never assign a flux sign from prose or a hash."""
    blocks = [definition, *(b.strip() for b in notes.split("-!-") if b.strip())]
    caveats = [s for b in blocks for s in re.split(r"[.;]", b)
               if _CARGO.search(s) and _UNCERTAIN.search(s)]
    terms = list(_FLOW.finditer(" ".join(blocks)))
    stated = {m.lastgroup for m in terms}
    totals = Counter()
    mobile = defaultdict(Counter)
    for p in participants:
        key = p["accession"]
        amount = Fraction(p["signed_coefficient"])
        totals[key] += amount
        if p["location"]:
            mobile[key][p["location"]] += amount
    # Convert the equation to the ATP-consuming convention for comparison
    # only. Full reversal leaves this comparison unchanged.
    scale = -totals["CHEBI:30616"]
    comparison = "no_atp_hydrolysis"
    veto = "unconfirmed_cargo_identity" if caveats else None
    motion = None
    if scale and {k: v for k, v in totals.items() if v} == {
            k: v * scale for k, v in _HYDROLYSIS.items()}:
        if len(mobile) != 1:
            comparison = "multiple_cargo"
        else:
            amounts, = mobile.values()
            if amounts["In"] * amounts["Out"] >= 0:
                raise ValueError("Invalid single cargo roles")
            motion = "in" if amounts["In"] * scale > 0 else "out"
            if not stated:
                comparison = "no_explicit_term"
            elif len(stated) != 1:
                comparison = "ambiguous_terms"
                veto = veto or "ambiguous_transport_terms"
            elif motion not in stated:
                comparison = "conflict"
                veto = veto or "atp_hydrolysis_role_conflict"
            else:
                comparison = "consistent"
    return dict(cargo_caveats=caveats, direction_words=[m.group() for m in terms], comparison=comparison,
                atp_consuming_motion=motion, veto=veto)


def _oriented(terms, data, roles):
    """Unlike the search signature, lock signs, multiplicities and named sides."""
    if {k for m, k, q in terms} != set(roles):
        return None
    return sorted((data[m][0], roles[k], Fraction(q)) for m, k, q in terms)


def _origin(db, rid, packet, specs, detail):
    row, = db.execute("""SELECT t.parent,t.substitutions,t.terms,a.terms,r.annotations,
               r.role_count,r.lower_bound,r.upper_bound
            FROM variant_trial t JOIN annotation_equation a ON a.id=t.parent
            JOIN reaction r ON r.id=t.parent JOIN replay_active_instance i USING(parent,child)
            WHERE t.child=? AND t.method='accession' AND t.relation='new_instance'
            AND a.kind='closed' AND a.partition='transport'""", (rid,))
    parent, subs, target, original, raw, n, lower, upper = row
    old, changed, terms = json.loads(original), json.loads(subs), json.loads(target)
    code = packet["id"]
    origins = [a for a, in db.execute("""SELECT accession FROM annotation_origin
        WHERE source='Rhea' AND prior_id=? ORDER BY 1""", (parent,))]
    aliases = list(db.execute("""SELECT a.old_id,o.accession FROM annotation_alias a
        JOIN annotation_origin o ON o.prior_id=a.old_id AND o.source='Rhea'
        WHERE a.equation_id=? AND a.old_id<>? ORDER BY 1,2""", (parent, parent)))
    detail.update(parent=parent, parent_sources=origins, prior_aliases=[list(x) for x in aliases],
                  original_terms=old, substitutions=changed, child_terms=terms)
    if (n, lower, upper) != (3, 0, 0) or not changed:
        return "not_closed_relative_roles"
    expected = _oriented(packet["terms"], specs, _ROLES)
    if (not expected or balance([(*specs[m][1:], Fraction(q)) for m, k, q in packet["terms"]])):
        return "invalid_relative_source"
    child = db.execute("""SELECT terms,chemical_key FROM replay_equation WHERE id=? AND strict_structure
        AND partition='transport' AND NOT ez_ready AND flux_id IS NULL""", (rid,)).fetchone()
    if not child or terms != json.loads(child[0]) or _encode_key(signature(expected)) != child[1]:
        raise ValueError("Changed registered transport column: " + rid)
    data = {m: (g, f, z) for m, g, f, z in db.execute("""SELECT id,smiles,formula,charge
        FROM finite_compound WHERE id IN (SELECT mid FROM annotation_term
            WHERE equation_id IN (?,?))""", (parent, rid))}
    baseline = [list(t) for t in db.execute("""SELECT metabolite_id,role,coefficient
        FROM reaction_term WHERE reaction_id=? ORDER BY slot""", (parent,))]
    if old != baseline or not changed.keys() <= {m for m, k, q in old}:
        raise ValueError("Original transport slots changed: " + parent)
    for (m, k, q), (new, site, amount) in zip(old, terms, strict=True):
        g, f, z = data[new]
        if (changed.get(m, data[m][0]) != g or (site, amount) != (k, q)
                or not _equal(f, z, *data[m][1:]) or _strict(g, f, z) != g):
            raise ValueError("Invalid transport substitution: " + m)
    if _oriented(terms, data, {i: i for i in range(3)}) != expected:
        return "signed_relative_role_conflict"
    if (origins != [code] or json.loads(raw)["representative_legacy_id"] != "rhea_review_" + code
            or json.loads(raw)["original_names"] != [packet["equation"]]):
        return "not_the_original_accession"
    return ""


def _independent(db, packet, specs, ec):
    """Separate two-site originals: compare *their* explicit locations and signs.

    This is one possible completion.  Identity of signed slots in a distinct
    two-site record does not merge or relabel a relative Rhea compartment.
    """
    expected = _oriented(packet["terms"], specs, {"In": 0, "Out": 1, "unassigned": 0})
    sig = signature(expected)
    if not sig:
        return []
    key = _encode_key(sig)
    columns = [r for r, in db.execute("""SELECT id FROM replay_equation
        WHERE chemical_key=? AND strict_structure AND partition='transport'""", (key,))]
    if len(columns) != 1:
        return []
    rid, = columns
    records = []
    for a, raw in db.execute("""SELECT accession,detail FROM cross_bigg_source
            WHERE decision='exact_column' AND child=? ORDER BY accession""", (rid,)):
        proof = json.loads(raw)
        src = proof["packet"]
        if (not src["xml_confirmed"] or src["terms"] != proof["terms"] or src["id"] != a
                or proof["chemical_key"] != key or src["source"] != "BiGG"):
            raise ValueError("Changed XML evidence: " + a)
        if packet["id"] not in {s.partition("#")[0] for s in src["refs"].get("Rhea", ())}:
            continue
        graphs = {m: (v["graph"], v["formula"], v["charge"]) for m, v in proof["molecules"].items()}
        for outer in ("e", "p"):
            roles = {"c": 0, outer: 1}
            if (_oriented(src["terms"], graphs, roles) == expected
                    and not balance([(*graphs[m][1:], Fraction(q)) for m, k, q in src["terms"]])):
                records.append(dict(source="BiGG", accession=a, child=rid, terms=src["terms"],
                                    roles=roles, ec=src["ec"], chemical_key=key))
    read = _source_reader(db, {})
    for a in sorted(packet["refs"].get("MetaCyc", ())):
        row = db.execute("""SELECT packet FROM annotation_source WHERE source='MetaCyc'
            AND accession=? AND equation_id=? AND decision='exact'""", (a, rid)).fetchone()
        if not row:
            continue
        src = json.loads(row[0])
        if (_scope(src) or ec not in src.get("ec_evidence", {}).get("history", ())
                or src["id"] != a or src["source"] != "MetaCyc" or ec not in src["ec"]):
            continue
        if not (xref := src.get("source_equations", {}).get("xref")):
            continue
        terms, issue = _parse(xref, "xref")
        roles = {"cco:CCO-IN": 0, "cco:CCO-OUT": 1}
        if (issue or any(k not in roles for m, k, q in terms)
                or sorted([[m, str(roles[k]), q] for m, k, q in terms]) != sorted(src["terms"])):
            continue
        graphs = {m: read("MetaCyc", m) for m, k, q in terms}
        if (all(graphs.values()) and _oriented(terms, graphs, roles) == expected
                and not balance([(*graphs[m][1:], Fraction(q)) for m, k, q in terms])):
            records.append(dict(source="MetaCyc", accession=a, child=rid, terms=terms,
                                roles=roles, ec=src["ec"], chemical_key=key))
    return records


def _scope_decision(packet, ec, info):
    """An explicit independent, same-activity positive is essential for alternatives."""
    if veto := info["source_scope"]["veto"]:
        return veto
    if any(w["kind"] == "unresolved_adverse_note" for w in info["warnings"]):
        return "unresolved_adverse_note"
    if packet["equation"] in info["clauses"]:
        return "current_main_clause"
    confirmed = False
    for row in info["swiss"]:
        if row["equation"] != packet["equation"] or row["labels"] and row["labels"] != [ec]:
            return "conflicting_activity"
        if row["labels"] == [ec]:
            confirmed = True
    if confirmed:
        return "same_activity_ec"
    # A named cargo in ENZYME comments alone is insufficient, especially
    # when a carrier is shown only in the formal class-level equation.
    refs = info["two_site_witnesses"]
    if not any(a["source"] == "MetaCyc" and any(b["source"] == "BiGG" and a["child"] == b["child"]
                                                for b in refs) for a in refs):
        return "missing_independent_activity"
    mobile = [(p["name"], p["location"], str(p["signed_coefficient"])) for p in info["participants"]
              if p["location"]]
    if len(mobile) == 2:
        name = mobile[0][0]
        if (sorted(mobile) == [(name, "In", "1"), (name, "Out", "-1")]
                and re.search(r"\bimports " + re.escape(name) + r" preferentially\.", info["notes"])):
            return "joint_named_cargo"
    return "no_explicit_cargo_scope"


def _review(db, rid, ec, packet, info, records):
    primary, specs, definitions, clauses, comments, extra = records
    code = packet["id"]
    row = primary[code]
    if (_rhea_record(row, packet["raw_refs"]) != packet or packet["status"] != "Approved"
            or packet["replacements"] or not packet["transport"] or not row["source_balance"]
            or row["balance_state"] != "balanced" or row["source_parse_issues"]
            or set(row["known_source_locations"]) != {"In", "Out"}
            or row["transport_location_unassigned"] != sum(k == "unassigned" for m, k, q in packet["terms"])):
        raise ValueError("Changed Rhea transport primary: " + code)
    if (ec not in packet["classification"] or not ec.startswith("7.")
            or _resolve(definitions, ec) != (ec, "current")):
        return "noncurrent_transport_label"
    participants = row["participants"]
    moved = sorted({(p["name"], specs[p["accession"]][2]) for p in participants if p["location"]})
    notes = comments.get(ec, "")
    warnings = [dict(text=block, kind=_warning(block, moved))
                for block in map(str.strip, notes.split("-!-")) if _NEGATIVE.search(block)]
    info.update(source="Rhea", accession=code, equation=packet["equation"], packet=packet,
                participants=participants, roles=_ROLES, physical_compartments_assigned=False,
                role_2="unassigned", ez_ready=False, flux_transfer=False, direction=None,
                molecules={p["accession"]: specs[p["accession"]] for p in participants},
                clauses=sorted(clauses.get(ec, ())), notes=notes, warnings=warnings,
                source_scope=_transport_scope(participants, definitions[ec], notes),
                definition=definitions[ec], swiss=extra.get(code, []))
    if reason := _origin(db, rid, packet, specs, info):
        return reason
    parent = info["parent"]
    if not db.execute("""SELECT 1 FROM variant_transfer_check t JOIN annotation_ec a
            ON t.parent=a.equation_id AND a.ec=t.ec WHERE parent=? AND child=? AND t.ec=?
            AND decision='transport_requires_direct_evidence' AND a.normalization='current'
            AND a.basis='own'""", (parent, rid, ec)).fetchone():
        return "unconfirmed_parent_scope"
    if db.execute("""SELECT 1 FROM reconcile_ec WHERE equation_id IN (?,?) AND ec=?
            AND decision IN ('contradicted','disputed_primary','different_principal_equation')
            UNION SELECT 1 FROM r7_ec_exception WHERE equation_id IN (?,?) AND ec=?""",
                  (rid, parent, ec, rid, parent, ec)).fetchone():
        return "prior_counterevidence"
    info["two_site_witnesses"] = _independent(db, packet, specs, ec)
    basis = info["basis"] = _scope_decision(packet, ec, info)
    if basis in {"current_main_clause", "same_activity_ec", "joint_named_cargo"}:
        return "registered"
    return basis


def audit(root, db):
    root = Path(root)
    hits = _locate(db)
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses = _definitions(text), _clauses(text)
    wanted = {a for rid, s, a, ec in hits if s == "Rhea"}
    primary, refs = _originals(root, db, wanted)
    linked = {a for rid, s, a, ec in hits if s == "Rhea" and primary[a]["equation"] not in clauses.get(ec, ())}
    extra, sha = _supplement(root, linked, refs)
    results, transport = [], []
    counts, bases, witnesses = Counter(), Counter(), Counter()
    with rdBase.BlockLogs():
        records = primary, _molecules(root, db, primary), definitions, clauses, dict(_notes(text)), extra
        for (rid, s, a, ec), (status, packet) in hits.items():
            if _scope(packet) != status:
                raise ValueError("Unexpected rejection: " + a)
            label, present = _labels([ec], definitions)
            info = dict(original_decision=status, normalized=present, ec_status=label,
                        equation=packet["equation"], terms=packet["terms"], accession=a, source=s)
            if status == "unresolved_transport_roles" and s == "Rhea":
                verdict = _review(db, rid, ec, packet, info, records)
                transport.append((rid, ec, a, verdict, dump(info)))
                bases[info.get("basis", verdict)] += 1
                witnesses.update(sorted({i["source"] for i in info.get("two_site_witnesses", [])}))
            elif status in {"obsolete", "historical_only_id"}:
                verdict = status
            else:
                raise ValueError("Unhandled R18 source decision: " + a)
            results.append((rid, s, a, ec, verdict, dump(info)))
            counts[verdict] += 1
    if len(transport) != 49 or len({r[0] for r in transport}) != 47:
        raise ValueError("Incomplete relative transport review")
    for sql in _SCHEMA:
        db.execute(sql)
    db.executemany("INSERT INTO cross_unassigned VALUES(?,?,?,?,?,?)", results)
    db.executemany("INSERT INTO cross_transport VALUES(?,?,?,?,?)", transport)
    return dict(reviewed=len(results), transport=len(transport), decisions=dict(counts), bases=dict(bases),
                witnesses=dict(witnesses), registered=counts["registered"],
                registered_equations=len({r[0] for r in transport if r[3] == "registered"}),
                sha256={**_INPUTS, _FOLDER + "swiss.tsv": sha})
