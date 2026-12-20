"""Rhea hierarchy audit of registered paired instances, without EC grants.

Only direct, direction-complete RDF edges count. A parent class can have
several current enzyme entries; no evidence here selects a protein, a chain
length preference, an assay direction, or a flux bound.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_direct_scope as direct
from .agd_ec_evidence import _edges
from .agd_formula_join import balance, signature
from .agd_formula_residual import _edit
from .agd_paired_family import _REDOX, _paired
from .agd_union_catalogue import _encode_key


_PINS = {k: direct._PINS_EXTRA[k] for k in (direct._RDF_FILE, direct._AUDIT_FILE, direct._ENZYME)}
_OX = "*C1=C(*)C(=O)C(*)=C(*)C1=O"
_RED = "*c1c(*)c(O)c(*)c(*)c1O"


def _neutral(term):
    """Formal comparison only: protonate a unique ring O-, not a free residual."""
    if term["charge"] == 0:
        return term, dict(delta=0, forward=[], reverse=[])
    if term["charge"] != -1:
        return None
    original = Chem.MolFromSmiles(term["graph"])
    sites = original.GetSubstructMatches(Chem.MolFromSmarts("[O-;D1;H0]-[C;R]"))
    if len(sites) != 1:
        return None
    site, carbon = sites[0]
    neutral = Chem.Mol(original)
    oxygen = neutral.GetAtomWithIdx(site)
    oxygen.SetNumExplicitHs(1)
    oxygen.SetFormalCharge(0)
    if Chem.SanitizeMol(neutral, catchErrors=True):
        return None
    order = range(original.GetNumAtoms())
    forward, reverse = _edit(original, neutral, order), _edit(neutral, original, order)
    g, f = Chem.MolToSmiles(neutral), CalcMolFormula(neutral)
    if (forward != [[site, site, "O", 1]] or reverse != [[site, site, "O", -1]]
            or direct._strict(g, f, 0) != g
            or direct._composition(f) != direct._composition(term["formula"]) + Counter(H=1)):
        return None
    # Include the atom ordering used to replay both edits, not the order in the
    # canonical neutral SMILES (which can reorder the ring).
    return dict(term, graph=g, formula=f, charge=0), dict(
        delta=1, ring_carbon=carbon, original=term["graph"], formal_neutral=g,
        mapping=list(order), forward=forward, reverse=reverse, published_neutral_claimed=False)


def _redox(ox, red):
    """Replay the two para oxygen sites and preserve the complete substituted graph."""
    x, y = _neutral(ox), _neutral(red)
    if not x or not y:
        return None
    left, right = _REDOX[_RED, _OX]
    patterns = {"quinone": right, "fused_quinone": right.replace("[C:7]=[C:8]", "[c:7]:[c:8]")}
    matched = [k for k, rule in patterns.items() if _paired(y[0], x[0], (left, rule))]
    if len(matched) != 1:
        return None
    return dict(core=matched[0], redox_replay="both_directions", oxidized=x[1], reduced=y[1],
                oxidized_member=ox["mid"], reduced_member=red["mid"])


def _packet(db, accession, audited=None):
    row, = db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                      (accession,)).fetchone()
    data = json.loads(row)
    if (data["id"] != accession or data["source"] != "Rhea" or data["status"] != "Approved"
            or data["transport"] or data["issue"] or any(r != "0" for m, r, q in data["terms"])):
        raise ValueError("Missing current Rhea source: " + accession)
    if audited:
        terms = Counter((t["accession"], Fraction(t["signed_coefficient"])) for t in audited["participants"])
        if (not audited["source_balance"] or audited["source_parse_issues"] or audited["known_source_locations"]
                or audited["rhea_status"] != data["status"] or audited["equation"] != data["equation"]
                or audited["direction_aliases"] != data["direction_aliases"]
                or set(audited["ec"]) != set(data["ec"])
                or terms != Counter((m, Fraction(q)) for m, _, q in data["terms"])):
            raise ValueError("Rhea audit/source disagreement: " + accession)
    return data


def _inventory(db, sources):
    seen, fixed = set(), {}
    for rid, code, n, key, mode, raw, registered, strict in db.execute("""
        SELECT p.equation_id,p.accession,p.n,p.chemical_key,p.decision,p.detail,e.chemical_key,e.strict_structure
        FROM paired_trial p LEFT JOIN replay_equation e ON e.id=p.equation_id ORDER BY 1,2,3"""):
        trial, source = json.loads(raw), sources[code]
        terms = trial["terms"]
        shape = Counter((t["parent_mid"], str(t["role"]), Fraction(t["q"])) for t in terms)
        expected = Counter((m, r, Fraction(q)) for m, r, q in source["terms"])
        sig = signature([(t["graph"], t["role"], Fraction(t["q"])) for t in terms])
        if (not strict or trial["accession"] != code or trial["n"] != n or trial["chemical_key"] != key
                or key != registered or not sig or _encode_key(sig) != key or shape != expected
                or (rid, code) in seen or balance([
                    (t["formula"], t["charge"], Fraction(t["q"])) for t in terms])):
            raise ValueError("Changed registered source column: " + rid)
        seen.add((rid, code))
        for t in terms:
            if direct._strict(t["graph"], t["formula"], t["charge"], t["inchikey"]) != t["graph"]:
                raise ValueError("Graph or stereo conflict: " + t["mid"])
            mid = t["parent_mid"]
            if mid.startswith("CHEBI:"):
                if mid not in fixed:
                    fixed[mid], = db.execute(
                        "SELECT graph FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                        (mid,)).fetchone()
                if fixed[mid] and t["graph"] != fixed[mid]:
                    raise ValueError("Reassigned a fixed source graph: " + mid)
        pair = [t for t in terms if t["parent_mid"].startswith("POLYMER:")]
        if len(pair) != 2 or sum(Fraction(t["q"]) for t in pair):
            raise ValueError("Unpaired polymer slots: " + rid)
        for t in pair:
            e = t["evidence"]
            offset = e.get("index_offset", 0)
            if offset:
                slot = direct._material(db, "Rhea", t["parent_mid"])
                base = direct._material(db, "Rhea", e["polymer"])
                if (offset != 1 or not base["name"].endswith("(n)")
                        or slot["name"] != base["name"][:-2] + "n+1)"
                        or any(slot[k] != base[k].replace(">n<", ">n+1<") for k in ("formula", "raw_charge"))):
                    raise ValueError("Changed adjacent polymer index")
            if (not offset and e["polymer"] != t["parent_mid"] or not e["authority"]
                    or e.get("n", e.get("length")) != n + offset):
                raise ValueError("Inconsistent repeat evidence: " + t["mid"])
        yield rid, code, mode, n, key, terms


def _shape(db, record):
    """Bind a redox rule to BOTH wildcard drawings, not a chemical name."""
    fixed, generic = {}, {}
    h = Fraction()
    for m, _, q in record["terms"]:
        data = direct._material(db, "Rhea", m)
        if m in fixed or m in generic:
            raise ValueError("Nonunique master term: " + m)
        if data["smiles"] == "[H+]":
            h += Fraction(q)
        elif "*" in data["smiles"]:
            g = Chem.MolToSmiles(Chem.MolFromSmiles(data["smiles"]))
            if g not in {_RED, _OX} or data["charge"] != 0:
                return None
            if data["formula"] != ("C6H2O2R4" if g == _RED else "C6O2R4"):
                return None
            generic[m] = dict(graph=g, q=q)
        elif m.startswith("POLYMER:"):
            return None
        else:
            fixed[m] = q
    if len(generic) != 2 or {s["graph"] for s in generic.values()} != {_RED, _OX}:
        return None
    return dict(fixed=fixed, generic=generic, protons=str(h))


def _compare(terms, shape, sign):
    """Express the child on the published parent side; never modify an AGD coefficient."""
    if not shape:
        return "unsupported_parent_chemistry", {}
    slots, fixed, child_h = {}, {}, Fraction()
    for t in terms:
        mid, q = t["parent_mid"], sign * Fraction(t["q"])
        if mid.startswith("POLYMER:"):
            if t["evidence"].get("index_offset", 0) or q in slots:
                return "different_counter_or_multiplicity", {}
            slots[q] = t
        elif t["graph"] == "[H+]":
            if t["charge"] != 1 or t["formula"] != "H":
                return "wrong_proton_form", {}
            child_h += q
        else:
            if mid in fixed:
                return "ambiguous_fixed_member", {}
            fixed[mid] = str(q)
    required = {v["graph"]: Fraction(v["q"]) for v in shape["generic"].values()}
    if (fixed != shape["fixed"] or set(slots) != set(required.values())
            or len(slots) != 2 or sum(slots)):
        return "fixed_or_signed_terms_differ", dict(compared=fixed)
    proof = _redox(slots[required[_OX]], slots[required[_RED]])
    if not proof:
        return "unverified_redox_pair", {}
    # The formal change d adds d protons to the participant, so the separate
    # H+ coefficient must change by -q*d. Reverse with the opposite sign.
    shift = sum(required[g] * proof[k]["delta"] for g, k in ((_OX, "oxidized"), (_RED, "reduced")))
    parent_h = Fraction(shape["protons"])
    proof.update(child_h=str(child_h), parent_h=str(parent_h), signed_hq_change=str(shift),
                 forward_h=str(child_h - shift), reverse_h=str(parent_h + shift))
    if child_h - shift != parent_h or parent_h + shift != child_h:
        return "proton_coupling_conflict", proof
    return "verified", proof


def _relations(root, db, sources, text):
    definitions, clauses = direct._definitions(text), direct._clauses(text)
    notes, result = dict(direct._notes(text)), defaultdict(dict)
    for parent, child, sign in _edges(root):
        code, ancestor = child["master_id"], parent["master_id"]
        if code not in sources:
            continue
        if ancestor in result[code] or _packet(db, code, child) != sources[code]:
            raise ValueError("Changed Rhea subclass edge: " + code)
        packet = _packet(db, ancestor, parent)
        eligible = sorted(ec for ec in packet["ec"] if packet["equation"] in clauses.get(ec, ())
                          and direct._resolve(definitions, ec) == (ec, "current"))
        # _edges has verified the exact four master, LR, RL, bidirectional edges.
        order = [0, 1, 2, 3] if sign == 1 else [0, 2, 1, 3]
        links = [[child["direction_aliases"][i], parent["direction_aliases"][j]]
                 for i, j in enumerate(order)]
        result[code][ancestor] = dict(
            relation="rdfs:subClassOf", direction_links=links, sign=sign, parent=ancestor,
            parent_equation=packet["equation"], parent_ec=sorted(packet["ec"]),
            current_clauses=eligible, parent_shape=_shape(db, packet),
            parent_notes={ec: notes.get(ec, "") for ec in eligible},
            shared_pmids=sorted(set(packet["pmids"]) & set(sources[code]["pmids"])),
            rdf_sha256=direct._RDF_SHA)
    return result


def collect(root, db):
    """Return (equation_id, source, parent) -> (state, evidence) and audit totals.

    An empty parent means no direct edge. current_ec records compatible parent
    clauses, never active labels or permission to use the child in a model.
    """
    root = Path(root)
    direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    text = direct._check(root / direct._ENZYME, _PINS[direct._ENZYME]).read_text()
    sources = {code: _packet(db, code) for code, in db.execute(
        "SELECT DISTINCT accession FROM paired_trial ORDER BY accession")}
    decisions, new = {}, Counter()
    with rdBase.BlockLogs():
        parents = _relations(root, db, sources, text)
        for rid, code, mode, n, key, terms in _inventory(db, sources):
            source = sources[code]
            for parent, relation in (parents.get(code) or {"": {}}).items():
                info = dict(relation, source=code, equation=source["equation"], source_ec=source["ec"],
                            source_references=source["refs"], raw_refs=source["raw_refs"],
                            current_ec=[], chemical_key=key, n=n, registration=mode,
                            parent_ec_transfer=False, specific_activity_inferred=False,
                            target_protein_assigned=False, assay_direction=None, flux_transfer=False)
                if not parent:
                    state = "no_direct_parent"
                else:
                    verdict, proof = _compare(terms, relation["parent_shape"], relation["sign"])
                    info.update(chemical_check=verdict, proof=proof)
                    eligible = relation["current_clauses"]
                    if not eligible:
                        state = "parent_without_current_ec"
                    elif verdict != "verified":
                        state = verdict
                    elif set(source["ec"]) - set(eligible):
                        state = "child_ec_conflict"
                    else:
                        # A narrower explicit child clause cannot be broadened
                        # just because two EC definitions share a parent.
                        info["current_ec"] = sorted(set(source["ec"])) or eligible
                        state = "verified_single" if len(info["current_ec"]) == 1 else "verified_multiple"
                decisions[rid, code, parent] = state, info
                if mode == "new_closed" and not source["ec"]:
                    new[state] += 1
    counts = Counter(state for state, _ in decisions.values())
    return decisions, dict(trials=len({k[:2] for k in decisions}), sources=len(sources),
                           relations=sum(map(len, parents.values())), decisions=dict(counts),
                           new_without_source_ec=dict(new), inputs=_PINS, sha256=_PINS)
