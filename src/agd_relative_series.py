"""Read-only public chemical evidence for nonordinary Rhea polymer columns.

A relative In/Out label is never a physical compartment. A symbolic multiplier
is accepted only when the parent SRU, explicit child, fixed substrate and
whole-column balance give the same integer. No assignments or model edits.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import permutations, product
import json
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_direct_scope as direct, agd_paired_family as family
from . import agd_series_family as series, agd_series_member as member
from . import agd_variant_sources as registry
from .agd_formula_join import balance, signature
from .agd_union_catalogue import _encode_key


PINS = {
    **member.PINS_MEMBER, direct._AUDIT_FILE: direct._AUDIT_SHA,
    **{k: v for k, v in registry.PINS.items() if k.startswith(registry._PATH)
       and Path(k).name.split(".")[0] in {"status", "chemical_data", "structure_registry"}},
}
_GROUPS = dict(symbolic_coefficient=39, unresolved_transport_roles=12, preliminary=6,
               four_slots=9, not_ordinary=4)


def _origins(root, db):
    packets, groups = {}, {}
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND packet LIKE '%POLYMER:%' ORDER BY accession"""):
        record = json.loads(raw)
        count = sum(m.startswith("POLYMER:") for m, _, _ in record["terms"])
        reason = record["issue"] or ("four_slots" if count == 4 else
                                     "not_ordinary" if count == 2 and record["transport"] else "")
        if reason:
            packets[code] = record
            groups[code] = reason
    if Counter(groups.values()) != _GROUPS:
        raise ValueError("Unexpected nonordinary polymer archive")
    originals = {}
    path = direct._check(root / direct._AUDIT_FILE, direct._AUDIT_SHA)
    with path.open() as stream:
        for line in stream:
            row = json.loads(line)
            code = row["master_id"]
            if code not in packets or row["id"] != code:
                continue
            packet = packets[code]
            if (code in originals or packet["replacements"]
                    or family._rhea_record(row, packet["raw_refs"]) != packet):
                raise ValueError("Changed Rhea record: " + code)
            originals[code] = row
    if originals.keys() != packets.keys():
        raise ValueError("Missing polymer record")
    return dict(sorted(originals.items())), groups


def _prenyl_chain(cis_count):
    """The archived di-trans scaffold, retaining both phosphate termini and all stereo."""
    if cis_count < 0:
        raise ValueError("Invalid poly-cis length")
    raw = ("CC(C)=CCC/C(C)=C/CC/C(C)=C/" + "CC/C(C)=C\\" * cis_count
           + "COP(=O)([O-])OP(=O)([O-])[O-]")
    return Chem.MolToSmiles(Chem.MolFromSmiles(raw))


def _poly_cis(root, slot, child, registered):
    spec = dict(base="C20H33O7P2", unit="C5H8", charge=-3, delta=0, offset=-1)
    if slot["spec"] != spec or len(registered[slot["cid"]]) != 1:
        raise ValueError("Unverified n-1 poly-cis class")
    graph, f, z, sid, status = registered[slot["cid"]][0]
    layer, = [json.loads(row["layers"]) for row in registry._table(root, "structure_registry")
              if row["structure_id"] == sid]
    unit, = json.loads(layer["SGROUP_DATA"])
    if (status not in ("CHECKED", "OK") or f != "(C5H8)n.C20H33O7P2" or int(z) != -3
            or unit != dict(type="SRU", atoms=[15, 16, 17, 18, 19], bonds=[[14, 15], [19, 20]],
                            index=1, connect="HT", label="n")
            or graph != layer["CANONICAL_SMILES"] or graph != _prenyl_chain(2)
            or CalcMolFormula(Chem.MolFromSmiles(graph)) != layer["FORMULA"]
            or layer["FORMULA"] != "C25H41O7P2-3"):
        raise ValueError("Unconfirmed poly-cis repeat boundary")
    n = series._length(spec, child)
    if not n or n < 2 or child["graph"] != _prenyl_chain(n):
        raise ValueError("Poly-cis member formula or isomer mismatch")
    proof = dict(parent=slot["cid"], structure_id=sid, parent_graph=graph, unit=unit,
                 parent_formula=f, registry_status=status, n=n, sru_count=n-1,
                 double_bonds=["E"]*2 + ["Z"]*n, complete_drawing_reproduced=True)
    return n, dict(child, evidence=dict(child["evidence"], authority=proof, n=n))


def _multiplier(participants, fixed, n):
    """Independent integer check: solve the carbon balance, not the name."""
    signed = Counter()
    for p in participants:
        value = p["coefficient"]
        if value not in {"1", "N"} or (value == "N") != (p["signed_coefficient"] is None):
            raise ValueError("Unbounded symbolic coefficient")
        term = fixed[p["accession"]]
        signed[value] += (-1 if p["side"] == "left" else 1) * direct._composition(term["formula"])["C"]
    if not signed["N"] or Fraction(-signed["1"], signed["N"]) != n or n < 1:
        raise ValueError("Polymer length does not determine the multiplier")
    if not any(fixed[p["accession"]]["graph"] == _prenyl_chain(0) and p["side"] == "left" and p["coefficient"] == "1"
               for p in participants):
        raise ValueError("Missing di-trans precursor")


def _key(terms):
    sig = signature([(t["graph"], t["role"], Fraction(t["q"])) for t in terms])
    if not sig or balance([(t["formula"], t["charge"], Fraction(t["q"])) for t in terms]):
        raise ValueError("Incomplete or unbalanced relative equation")
    return _encode_key(sig)


def _column(code, row, n, chosen, core):
    relative = row["source_transport"]
    roles = {"In": 0, "Out": 1} if relative else {"": 0}
    participants = row["participants"]
    if ({p["location"] for p in participants} != set(roles) or row["rhea_status"] != "Approved"
            or row["source_parse_issues"] or not row["source_balance"]):
        raise ValueError("Missing relative role or uncertain source: " + code)
    if not relative:
        _multiplier(participants, chosen, n)
    terms = []
    for p in participants:
        mid, q = p["accession"], p["signed_coefficient"]
        if q is None:
            if relative or p["coefficient"] != "N":
                raise ValueError("Cannot set a transport count from chain length")
            q = str(-n if p["side"] == "left" else n)
        if Fraction(q) * (-1 if p["side"] == "left" else 1) <= 0:
            raise ValueError("Invalid term direction")
        terms.append(dict(chosen[mid], parent_mid=mid, q=q, role=roles[p["location"]],
                          location=p["location"], source_coefficient=p["coefficient"]))
    return dict(accession=code, equation=row["equation"], n=n, terms=terms, chemical_key=_key(terms),
                partition="transport" if relative else "metabolic", represented_by=[], related_by=[],
                basis="relative_prenyl_series" if relative else "fixed_symbolic_series", proofs={},
                pair_proof=dict(n=n, core=core, roles=roles, physical_compartments_assigned=False,
                                specific_activity_inferred=False, flux_transfer=False))


def _assign(row, slots, pools):
    parts = row["participants"]
    mids = [p["accession"] for p in parts if p["accession"] in slots]
    locations = Counter(p["location"] for p in parts)
    if any(part.get("location") for part in parts) and not row["source_transport"]:
        raise ValueError("Unmarked relative location")
    missing = sorted({m for m in mids if not slots[m]["strict_children"]})
    if row["rhea_status"] != "Approved":
        return "preliminary", []
    if row["source_transport"] and any(p["signed_coefficient"] is None for p in parts):
        return "independent_transport_multiplier", []
    if row["source_transport"] and set(locations) != {"In", "Out"}:
        return "incomplete_relative_roles", []
    if missing:
        return "no_strict_direct_member", []
    if row["source_transport"]:
        if (len(mids) != 2 or len(set(mids)) != 2 or sum(Fraction(p["signed_coefficient"])
                for p in parts if p["accession"] in mids)):
            return "not_paired", []
    elif len(mids) != 1 or any(p["coefficient"] not in {"1", "N"} for p in parts):
        return "unsupported_symbolic_relation", []
    lengths = sorted(set.intersection(*(set(pools[m]) for m in mids)))
    return ("", lengths) if lengths else ("no_verified_length", [])


def _assemble(db, code, row, group, slots, pools, ontology):
    parts = row["participants"]
    mids = [p["accession"] for p in parts if p["accession"] in slots]
    reason, lengths = _assign(row, slots, pools)
    audit = dict(accession=code, equation=row["equation"], original_terms=parts, polymers=mids,
                 source_status=row["rhea_status"], category=group, issues=[], lengths=lengths, instances=0,
                 missing_members=sorted({m for m in mids if not slots[m]["strict_children"]}),
                 unplaced=sorted(p["participant"] for p in parts if row["source_transport"] and not p["location"]))
    if reason:
        audit.update(status=reason, issues=[dict(reason=reason)])
        return audit, []
    fixed = [p for p in parts if p["accession"] not in mids]
    materials, issues = family._fixed(db, fixed, ontology, {})
    if issues or len(materials) != 1 or materials[0][0] != "fixed":
        audit.update(status="unresolved_fixed_participant", issues=issues)
        return audit, []
    items = []
    for n in lengths:
        for resolved in product(*(pools[m][n] for m in mids)):
            core = "di_trans_poly_cis"
            if row["source_transport"]:
                core = series._core(*resolved)
                if core not in ("quinone", "fused_quinone"):
                    raise ValueError("Noncorresponding relative pair: " + code)
            chosen = {**materials[0][1], **dict(zip(mids, resolved, strict=True))}
            items.append(_column(code, row, n, chosen, core))
    audit.update(status="verified_structure", instances=len(items))
    return audit, items


def _profile(terms):
    rows = [(family.graph.heavy(t["formula"]), t["role"], Fraction(t["q"]))
            for t in terms if t["graph"] != "[H+]"]
    if not rows or any(not f for f, _, _ in rows):
        return None
    scale = sum(abs(q) for _, _, q in rows)
    sites = sorted({s for _, s, _ in rows})
    if len(sites) > 2:
        return None
    return min(tuple(sorted((f, order.index(s), sign*q/scale) for f, s, q in rows))
               for order in permutations(sites) for sign in (-1, 1))


def _relative_match(lhs, rhs):
    """Accept only reversible, location-local H/Q edits, never net proton movement."""
    def inventory(rows):
        ordinary, protons = [], Counter()
        for t in rows:
            if t["graph"] == "[H+]":
                protons[t["role"]] += Fraction(t["q"])
            else:
                ordinary.append(t)
        return ordinary, protons, sorted({t["role"] for t in rows})

    left, h, sites = inventory(lhs)
    right, j, other = inventory(rhs)
    if not left or len(left) != len(right) or len(sites) != len(other) or len(sites) > 2:
        return
    total = sum(abs(Fraction(t["q"])) for t in left)
    ratio = sum(abs(Fraction(t["q"])) for t in right) / total
    # Several participants may share a heavy formula. Require a bijection,
    # checking the actual graphs for each signed, site-specific slot.
    for order, scale in product(permutations(other), (-ratio, ratio)):
        mapping = dict(zip(sites, order, strict=True))
        choices = []
        for a in left:
            matches = []
            for i, b in enumerate(right):
                if (mapping[a["role"]] == b["role"] and Fraction(a["q"])*scale == Fraction(b["q"])
                        and family.graph.heavy(a["formula"]) == family.graph.heavy(b["formula"])):
                    proof = family.graph.transfer(a["graph"], b["graph"])
                    if proof:
                        matches.append((i, proof))
            choices.append(matches)
        for match in product(*choices):
            if len({i for i, _ in match}) != len(left):
                continue
            local, edits = h.copy(), []
            for a, (i, proof) in zip(left, match, strict=True):
                b = right[i]
                local[a["role"]] += Fraction(a["q"]) * (a["charge"] - b["charge"])
                edits.append(dict(source=a["mid"], target=b["mid"], evidence=proof))
            if all(local[i]*scale == j[k] for i, k in mapping.items()):
                return dict(scale=str(scale), role_mapping=mapping, slots=edits)


def _representatives(db, nodes, items):
    candidates = defaultdict(list)
    keys = {item["chemical_key"] for item in items}
    for item in items:
        candidates[item["partition"], _profile(item["terms"])].append(item)
    repairs = {(r, m): g for r, m, g in db.execute("SELECT * FROM broad_active_repair")}
    counts = Counter(len(t["terms"]) for t in items)
    for rid, part, raw, key in db.execute("""SELECT id, partition, terms, chemical_key
            FROM replay_equation WHERE strict_structure ORDER BY id"""):
        terms = json.loads(raw)
        if (key not in keys and not min(counts)-2 <= len(terms) <= max(counts)+2):
            continue
        other = family.broad._scoped_slots(rid, terms, nodes, repairs)
        matches = candidates.get((part, _profile(other)), ())
        if (key in keys and not matches) or (matches and _key(other) != key):
            raise ValueError("Invalid comparison record: " + rid)
        for item in matches:
            if item["chemical_key"] == key:
                item["represented_by"].append(rid)
                item["proofs"][rid] = dict(mode="same_chemical_key", terms=other)
            elif proof := _relative_match(item["terms"], other):
                item["related_by"].append(rid)
                item["proofs"][rid] = dict(mode="relative_ion", terms=other, alignment=proof)


def review(root, db):
    """Return the complete 70-source audit without creating or modifying tables."""
    root = Path(root)
    with rdBase.BlockLogs():
        originals, groups = _origins(root, db)
        ids = {p["accession"] for row in originals.values() for p in row["participants"]}
        slots = {m: dict(t, spec=series._spec(t)) for m, t in sorted(series._slots(root).items()) if m in ids}
        if set(slots) != {m for m in ids if m.startswith("POLYMER:")}:
            raise ValueError("Missing polymer in the RDF")
        for row in originals.values():
            for p in row["participants"]:
                m = p["accession"]
                if m in slots and any(slots[m].get(k) != p[k] for k in ("name", "formula", "charge")):
                    raise ValueError("Different polymer packet: " + m)
        cids = {t["cid"] for t in slots.values()} | {m for m in ids if m.startswith("CHEBI:")}
        owl, children = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), cids)
        registered = registry._registry(root, cids)
        pools = {}
        for m, slot in slots.items():
            cid = slot["cid"]
            members = list(family._members(cid, (owl, children), {}))
            slot.update(children=len(children.get(cid, ())), strict_children=len(members))
            if slot["spec"] and slot["spec"]["offset"] == -1 and members:
                pool = defaultdict(list)
                for child in members:
                    n, term = _poly_cis(root, slot, child, registered)
                    pool[n].append(term)
                pools[m] = pool
                slot.update(lengths={str(n): [t["mid"] for t in ts] for n, ts in pool.items()}, issues=[])
            else:
                pools[m] = series._bind(root, m, slot, owl, registered, members)
        decisions, items = [], []
        for code, row in originals.items():
            review_row, batch = _assemble(db, code, row, groups[code], slots, pools, (owl, children))
            decisions.append(review_row)
            items.extend(batch)
        if not items or len({t["chemical_key"] for t in items}) != len(items):
            raise ValueError("Empty or ambiguous relative series")
        member.apply(root, [t for t in items if t["partition"] == "transport"])
        nodes = {m: (g, f, z, name) for m, name, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
        family._registry(nodes, items)
        if any(not _relative_match(t["terms"], t["terms"]) for t in items):
            raise ValueError("Non-reflexive site comparison")
        _representatives(db, nodes, items)
    stats = dict(origins=len(decisions), verified=sum(bool(a["instances"]) for a in decisions),
                 instances=len(items), represented=sum(bool(t["represented_by"]) for t in items),
                 related=sum(bool(t["related_by"]) for t in items),
                 neither=sum(not (t["represented_by"] or t["related_by"]) for t in items),
                 categories=dict(Counter(groups.values())), status=dict(Counter(a["status"] for a in decisions)))
    return dict(decisions=decisions, instances=items, slots=slots, stats=stats, sha256=PINS)
