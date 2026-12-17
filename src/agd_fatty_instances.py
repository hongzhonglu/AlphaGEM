"""Specialize single-chain fatty-acid families against documented molecular graphs.

Pair the full hydrocarbon tails, including double-bond positions and geometry.
A structural instance does not establish activity. Keep such equations outside
the native flux table, even if both participating molecules are known.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import json
import re

from rdkit import Chem, rdBase

from .agd_ez_index import _composition
from .agd_formula_graph import pattern
from .agd_formula_join import balance, signature
from .agd_formula_residual import _form
from .agd_formula_trace import _rows, _signed_slots
from .agd_formula_verify import _graph
from .agd_rescue_forms import _instances, _class_guard


_HEADS = {
    "(=O)O": "acid", "(=O)[O-]": "acid", "(=O)OC": "methyl_ester",
    "(=O)OCC": "ethyl_ester", "=O": "aldehyde", "O": "alcohol",
}
_CHAIN = re.compile(r"\*(C+)(.*)")
_RESTRICT = re.compile(r"\baromatic\b|\baryl\b|\bbranched\b|dimethylsulfonio|"
                       r"hydroxy|cycloprop|oxoacyl|hydroperoxy|omega|enoyl|acp\b|"
                       r"peptidyl|carrier protein|phosphopantetheine|protein\b|elongation")
_ACYL = re.compile(r"acyl|ceramide|retinyl ester|lyso(?:lecithin|phosphatidyl)|"
                   r"cholesterol ester|phosphocholine|phosphoethanolamine")


def _head(row):
    """Identify an acyl end only. Do not generalize across arbitrary R groups."""
    match = _CHAIN.fullmatch(row["smiles"])
    if not match or "*" in match[2]:
        return None
    end = match[2]
    kind = _HEADS.get(end)
    if end.startswith("(=O)SCCNC(=O)CCNC(=O)") and end.count("P") == 3:
        kind = "acyl_coa"
    if not kind and end.startswith(("(=O)O", "(=O)N", "(=O)S")):
        if _ACYL.search(_text(row["source_name"])):
            kind = "other_acyl"
    if not kind:
        return None
    return kind, len(match[1]), "*C" + end


def _text(label):
    return re.sub(r"[-_ ]+", " ", re.sub("<[^>]+>", "", label).casefold())


def _compatible(name, carbon, positions):
    """Operational chain bands; explicit template carbons must still match."""
    name = _text(name)
    if _RESTRICT.search(name):
        return False
    if carbon < 4:
        return False
    if "ultra long chain" in name:
        if carbon < 28:
            return False
    elif "very long chain" in name:
        if carbon < 22:
            return False
    elif "long chain" in name and not 13 <= carbon <= 21:
        return False
    if "medium chain" in name and not 7 <= carbon <= 12:
        return False
    if "short chain" in name and carbon > 6:
        return False
    if "higher fatty acid" in name and carbon < 13:
        return False
    if "butyryl" in name and (carbon != 4 or positions):
        return False
    if "unsaturated" in name and not positions:
        return False
    if "234 saturated" in name or "2,3,4 saturated" in name:
        if any(i <= 4 for i in positions):
            return False
    elif ("saturated" in name and "unsaturated" not in name or "alkanate" in name) and positions:
        return False
    if any(int(n) != carbon for n in re.findall(r"\bc(\d+) coa\b", name)):
        return False
    return True


def _id(prefix, obj):
    return prefix + sha256(json.dumps(obj, separators=(",", ":")).encode()).hexdigest()[:24]


def _check_inventory(row):
    g = row["smiles"]
    raw = json.dumps({"representative_legacy_id": "w", "source_members": {
        "w": {"cross_references": {"smiles": g}}}})
    checked = _graph(row["formula"], int(row["charge"]), raw)
    if not checked or checked[0] != g:
        raise ValueError("Inconsistent external structure: " + row["accession"])
    tail = Chem.MolFromSmiles(row["tail"])
    if not tail or Chem.MolToSmiles(tail) != row["tail"]:
        raise ValueError("Noncanonical fatty tail")
    atoms = list(tail.GetAtoms())
    if (len(atoms) != int(row["carbons"]) or row["tail"].count("*") != 1
            or any(a.IsInRing() or a.GetDegree() > 2 or a.GetAtomicNum() not in (0, 6)
                   or a.GetFormalCharge() or a.GetIsotope() for a in atoms)):
        raise ValueError("Unverified non-linear tail")
    # Derive locants again, counting the attachment dummy as the head carbon.
    start, = (a for a in atoms if not a.GetAtomicNum())
    if start.GetDegree() != 1:
        raise ValueError("Invalid acyl cut")
    distances = Chem.GetDistanceMatrix(tail)[start.GetIdx()]
    positions = []
    for bond in tail.GetBonds():
        if bond.GetBondType() == Chem.BondType.SINGLE:
            continue
        if (bond.GetBondType() != Chem.BondType.DOUBLE
                or (bond.GetStereo() not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)
                    and 2 not in (bond.GetBeginAtom().GetTotalNumHs(), bond.GetEndAtom().GetTotalNumHs()))):
            raise ValueError("Missing alkene geometry")
        positions.append(1 + int(min(distances[bond.GetBeginAtomIdx()], distances[bond.GetEndAtomIdx()])))
    if len(positions) != int(row["double_bonds"]):
        raise ValueError("Double bond count mismatch")
    return tuple(sorted(positions))


def _component(mid, name, g, f, z, evidence):
    return dict(id=mid, name=name, smiles=g, formula=f, charge=int(z), evidence=evidence)


@lru_cache(65536)
def _cut(graph, target, tail):
    for proof in _instances(graph, target):
        if len(proof["sites"]) == 1 and proof["sites"][0][0] == tail:
            return proof
    return None


def _inventory(db, r3, inventory):
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(r3 / "molecules.tsv") if r["status"] == "ok"}
    components = {m: _component(m, n, graphs[m], f, z, []) for m, n, f, z in db.execute(
        "SELECT id,name,formula,charge FROM metabolite ORDER BY id") if m in graphs}
    by_graph = {}
    for m, g in graphs.items():
        by_graph.setdefault(g, m)
    groups, chains, metadata = defaultdict(dict), {}, {}
    for path in ("acids.tsv", "derivatives.tsv"):
        for r in _rows(inventory / path):
            pos = _check_inventory(r)
            g, tail, family = r["smiles"], r["tail"], r["family"]
            mid = r["agd_id"] or _id("FAm_", g)
            if r["agd_id"]:
                if mid not in components or components[mid]["smiles"] != g:
                    raise ValueError("Wrong AGD form: " + mid)
            elif g in by_graph:
                raise ValueError("Missed existing graph")
            mol = _component(mid, r["name"], g, r["formula"], r["charge"], json.loads(r["evidence"]))
            components[mid] = mol
            metadata[mid] = (family, tail, r["label"])
            # Retain both named forms, but prefer the pre-existing AGD form,
            # then the carboxylate. Do not count them twice in an equation.
            key = (not bool(r["agd_id"]), int(r["charge"]), g)
            if tail not in groups[family] or key < groups[family][tail][0]:
                groups[family][tail] = key, mid
            if family == "acid":
                groups[("acid", int(r["charge"]))][tail] = key, mid
                chains[tail] = int(r["carbons"]), pos, r["label"]
    return components, by_graph, groups, chains, metadata


def _native(db, components):
    terms, existing = defaultdict(list), defaultdict(list)
    for p, i, m, k, q in db.execute(
            "SELECT reaction_id,slot,metabolite_id,role,coefficient FROM reaction_term ORDER BY 1,2"):
        terms[p].append((i, m, k, q))
    for p, rows in terms.items():
        if all(m in components for _, m, _, _ in rows):
            key = signature([(components[m]["smiles"], k, Fraction(q)) for _, m, k, q in rows])
            if key:
                existing[key].append(p)
    return terms, existing


def _sources(db):
    return {cid: (g, f, z) for cid, g, f, z in db.execute("""
        SELECT source_id,json_extract(decision,'$.source_smiles'),json_extract(decision,'$.source_formula'),
               json_extract(decision,'$.source_charge') FROM modelseed_compound_intake""")}


def _phosphate_transfer(fixed, compounds):
    """Require a unique terminal phosphate cut restoring the other substrate."""
    pattern = Chem.MolFromSmarts("[O;X2]-P(=O)([O-])[O-]")
    hits = []
    for m, role, q, _ in fixed:
        mol = Chem.MolFromSmiles(compounds[m]["smiles"])
        for site in mol.GetSubstructMatches(pattern):
            cut = Chem.RWMol(mol)
            for index in sorted(site[1:], reverse=True):
                cut.RemoveAtom(index)
            Chem.SanitizeMol(cut)
            restored = Chem.MolToSmiles(cut)
            for other, k, v, _ in fixed:
                c = compounds[other]
                if role != k or v != -q:
                    continue
                status, proof = _form(c["smiles"], restored, c["formula"], c["charge"])
                if status in ("identical", "verified_form"):
                    hits.append(dict(donor=m, restored=restored, opposite=other, form=proof))
    return hits[0] if len(hits) == 1 else None


def _acceptor(head, fixed, compounds):
    """Removing a single acyl group must recover the opposite intact core."""
    prefix = "*C(=O)"
    if not head["head"].startswith(prefix):
        return None
    free = Chem.MolFromSmiles(head["head"][len(prefix):])
    if free is None:
        return None
    graph = Chem.MolToSmiles(free)
    hits = []
    for mid, role, q, _ in fixed:
        if role != head["role"] or q != -Fraction(head["coefficient"]):
            continue
        mol = compounds[mid]
        status, proof = _form(mol["smiles"], graph, mol["formula"], mol["charge"])
        if status in ("identical", "verified_form"):
            hits.append(dict(mid=mid, recovered=graph, form=proof))
    if not hits and graph == "O=P([O-])([O-])O":
        return _phosphate_transfer(fixed, compounds)
    return hits[0] if len(hits) == 1 else None


def _template(record, terms, rows, compounds, source):
    projection = _signed_slots(record, terms)
    if len(projection) != len(terms) or any(len(v) != 1 for v in projection.values()):
        return "ambiguous_source_projection", {}
    if len(rows) != 2 or len({r["slot"] for r in rows}) != 2:
        return "not_two_independent_slots", {}
    if sum(Fraction(r["coefficient"]) for r in rows):
        return "nonconserved_cargo", {}
    slots = {int(r["slot"]): r for r in rows}
    fixed, edits, raw, heads = [], {}, [], []
    for slot, m, k, q in terms:
        (cid, _, coeff), = projection[m, k]
        if Fraction(coeff) != Fraction(q):
            raise ValueError("Changed signed coefficient")
        g, f, z = source[cid]
        if z in ("null", "10000000", None, "") or not _composition(f):
            return "no_source_composition", dict(compound=cid)
        raw.append((f, z, Fraction(q)))
        if slot in slots:
            r = slots[slot]
            if (cid, m, k, Fraction(q)) != (r["compound_id"], r["metabolite_id"],
                                            int(r["role"]), Fraction(r["coefficient"])):
                raise ValueError("Inconsistent generic slot")
            status, graph = pattern(g, f, z)
            if status != "ok" or g != r["smiles"]:
                return "unsupported_source_template", dict(compound=cid, status=status)
            family, length, reduced = _head(r)
            # Normalize an explicitly drawn -CH2- spacer only in the query.
            # Its exact bonds must also be recoverable from the product.
            heads.append(dict(family=family, length=length, name=r["source_name"], cid=cid,
                              graph=graph, head=Chem.MolToSmiles(Chem.MolFromSmiles(reduced)),
                              role=k, coefficient=q, charge=z))
        else:
            if m not in compounds:
                return "unresolved_fixed_molecule", dict(compound=cid)
            kind, proof = _form(g, compounds[m]["smiles"], f, z)
            if kind not in ("identical", "verified_form"):
                return "unverified_fixed_identity", dict(compound=cid, issue=kind)
            if proof:
                edits[cid] = proof
            fixed.append((m, k, Fraction(q), Fraction(compounds[m]["charge"]) - Fraction(z)))
    if len(heads) != 2:
        raise ValueError("Missing fatty head")
    if heads[0]["family"] == heads[1]["family"] and (
            heads[0]["cid"] != heads[1]["cid"] or heads[0]["role"] == heads[1]["role"]):
        return "not_same_chain_conversion", {}
    # A different R cut boundary accounts for exactly n methylenes, not
    # a change of hydrogenation, proton balance or biochemical chain length.
    shift = sum((h["length"] - 1) * Fraction(h["coefficient"]) for h in heads)
    if residual := balance(raw + [("CH2", 0, -shift)]):
        return "unexplained_source_difference", dict(remaining=residual)
    acceptors = {}
    for h in heads:
        if h["family"] in {"other_acyl", "methyl_ester", "ethyl_ester"}:
            recovered = _acceptor(h, fixed, compounds)
            if not recovered:
                return "no_intact_acceptor", dict(compound=h["cid"])
            acceptors[h["cid"]] = recovered
    return "", dict(fixed=fixed, fixed_edits=edits, heads=heads, methylene_shift=str(shift),
                    acceptors=acceptors)


def _context(root, originals):
    from .agd_rescue_authority import _aliases
    from .agd_source_resolution import _AUDIT_FILE, _audit_index

    raw = root / "var/reaction-integration/modelseed-2026/raw"
    refs = _aliases(raw, json.loads((raw / "snapshot.json").read_text()), "Reaction", "Rhea")
    ledger = root / _AUDIT_FILE
    info = ledger.stat()
    index = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    return {p: {index[k]["master_id"]: index[k]["equation"] for k in refs.get(o["source_id"], ())
                if k in index and index[k]["rhea_status"] == "Approved"} for p, o in originals.items()}


def _complex(r3, templates, by_graph, chains):
    # Only an exact existing graph and cut can supply a complex ester or amide.
    other = {h["graph"] for s in templates.values() for h in s["heads"]
             if h["family"] == "other_acyl" and h["length"] == 1}
    matches = defaultdict(dict)
    for row in _rows(r3 / "cuts.tsv"):
        graph = row["pattern"]
        if graph not in other:
            continue
        sites = json.loads(row["fragments"])
        if len(sites) != 1 or sites[0][0] not in chains:
            continue
        tail, target = sites[0][0], row["smiles"]
        if target not in by_graph:
            raise ValueError("Unknown cut target")
        item = matches[graph]
        if tail in item and item[tail][1] != by_graph[target]:
            item[tail] = None, None
        else:
            item[tail] = None, by_graph[target]
    return matches


def _assemble(template, mids, tail, compounds, proton):
    pairs = list(template["fixed"])
    cuts = []
    for h, mid in zip(template["heads"], mids, strict=True):
        mol = compounds[mid]
        if re.search(r"\bracem(?:ic|ate)\b|\bmixture\b", mol["name"], re.I):
            return "mixed_form", None
        proof = _cut(h["head"], mol["smiles"], tail)
        if not proof:
            return "unverified_head", None
        if h["length"] != 1 and not _instances(h["graph"], mol["smiles"]):
            return "explicit_spacer_mismatch", None
        if h["family"] == "other_acyl" and _class_guard(h["name"], mol["smiles"], proof["sites"]):
            return "class_conflict", None
        delta = Fraction(mol["charge"]) - Fraction(h["charge"])
        if delta != sum(edit[-1] for edit in proof.get("proton_edits", ())):
            return "unexplained_charge", None
        pairs.append((mid, h["role"], Fraction(h["coefficient"]), delta))
        cuts.append(dict(source=h["cid"], target=mid, original=h["graph"], **proof))
    # Re-project documented per-atom protonations on their original side.
    changes = Counter()
    net = {}
    for mid, k, q, delta in pairs:
        if (mid, k) in net:
            return "collapsed_molecule", None
        changes[k] -= q * delta
        net[mid, k] = q
    if len(changes) > 1 and any(changes.values()):
        return "transport_form_change", None
    for k, q in changes.items():
        if q:
            net[proton, k] = net.get((proton, k), 0) + q
    terms = sorted((m, k, q) for (m, k), q in net.items() if q)
    key = signature([(compounds[m]["smiles"], k, q) for m, k, q in terms])
    if not key:
        return "degenerate", None
    if balance([(compounds[m]["formula"], compounds[m]["charge"], q) for m, k, q in terms]):
        return "whole_equation_difference", None
    proof = dict(cuts=cuts, methylene_shift=template["methylene_shift"],
                 fixed_edits=template["fixed_edits"], acceptors=template["acceptors"],
                 local_protons={k: str(v) for k, v in changes.items() if v})
    return "", (key, terms, proof)


def _context_ok(title, heads, context, carbons, positions):
    if not all(_compatible(n, carbons, positions) for n in [title] + [h["name"] for h in heads]):
        return False
    # A cross-reference to a narrower class may veto a substitution; it is
    # never used to infer a reaction or a new enzyme. Reject ambiguous aliases.
    if len(context) > 1:
        return False
    for text in context.values():
        for head in heads:
            for iso, name in re.findall(r"\b([dl]) (\w+)", _text(head["name"])):
                if re.search(r"\b" + ("d" if iso == "l" else "l") + " " + name + r"\b", _text(text)):
                    return False
        if not _compatible(text, carbons, positions):
            return False
        if re.search(r"(?i)(?:palmit|oleoyl|stear|myrist|tetracosen|hexacosen|"
                     r"octadec|hexadec|arachidon|[0-9]+[EZ]\b|[0-9]+:[0-9]+)", text):
            return False
    return True


def _instances_for(p, template, context, groups, chains, other, compounds, proton, existing, titles):
    heads = template["heads"]
    transport = len({h["role"] for h in heads}) > 1
    sets = []
    for h in heads:
        family = h["family"]
        if family == "other_acyl":
            sets.append(other[h["graph"]])
        elif family == "acid" and transport:
            sets.append(groups[("acid", int(Fraction(h["charge"])))])
        else:
            sets.append(groups[family])
    outcomes = Counter()
    matched = []
    for tail in sorted(sets[0].keys() & sets[1].keys() & chains.keys()):
        carbon, positions, label = chains[tail]
        if not _context_ok(titles[p], heads, context, carbon, positions):
            outcomes["chain_or_source_scope"] += 1
            continue
        mids = [s[tail][1] for s in sets]
        if not all(mids):
            outcomes["ambiguous_molecule"] += 1
            continue
        reason, result = _assemble(template, mids, tail, compounds, proton)
        if reason:
            outcomes[reason] += 1
            continue
        key, terms, proof = result
        if len(existing.get(key, [])) > 1:
            outcomes["multiple_agd_columns"] += 1
            continue
        acid = next((m for m, h in zip(mids, heads) if h["family"] == "acid"), groups["acid"][tail][1])
        proof.update(rhea_context=context, chain=label, tail=tail, source_terms=_encode(terms), acid=acid)
        matched.append((tail, key, terms, proof))
    return outcomes, matched


def _encode(terms):
    return [[m, k, str(q)] for m, k, q in terms]


def _dump(data):
    return json.dumps(data, ensure_ascii=False, sort_keys=True, separators=(",", ":"))

_SCHEMA = """
CREATE TABLE fatty_compound(
    id TEXT PRIMARY KEY, name TEXT NOT NULL, smiles TEXT NOT NULL, formula TEXT NOT NULL,
    charge INTEGER NOT NULL, family TEXT, tail TEXT, label TEXT, evidence TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE fatty_decision(
    parent_id TEXT PRIMARY KEY REFERENCES reaction, source_id TEXT NOT NULL,
    outcome TEXT NOT NULL, detail TEXT NOT NULL
) WITHOUT ROWID;
CREATE TABLE fatty_equation(
    id TEXT PRIMARY KEY, native_id TEXT UNIQUE REFERENCES reaction, kind TEXT NOT NULL,
    partition TEXT NOT NULL, terms TEXT NOT NULL,
    CHECK ((native_id IS NULL)=(kind='structural_only'))
) WITHOUT ROWID;
CREATE TABLE fatty_instance(
    parent_id TEXT REFERENCES fatty_decision, equation_id TEXT REFERENCES fatty_equation,
    acid_id TEXT REFERENCES fatty_compound, source_ec TEXT NOT NULL, proof TEXT NOT NULL,
    PRIMARY KEY(parent_id,equation_id)
) WITHOUT ROWID;
CREATE INDEX fatty_by_acid ON fatty_instance(acid_id);
CREATE INDEX fatty_by_equation ON fatty_instance(equation_id);
"""


def build_fatty(db, root, r3, inventory):
    """Write structural equations in a supplement, never as new open fluxes."""
    with rdBase.BlockLogs():
        return _build(db, root, r3, inventory)


def _build(db, root, r3, inventory):
    compounds, by_graph, groups, chains, metadata = _inventory(db, r3, inventory)
    terms, existing = _native(db, compounds)
    originals = {r["reaction_id"]: r for r in _rows(r3 / "trace/missing_reactions.tsv")}
    titles = dict(db.execute("SELECT id,name FROM reaction"))
    contexts = _context(root, originals)
    source = _sources(db)
    proton = by_graph["[H+]"]
    gaps = defaultdict(list)
    for row in _rows(r3 / "resolved_slots.tsv"):
        gaps[row["reaction_id"]].append(row)
    templates, decisions = {}, {}
    for p, o in originals.items():
        rows = gaps[p]
        heads = [_head(r) for r in rows]
        if not any(h and h[0] in ("acid", "acyl_coa") for h in heads):
            continue
        if len(rows) != 2 or not all(heads):
            decisions[p] = ("not_a_paired_single_chain", dict(roles=[r["source_name"] for r in rows]))
            continue
        record = json.loads(db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                       (o["source_id"],)).fetchone()[0])
        reason, detail = _template(record, terms[p], rows, compounds, source)
        if reason:
            decisions[p] = reason, detail
        else:
            templates[p] = detail
    other = _complex(r3, templates, by_graph, chains)
    ids, equations, links = set(metadata), {}, []
    status = dict(db.execute("SELECT reaction_id,decision FROM retention"))
    for p, template in sorted(templates.items()):
        outcomes, matched = _instances_for(p, template, contexts[p], groups, chains, other,
                                          compounds, proton, existing, titles)
        decisions[p] = ("instantiated" if matched else "no_supported_chain",
                        dict(rejected=outcomes, hits=len(matched), rhea=contexts[p]))
        for tail, key, column, proof in matched:
            acid = proof["acid"]
            native = existing[key][0] if key in existing else None
            eid = native or _id("FAr_", _encode(key))
            if native:
                kind = status[native]
                column = [(m, k, Fraction(q)) for _, m, k, q in terms[native]]
            else:
                kind = "structural_only"
            ids.update(m for m, k, q in column)
            ids.update(m for m, k, q in proof["source_terms"])
            if eid in equations and equations[eid][0] != key:
                raise ValueError("Equation ID collision")
            equations.setdefault(eid, (key, (eid, native, kind, originals[p]["partition"], _dump(_encode(column)))))
            links.append((p, eid, acid, originals[p]["ec"], _dump(proof)))
    db.executescript(_SCHEMA)
    db.executemany("INSERT INTO fatty_compound VALUES(?,?,?,?,?,?,?,?,?)", [
        (mid, m["name"], m["smiles"], m["formula"], m["charge"],
         *metadata.get(mid, (None, None, None)), _dump(m["evidence"]))
        for mid in sorted(ids) for m in [compounds[mid]]])
    db.executemany("INSERT INTO fatty_decision VALUES(?,?,?,?)", [
        (p, originals[p]["source_id"], reason, _dump(proof)) for p, (reason, proof) in sorted(decisions.items())])
    db.executemany("INSERT INTO fatty_equation VALUES(?,?,?,?,?)", [item for _, item in equations.values()])
    db.executemany("INSERT INTO fatty_instance VALUES(?,?,?,?,?)", links)
    return dict(parents=len(decisions), outcomes=dict(Counter(r for r, d in decisions.values())),
                links=len(links), distinct_chains=len({metadata[l[2]][1] for l in links}),
                equations=len(equations), by_status=dict(Counter(item[2] for _, item in equations.values())),
                new_compounds=sum(m.startswith("FAm_") for m in ids))
