"""Audit alternative original equations; never promote a generic identifier.

Only publish a separate AGD alternative when the archived KEGG/MetaCyc source
column, its independently stored molecular graphs, the MNX column and one
native AGD column agree. Names, EC and linked_reaction are not identities.
"""
from collections import Counter, defaultdict
from contextlib import closing
import csv
from fractions import Fraction
import json
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase

from .agd_ez_index import _molecule
from .agd_formula_graph import _concrete
from .agd_formula_join import balance, signature
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_sources import _FROZEN
from .agd_formula_trace import _check, _rows, _SEED_MANIFEST, _signed_slots, _snapshot


_R3 = "6a04dddba447c592dd98ffb57b0ed21bd78c5de06e24143f2d712dea5915e25b"
_ALIAS = "modelseed-2026/raw/Biochemistry/Aliases/Unique_ModelSEED_Reaction_Aliases.txt"
_XREF = "rhea-143/raw/mnx45-reac_xref.tsv"
_MNX = "full/reference-snapshots/mnx45-reac_prop.tsv"
_MOLS = "rhea-143/raw/mnx45-chem_prop.tsv"
_SRC = "full/reference-snapshots/modelseed-evidence/Biochemistry/Structures/"
_PINS = {
    _ALIAS: "ca1041025f7ab1212a377c5bd4d348be3c8454b33b7eff3d9fa2ba00c282a936",
    _XREF: "2610e2998f582043a4e9d1a8ce42b7a8f4e2480e54d03ded26a7e83fd401f229",
    _MNX: "8582cc187d03ce127f8e914f8f298282ac9036f1448918117af044ac55b980db",
    _MOLS: _FROZEN[_MOLS],
    _SRC + "MetaCyc/smiles.tsv": "5c9f046626e0657e25ac38ce1f0b427dc6ed36fb1904e8628c09fb7e2483128a",
    _SRC + "KEGG/smiles.tsv": "1de259382886ee8ee457d06957643e41c846d4dde676193c7dad60087ec03076",
}
_NS = {"KEGG": "kegg", "MetaCyc": "metacyc", "BiGG": "bigg",
       "metanetx.reaction": "mnx", "Rhea": "rhea"}
_PREFIX = {"keggR": "kegg", "metacycR": "metacyc", "biggR": "bigg",
           "seedR": "seed", "rh": "rhea"}


def _read(raw, base):
    report = json.loads(_check(base / "summary.json", _R3).read_bytes())
    for name in ("trace/missing_reactions.tsv", "decisions.tsv", "molecules.tsv",
                 "alphagem_master.sqlite"):
        _check(base / name, report["output_sha256"][name])
    for name, digest in _PINS.items():
        _check(raw / name, digest)
    seed = raw / "modelseed-2026/raw"
    frozen = json.loads(_check(seed / "snapshot.json", _SEED_MANIFEST).read_bytes())
    records = _snapshot(seed, frozen, "reaction", ("linked_reaction", "equation", "stoichiometry"))
    compounds = _snapshot(seed, frozen, "compound", ("smiles", "formula", "charge"))
    original = {r["reaction_id"]: r for r in _rows(base / "trace/missing_reactions.tsv")}
    parents = {}
    for row in _rows(base / "decisions.tsv"):
        rid, sid = row["reaction_id"], row["source_id"]
        if rid in original and row["child_count"] == "0":
            rec = original[rid]
            if (rid in parents or rec["source_id"] != sid
                    or records[sid][1:] != (rec["source_equation"], rec["source_stoichiometry"])):
                raise ValueError("Inconsistent original: " + sid)
            parents[rid] = sid
    if len(parents) != 16186:
        raise ValueError("Incomplete R3 backlog")
    return parents, records, compounds


def _edges(db, raw, parents, records):
    sources = {s: r for s, r in db.execute(
        "SELECT source_id,reaction_id FROM source_reaction WHERE source='modelseed'") if r in parents}
    refs = defaultdict(set)
    for row in _rows(raw / _ALIAS, csv.QUOTE_NONE):
        sid = row["ModelSEED ID"]
        if sid in sources and row["Source"] in _NS:
            refs[sid].add((_NS[row["Source"]], row["External ID"]))
    lookup, aliases = defaultdict(set), defaultdict(set)
    for sid, rid in sources.items():
        for link in records[sid][0].split(";"):
            if link and link != "null":
                refs[sid].add(("seed", link))
        aliases[rid].update(refs[sid])
        for ref in refs[sid] | {("seed", sid)}:
            lookup[ref].add(rid)
    mnx, explicit = defaultdict(set), defaultdict(dict)
    for rid, items in aliases.items():
        mnx[rid].update(v for k, v in items if k == "mnx")
    originals = {}
    with (raw / _XREF).open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            key, x, description = line.rstrip("\n").split("\t", 2)
            prefix, _, item = key.partition(":")
            ref = _PREFIX.get(prefix), item
            for rid in lookup.get(ref, ()):
                if x != "EMPTY":
                    mnx[rid].add(x)
                    if prefix == "seedR":
                        aliases[rid].add(("mnx", x))
                if prefix in ("keggR", "metacycR"):
                    explicit[rid][key] = ref in refs[parents[rid]]
                    originals[key] = (x, description.split("||")[-1])
    return aliases, mnx, explicit, originals


def _column(equation):
    """Retain compartment, exact coefficients and orientation in the source."""
    parts = re.split(r" (<=>|=|-->|<--|<\?>) ", equation)
    if len(parts) != 3:
        return []
    left, arrow, right = parts
    result = []
    for sign, side in ((-1, left), (1, right)):
        for term in side.split(" + "):
            match = re.fullmatch(r"(\S+) (\S+)@([^\s@]+)", term)
            if not match:
                return []
            try:
                coefficient = Fraction(match[1])  # Includes exact scientific notation.
            except (ValueError, ZeroDivisionError):
                return []
            if coefficient <= 0:
                return []
            result.append((match[2], match[3], sign * coefficient))
    return result


def _project(equations, data):
    """Classify all originals, not just equations that made it to AGD."""
    graphs, keys, states = {}, {}, {}
    with rdBase.BlockLogs():
        for ref, (_, text) in equations.items():
            column = _column(text)
            if not column:
                states[ref] = "malformed_equation"
                continue
            if any(m not in data or not all(data[m]) or "*" in data[m][0] for m, _, q in column):
                states[ref] = "missing_or_generic_compound"
                continue
            if balance([(*data[m][1:], q) for m, _, q in column]):
                states[ref] = "unbalanced_equation"
                continue
            for m, _, _ in column:
                if m not in graphs:
                    s, f, z = data[m]
                    mol, _ = _molecule(s)
                    graph = Chem.MolToSmiles(mol) if mol else None
                    graphs[m] = (graph if graph and _concrete(graph) == "ok"
                                 and _form(s, graph, f, z)[0] == "identical" else None)
            if any(not graphs[m] for m, _, q in column):
                states[ref] = "unverified_graph"
                continue
            key = signature([(graphs[m], r, q) for m, r, q in column])
            if key is None:
                states[ref] = "degenerate_equation"
                continue
            keys[ref] = key
            states[ref] = "concrete"
    return keys, states, graphs


def _archives(raw, wanted, originals):
    data, equations, mids, pmf = {}, {}, set(), set()
    for folder, prefix in (("MetaCyc", "metacycM:"), ("KEGG", "keggC:")):
        for row in _rows(raw / _SRC / folder / "smiles.tsv", csv.QUOTE_NONE):
            data[prefix + row["external_id"]] = row["smiles"], row["formula"], row["charge"]
    with (raw / _MNX).open() as stream:
        for line in stream:
            rid, _, body = line.partition("\t")
            if rid in wanted:
                equation, ref, *_ = body.split("\t")
                if "MNXM01@" in equation:  # PMF is not a free proton.
                    pmf.add(rid)
                    continue
                equations[rid] = ref, equation
                mids.update(m for m, _, _ in _column(equation))
    with (raw / _MOLS).open() as stream:
        for line in stream:
            mid, _, body = line.partition("\t")
            if mid in mids:
                _, _, formula, charge, _, _, _, smiles = body.rstrip("\n").split("\t")
                data[mid] = smiles, formula, charge
    keys, states, graphs = _project({**equations, **originals}, data)
    states.update(dict.fromkeys(pmf, "pmf_not_free_proton"))
    return equations, keys, states, graphs, data


def _native(db, base):
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(base / "molecules.tsv")
              if r["status"] == "ok"}
    formulas = {m: (f, z) for m, f, z in db.execute("SELECT id,formula,charge FROM metabolite")}
    terms, index, acc, ecs = (defaultdict(list), defaultdict(set), defaultdict(set), defaultdict(set))
    for rid, *term in db.execute(
            "SELECT reaction_id,slot,metabolite_id,role,coefficient FROM reaction_term ORDER BY slot"):
        terms[rid].append(term)
    native = {}
    for rid, lower, upper in db.execute("""
        SELECT id,lower_bound,upper_bound FROM reaction
        WHERE NOT coalesce(json_extract(annotations,'$.annotation_only'),0)
          AND NOT coalesce(json_extract(annotations,'$.generic_derived'),0)"""):
        native[rid] = lower, upper
        if any(m not in graphs for _, m, r, q in terms[rid]):
            continue
        key = signature([(graphs[m], r, Fraction(q)) for _, m, r, q in terms[rid]])
        if key:
            index[key].add(rid)
    for namespace, accession, rid in db.execute(
            "SELECT namespace,accession,reaction_id FROM reaction_accession WHERE namespace!='ec'"):
        if rid in native:
            acc[namespace, accession].add(rid)
    for rid, ec in db.execute("SELECT reaction_id,ec FROM reaction_ec_evidence"):
        if re.fullmatch(r"[1-7](?:\.[1-9]\d*){3}", ec):
            ecs[rid].add(ec)
    return graphs, formulas, terms, index, acc, ecs, native


def _other_form(mid, change, graphs, formulas, archive):
    """An independent archived form must explain both the H and Q difference."""
    formula, charge = formulas[mid]
    answers = {}
    for accession, (smiles, f, z) in archive.items():
        if (not accession.startswith(("metacycM:", "keggC:")) or not smiles or not f
                or not re.fullmatch(r"-?\d+", z) or int(z) - charge != change
                or balance([(f, z, 1), (formula, charge, -1), ("H", 1, -change)])):
            continue
        status, proof = _form(smiles, graphs[mid], f, z)
        if status == "verified_form":
            answers[accession] = proof
    return answers


def _amine_pair(amine, keto):
    """Replace only the alpha ammonium by a carbonyl and recover the keto graph."""
    mol = Chem.MolFromSmiles(amine)
    query = Chem.MolFromSmarts("[NH3+]-[CH]-[C](=O)[O-]")
    for n, c, *_ in mol.GetSubstructMatches(query):
        edited = Chem.RWMol(mol)
        edited.ReplaceAtom(n, Chem.Atom(8))
        center = edited.GetAtomWithIdx(c)
        center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        center.SetNumExplicitHs(0)
        edited.GetBondBetweenAtoms(n, c).SetBondType(Chem.BondType.DOUBLE)
        if not Chem.SanitizeMol(edited, catchErrors=True) and Chem.MolToSmiles(edited) == keto:
            return True
    return False


def _core(raw, parent, child, graphs, formulas, compounds, common, archive):
    """One-to-one fixed forms and a unique, signed replacement of each unknown.

    A single blank is a possible independent alternative only with an explicit
    common EC and a fixed carbon-containing participant. Never use a lone
    water or proton to anchor an assignment. For two unknowns check known
    functional roles and their chemical delta, not just the number of slots.
    """
    if any(role for _, _, role, _ in parent + child):
        return "requires_compartment_evidence", {}
    if len(raw) != len(parent) or any(len(items) != 1 for items in raw.values()):
        return "merged_or_cancelled_slots", {}
    fixed, unknown, changes = {}, {}, {}
    for _, mid, _, q in parent:
        cid = raw[mid, 0][0][0]
        if formulas[mid][0] is None:
            unknown[cid] = Fraction(q)
            continue
        if mid not in graphs or graphs[mid] in fixed:
            return "ambiguous_fixed_graph", {}
        s, f, z = compounds[cid]
        status, proof = _form(s, graphs[mid], f, z)
        if status not in ("identical", "verified_form"):
            return "fixed_identity_conflict", dict(compound=cid, issue=status)
        if proof:
            changes[cid] = proof
        fixed[graphs[mid]] = (mid, Fraction(q))
    if balance([(*formulas[m], Fraction(q)) for _, m, r, q in child]):
        return "unbalanced_target", {}
    target = {graphs[m]: (m, Fraction(q)) for _, m, r, q in child}
    core = {g: v for g, v in fixed.items() if g != "[H+]"}
    if not core or not core.keys() <= target.keys() or not any(
            re.search("C(?![a-z])", formulas[m][0]) for m, _ in core.values()):
        return "fixed_core_mismatch", {}
    scales = {target[g][1] / q for g, (m, q) in core.items()}
    if len(scales) != 1:
        return "signed_scale_mismatch", {}
    scale, = scales
    extra = {m: q for g, (m, q) in target.items() if g != "[H+]" and g not in core}
    if not unknown or len(extra) != len(unknown):
        return "replacement_arity_mismatch", {}
    choices = {cid: [m for m, t in extra.items() if t == scale * q] for cid, q in unknown.items()}
    if any(len(v) != 1 for v in choices.values()) or len({v[0] for v in choices.values()}) != len(extra):
        return "no_unique_signed_slot", {}
    assignment = {cid: v[0] for cid, v in choices.items()}
    proton_delta = target.get("[H+]", (None, 0))[1] - scale * fixed.get("[H+]", (None, 0))[1]
    if len(unknown) == 1:
        cid, = unknown
        if compounds[cid][1] not in ("", "null") or compounds[cid][0] not in ("", "null"):
            return "no_variable_class_proof", {}
        if not common:
            return "unresolved_single_blank", {}
        if proton_delta:
            mid = assignment[cid]
            forms = _other_form(mid, proton_delta / extra[mid], graphs, formulas, archive)
            if not forms:
                return "no_independent_form_for_proton", {}
            changes[cid] = dict(independent_forms=forms)
        kind = "one_blank_same_fixed_slots_and_ec"
    elif set(unknown) == {"cpd22290", "cpd26978"}:  # Acceptor / Donor-H2
        ox, red = assignment["cpd22290"], assignment["cpd26978"]
        delta = balance([(*formulas[red], 1), (*formulas[ox], -1)])
        if (extra[ox] != -extra[red] or delta.keys() - {"H", "charge"}
                or Fraction(delta.get("H", 0)) - Fraction(delta.get("charge", 0)) != 2):
            return "not_two_electron_pair", {}
        kind = "specified_two_electron_pair"
    elif set(unknown) == {"cpd22368", "cpd26928"}:  # Aminated / deaminated donors
        amine, keto = assignment["cpd22368"], assignment["cpd26928"]
        delta = balance([(*formulas[amine], 1), (*formulas[keto], -1)])
        if (extra[amine] != -extra[keto] or delta != {"H": "4", "N": "1", "O": "-1", "charge": "1"}
                or not _amine_pair(graphs[amine], graphs[keto])):
            return "not_paired_amine_and_ketone", {}
        kind = "specified_amine_donor_pair"
    else:
        return "no_variable_class_proof", {}
    return "independent_equation", dict(
        kind=kind, assignments=assignment, fixed={m: str(q) for m, q in fixed.values()},
        signed_scale=str(scale), forms=changes, common_ec=sorted(common),
        target_minus_parent_Hplus=str(proton_delta))


def _verify(rid, ref, original, target, db, parents, native, compounds, archive_graphs, archive):
    graphs, formulas, terms, _, acc, ecs, bounds = native
    namespace, item = ref.split(":", 1)
    low, high = bounds[target]
    if target not in acc[_PREFIX[namespace], item]:
        return "no_native_cross_reference", {}
    if any(r for _, m, r, q in terms[target]):
        return "requires_compartment_evidence", {}
    if not low < high:
        return "target_closed", {}
    _, text = original
    # Both signatures match and the column has one compartment. Recover
    # the actual orientation and magnitude of the archived equation.
    first, _, coefficient = _column(text)[0]
    q, = [Fraction(q) for _, m, _, q in terms[target] if graphs[m] == archive_graphs[first]]
    scale = q / coefficient
    if " --> " in text or " <-- " in text:
        direction = scale if " --> " in text else -scale
        if (direction > 0 and high <= 0) or (direction < 0 and low >= 0):
            return "direction_conflict", {}
    sid = parents[rid]
    record = json.loads(db.execute(
        "SELECT details FROM modelseed_annotation_intake WHERE source_id=? AND reaction_id=?",
        (sid, rid)).fetchone()[0])
    raw = _signed_slots(record, terms[rid])
    reason, proof = _core(raw, terms[rid], terms[target], graphs, formulas, compounds,
                          ecs[rid] & ecs[target], archive)
    if reason == "independent_equation":
        proof["signed_scale_agd_vs_archive"] = str(scale)
    return reason, proof


def _audit(raw, db, base, parents, records, compounds):
    aliases, mnx, explicit, originals = _edges(db, raw, parents, records)
    wanted = set().union(*mnx.values())
    equations, keys, states, archive_graphs, archive = _archives(raw, wanted, originals)
    native = _native(db, base)
    graphs, _, terms, index, acc, _, bounds = native
    decisions, links, checks = [], [], Counter()
    for rid, sid in sorted(parents.items()):
        direct = set().union(*(acc[a] for a in aliases[rid]))
        detail = dict(source_id=sid, aliases=sorted(aliases[rid]), native=sorted(direct),
                      mnx={x: states.get(x, "absent_in_snapshot") for x in sorted(mnx[rid])},
                      originals={})
        hits = defaultdict(list)
        for ref, representative in sorted(explicit[rid].items()):
            x, text = originals[ref]
            children = sorted(index.get(keys.get(ref), ()))
            evidence = dict(mnx=x, column=states[ref], native=children)
            if ref not in keys:
                reason = states[ref]
            elif not representative:
                reason = "nonrepresentative_alias"
            elif not children:
                reason = "no_identical_native_column"
            elif len(children) > 1:
                reason = "ambiguous_native_column"
            elif keys[ref] != keys.get(x):
                reason = "mnx_not_confirmed"
            else:
                target, = children
                reason, proof = _verify(rid, ref, originals[ref], target, db, parents,
                                        native, compounds, archive_graphs, archive)
                if reason == "independent_equation":
                    # The MNX preferred citation can be the very same source
                    # line; even different preferred IDs are not two assays.
                    proof.update(source_id=sid, original=ref, original_column=text,
                                 mnx=x, mnx_reference=equations[x][0], mnx_column=equations[x][1],
                                 same_upstream_crosscheck=equations[x][0] == ref)
                    hits[target].append(proof)
                elif proof:
                    evidence.update(proof)
            evidence["decision"] = reason
            detail["originals"][ref] = evidence
            checks[reason] += 1
        for target, proof in sorted(hits.items()):
            links.append(dict(parent_id=rid, child_id=target, basis="independent_archive_alternative",
                              proof=json.dumps(dict(witnesses=proof), sort_keys=True)))
        if hits:
            reason = "independent_equation"
        elif detail["originals"]:
            reasons = {r["decision"] for r in detail["originals"].values()}
            reason = next(iter(reasons)) if len(reasons) == 1 else "multiple_rejections"
        else:
            reason = "no_kegg_or_metacyc_original" if aliases[rid] else "no_cross_reference"
        decisions.append(dict(parent_id=rid, reason=reason, detail=json.dumps(detail, sort_keys=True)))

    def counts(group):
        return dict(columns=len(group), reasons=dict(Counter(states[r] for r in group)),
                    with_native=sum(bool(index.get(keys.get(r))) for r in group))

    summary = dict(
        parents=len(parents), reasons=dict(Counter(r["reason"] for r in decisions)),
        links=len(links), unique_native=len({r["child_id"] for r in links}),
        linked_reaction=sum(any(ns == "seed" for ns, a in refs) for refs in aliases.values()),
        linked_native=sum(any(ns == "seed" and acc[ns, a] for ns, a in refs)
                          for refs in aliases.values()),
        with_xref=sum(bool(v) for v in aliases.values()),
        with_native=sum(any(acc[a] for a in refs) for refs in aliases.values()),
        with_structured_native=sum(any(bounds[c][0] < bounds[c][1] and all(
            m in graphs for _, m, _, _ in terms[c]) for a in refs for c in acc[a])
            for refs in aliases.values()),
        mnx_ids=len(wanted), mnx_not_in_snapshot=len(wanted - states.keys()),
        mnx_pmf=sum(states.get(x) == "pmf_not_free_proton" for x in wanted),
        mnx=counts(equations), originals=counts(originals),
        same_upstream_crosschecks=sum(
            w["same_upstream_crosscheck"] for link in links
            for w in json.loads(link["proof"])["witnesses"]),
        decisions_by_source=dict(checks), pins=dict(_PINS, modelseed=_SEED_MANIFEST, r3=_R3))
    return decisions, links, summary


def audit_equations(root: Path, base: Path, out: Path) -> dict:
    raw = root / "var/reaction-integration"
    parents, records, compounds = _read(raw, base)
    with closing(sqlite3.connect((base / "alphagem_master.sqlite").as_uri() + "?mode=ro", uri=True)) as db:
        decisions, links, summary = _audit(raw, db, base, parents, records, compounds)
    out.mkdir(parents=True, exist_ok=False)
    _export(out / "decisions.tsv", ("parent_id", "reason", "detail"), decisions)
    _export(out / "links.tsv", ("parent_id", "child_id", "basis", "proof"), links)
    return summary
