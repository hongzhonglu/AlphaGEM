"""Read-only, whole-graph review of Rhea two-slot polymer equations.

Identify actual ChEBI members before evaluating a shared repeat count. A
drawing of the parent is only a check on those members, never a licence
to invent a member, claim specific activity, or transfer ECs or flux.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import html
from itertools import product
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_direct_scope as direct
from . import agd_paired_family as family
from . import agd_variant_sources as registry
from .agd_ez_index import _composition


def _slots(root):
    """Read the polymer index and underlying class, not implied name suffixes."""
    result = {}
    with gzip.open(direct._check(root / direct._RDF_FILE, direct._RDF_SHA), "rt") as stream:
        for line in stream:
            m = re.search(r"<rh:accession>(POLYMER:\d+)</rh:accession>", line)
            if not m:
                continue
            lines = []
            for line in stream:
                if line.startswith("</rdf:Description>"):
                    break
                lines.append(line)
            text = "".join(lines)
            ids = re.findall(r'<rh:underlyingChebi rdf:resource="[^"]+/CHEBI_(\d+)"/>', text)
            if m[1] in result or len(ids) != 1:
                raise ValueError("Ambiguous Rhea polymer: " + m[1])
            fields = dict(cid="CHEBI:" + ids[0])
            for k in ("name", "formula", "charge", "polymerizationIndex"):
                values = re.findall(f"<rh:{k}>(.+?)</rh:{k}>", text)
                if len(values) == 1:
                    fields[k] = html.unescape(values[0])
            result[m[1]] = fields
    return result


def _spec(slot):
    ix = slot.get("polymerizationIndex", "")
    key = re.fullmatch(r"n([+-]\d+)?", ix)
    label = rf"<i><sub>{re.escape(ix)}</sub></i>"
    f = re.fullmatch(r"([A-Za-z0-9]+)\(([A-Za-z0-9]+)\)" + label, slot.get("formula", ""))
    q = re.fullmatch(r"\((-?\d+)\)\((-?\d+)\)" + label, slot.get("charge", ""))
    if not key or not f or not q:
        return None
    if any(not _composition(s) or {'R', 'X'} & _composition(s).keys() for s in f.groups()):
        return None
    return dict(base=f[1], unit=f[2], offset=int(key[1] or 0), charge=int(q[1]), delta=int(q[2]))


def _length(spec, child):
    """Use the full composition and charge; carbon count alone is not a witness."""
    if not spec:
        return None
    base, unit = _composition(spec["base"]), _composition(spec["unit"])
    actual = _composition(child["formula"])
    if not actual:
        return None
    anchor = max(unit)
    size, rest = divmod(actual[anchor] - base[anchor], unit[anchor])
    n = size - spec["offset"]
    if n < 1 or size < 1 or rest or spec["charge"] + spec["delta"] * size != child["charge"]:
        return None
    if base + Counter({k: size * v for k, v in unit.items()}) == actual:
        return n
    return None


@lru_cache(None)
def _prenyl_head(graph, n):
    """Remove exactly the all-trans tail after the anchor carbon, keeping the cut marked."""
    if n < 1:
        return None
    end = "C=C(C)C"
    tail = "*" + (end if n == 1 else "/C=C(\\C)C" + "C/C=C(\\C)C" * (n - 2) + "C" + end)
    tail = Chem.MolToSmiles(Chem.MolFromSmiles(tail))
    mol = Chem.MolFromSmiles(graph)
    heads = []
    for i, j, _ in mol.GetSubstructMatches(Chem.MolFromSmarts("[C;!R;H2,H1]-[CH;!R]=[C;!R]")):
        bond = mol.GetBondBetweenAtoms(i, j).GetIdx()
        cut = Chem.FragmentOnBonds(mol, [bond], dummyLabels=[(0, 0)])
        fragments = Chem.MolToSmiles(cut).split(".")
        if len(fragments) == 2 and tail in fragments:
            fragments.remove(tail)
            heads.append(fragments[0])
    return heads[0] if len(heads) == 1 else None


def _reproduce(graph, child, n, unit):
    """Match both termini to their own one-unit drawings under the same expansion."""
    if unit == "CH2":
        if direct._expand(graph, "CH2", n) == child and direct._expand(graph, "CH2", 1) == graph:
            return "unique_linear_expansion"
    if unit == "C5H8":
        head = _prenyl_head(graph, 1)
        if head and head == _prenyl_head(child, n):
            return head
    return None


def _neutral(term):
    """Only for comparing quinone cores. The source equation keeps its own charge."""
    if term["charge"] == 0:
        return term
    if term["charge"] != -1:
        return None
    mol = Chem.MolFromSmiles(term["graph"])
    sites = mol.GetSubstructMatches(Chem.MolFromSmarts("[O-;D1]-[C;R]"))
    if len(sites) != 1:
        return None
    atom = mol.GetAtomWithIdx(sites[0][0])
    atom.SetFormalCharge(0)
    atom.SetNumExplicitHs(1)
    if Chem.SanitizeMol(mol, catchErrors=True):
        return None
    return dict(term, graph=Chem.MolToSmiles(mol), charge=0, formula=CalcMolFormula(mol))


def _core(a, b):
    """Require a reversible exact local edit for the H2 redox pairs, fused rings included."""
    x, y = _neutral(a), _neutral(b)
    if x and y:
        x, y = sorted((x, y), key=lambda r: _composition(r["formula"])["H"], reverse=True)
        if _composition(x["formula"]) == _composition(y["formula"]) + Counter(H=2):
            left, right = family._REDOX["*c1c(*)c(O)c(*)c(*)c1O", "*C1=C(*)C(=O)C(*)=C(*)C1=O"]
            fused = right.replace("[C:7]=[C:8]", "[c:7]:[c:8]")
            for tag, rule in (("quinone", right), ("fused_quinone", fused)):
                if family._paired(x, y, (left, rule)):
                    return tag
            return None
    return "paired_class_members"


# Release 258 fixes an older class composition. Bind any superseding assertion
# to the released class, its drawing, and the child's membership.
_RELEASED = {
    "CHEBI:231825": ("c481050c5292790fbc1d14993b74de74ee67ee7e78b698e125dd3dbb384e9757",
                     "d9f9dc5089c6ba599294fe4faeb238fe74732d9b212b3de957c93af306d24900")
}


def _released(root, cid, sid, formula, z, raw, child):
    if cid not in _RELEASED:
        return None
    sha, receipt_sha = _RELEASED[cid]
    number = cid.split(":")[1]
    url = f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/{number}/"
    path = root / "outputs/agd-structural-series-20261221/repeat" / (number + ".json")
    receipt = json.loads(direct._check(Path(str(path) + ".receipt.json"), receipt_sha).read_bytes())
    entry = json.loads(direct._check(path, sha).read_bytes())
    data, structure = entry["chemical_data"], entry["default_structure"]
    children = {f"CHEBI:{r['init_id']}" for r in entry["ontology_relations"]["incoming_relations"]
                if r["relation_type"] == "is a" and str(r["final_id"]) == number}
    mol = Chem.MolFromSmiles(raw)
    if (receipt["url"] != url or receipt["final"] != url or receipt["status"] != 200 or receipt["sha256"] != sha
            or not entry["is_released"] or entry["chebi_accession"] != cid or str(entry["id"]) != number
            or str(structure["id"]) != sid or structure["smiles"] != raw or child not in children
            or data["formula"] != formula or data["charge"] != z
            or structure["standard_inchi"] != Chem.MolToInchi(mol)
            or structure["standard_inchi_key"] != Chem.MolToInchiKey(mol)):
        raise ValueError("Wrong ChEBI class release: " + cid)
    return dict(sha256=sha, receipt_sha256=receipt_sha, url=url, child=child)


def _witness(root, m, slot, owl, registered, child, n):
    spec = slot["spec"]
    if not spec or spec["offset"] or spec["delta"] or spec["unit"] not in {"CH2", "C5H8"}:
        return None, "unsupported_repeat_specification"
    cid = slot["cid"]
    if len(registered.get(cid, [])) != 1:
        return None, "no_unique_parent_drawing"
    raw, formula, charge, sid, status = registered[cid][0]
    unit, base, z = spec["unit"], spec["base"], spec["charge"]
    if formula != f"({unit})n.{base}" or int(charge) != z:
        return None, "rhea_registry_disagreement"
    graph = direct._strict(raw, base + unit, z)
    if not graph:
        return None, "invalid_one_unit_drawing"
    old = owl[cid].get("generalized_empirical_formula")
    exact = (old in (formula, f"({unit})n{base}", f"{base}({unit})n")
             and int(owl[cid]["charge"]) == z)
    record = dict(parent=cid, sid=sid, registry_status=status, formula=formula, charge=z, graph=graph,
                  owl_formula=old, owl_agrees=exact, rhea_sha256=direct._RDF_SHA,
                  registry_pins={k: v for k, v in registry.PINS.items()
                                 if k.startswith(registry._PATH) and Path(k).name.split(".")[0]
                                 in {"status", "chemical_data", "structure_registry"}})
    if not exact or status not in {"CHECKED", "OK"}:
        release = _released(root, cid, sid, formula, z, raw, child["mid"])
        if not release:
            return None, "no_superseding_class_record"
        record["released"] = release
    marker = _reproduce(graph, child["graph"], n, unit)
    if not marker:
        return None, "child_does_not_reproduce"
    record.update(unit=unit, marker=marker)
    return dict(child, evidence=dict(child["evidence"], polymer=m, n=n, authority=record)), ""


def _bind(root, molecule, slot, owl, registered, members):
    result = defaultdict(list)
    issues = []
    for child in members:
        n = _length(slot["spec"], child)
        if not n:
            issues.append(dict(member=child["mid"], reason="no_positive_length_or_form_mismatch"))
            continue
        term, reason = _witness(root, molecule, slot, owl, registered, child, n)
        if term:
            result[n].append(term)
        else:
            issues.append(dict(member=child["mid"], n=n, reason=reason))
    slot.update(issues=issues, strict_children=len(members),
                lengths={str(k): sorted(t["mid"] for t in values) for k, values in sorted(result.items())})
    return result


def _assemble(db, code, rec, ontology, by_graph, pools, slots):
    polymers, other = [], []
    for p in rec["participants"]:
        mid = p["accession"]
        if not mid.startswith("POLYMER:"):
            other.append(p)
            continue
        if any(slots[mid].get(k) != p[k] for k in ("name", "formula", "charge")):
            raise ValueError("Polymer/HQ receipt conflict: " + mid)
        polymers.append(mid)
    row = dict(accession=code, equation=rec["equation"], original_terms=rec["participants"],
               polymers=polymers, issues=[], instances=0, hypotheses=0, lengths=[], status="not_instantiated")

    def fail(reason):
        row["issues"].append(dict(reason=reason))
        return row, []

    if any(p.get("location") for p in rec["participants"]):
        return fail("requires_topology")
    a, b = polymers
    if (a == b or sum(Fraction(p["signed_coefficient"]) for p in rec["participants"]
                     if p["accession"] in polymers)):
        return fail("unpaired_stoichiometry")
    row["lengths"] = sorted(pools[a].keys() & pools[b].keys())
    if not row["lengths"]:
        return fail("no_joint_witness_length")
    x, y = slots[a]["spec"], slots[b]["spec"]
    if x["unit"] != y["unit"]:
        return fail("unrelated_repeats")
    combos, issues = family._fixed(db, other, ontology, by_graph)
    if issues:
        row["issues"].extend(issues)
        return row, []
    unit = x["unit"]
    basis = "prenyl_series" if unit == "C5H8" else "methylene_series"
    instances = []
    for n in row["lengths"]:
        for first, last in product(pools[a][n], pools[b][n]):
            core = _core(first, last)
            if not core:
                row["issues"].append(dict(reason="unsupported_core_edit", n=n,
                                          members=[first["mid"], last["mid"]]))
                continue
            for mode, fixed in combos:
                chosen = {**fixed, a: first, b: last}
                # A failed complete column aborts the build rather than bypassing a chemistry gate.
                item = family._column(code, rec, n, chosen, basis, {}, {})
                item["pair_proof"] = dict(n=n, unit=unit, core=core, other=mode,
                                          members=[first["mid"], last["mid"]],
                                          specific_activity_inferred=False, flux_transfer=False)
                instances.append(item)
    if len({r["chemical_key"] for r in instances}) != len(instances):
        raise ValueError("Repeated structure within source: " + code)
    if instances:
        row.update(status="verified_structure", instances=len(instances))
    return row, instances


def _review(root, db):
    origins, excluded = {}, []
    known = {k for k, in db.execute("SELECT accession FROM paired_source")}
    for k, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND packet LIKE '%POLYMER:%' ORDER BY accession"""):
        packet = json.loads(raw)
        n = sum(m.startswith("POLYMER:") for m, _, _ in packet["terms"])
        reason = "R25_assessed" if k in known else (packet["issue"] or ("other_slot_count" if n != 2 else ""))
        if reason:
            excluded.append(dict(accession=k, reason=reason))
        else:
            origins[k] = packet
    if (len(origins), len(excluded), len(known)) != (243, 85, 19):
        raise ValueError("Unexpected Rhea 143 repeat census")
    originals, _ = direct._originals(root, db, set(origins))
    for k, packet in origins.items():
        if packet["replacements"] or family._rhea_record(originals[k], packet["raw_refs"]) != packet:
            raise ValueError("Changed Rhea packet: " + k)
    ids = {m for r in origins.values() for m, _, _ in r["terms"]}
    slots = {m: slot for m, slot in _slots(root).items() if m in ids}
    if slots.keys() != {m for m in ids if m.startswith("POLYMER:")}:
        raise ValueError("Missing Rhea polymer slot")
    parents = {slot["cid"] for slot in slots.values()}
    ontology = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), (ids - slots.keys()) | parents)
    owl, children = ontology
    registered = registry._registry(root, parents)
    nodes = {m: (g, f, z, name) for m, name, f, z, g in db.execute("SELECT * FROM acid_active_compound")}
    by_graph = defaultdict(list)
    for m, (g, f, z, name) in sorted(nodes.items()):
        if g:
            by_graph[g].append((m, f, z, name))
    pools = {}
    for m, slot in sorted(slots.items()):
        cid = slot["cid"]
        slot.update(spec=_spec(slot), children=len(children.get(cid, ())))
        members = list(family._members(cid, ontology, by_graph))
        pools[m] = _bind(root, m, slot, owl, registered, members)
    decisions, instances = [], []
    for code, packet in origins.items():
        row, items = _assemble(db, code, originals[code], ontology, by_graph, pools, slots)
        if packet["transport"] and items:
            raise ValueError("Transport leak: " + code)
        decisions.append(row)
        instances.extend(items)
    family._registry(nodes, instances)
    family._representatives(db, nodes, instances)
    stats = dict(origins=len(origins), verified=sum(bool(d["instances"]) for d in decisions),
                 instances=len(instances), represented=sum(bool(x["represented_by"]) for x in instances),
                 related=sum(bool(x["related_by"]) for x in instances),
                 neither=sum(not (x["related_by"] or x["represented_by"]) for x in instances),
                 basis=dict(Counter(x["basis"] for x in instances)),
                 core=dict(Counter(x["pair_proof"]["core"] for x in instances)),
                 issues=dict(Counter(i["reason"] for d in decisions for i in d["issues"])),
                 excluded=dict(Counter(x["reason"] for x in excluded)))
    return dict(instances=instances, decisions=decisions, slots=slots, excluded=excluded, hypotheses=[], stats=stats)


def review(root, db):
    """R25 + fixed Rhea/ChEBI archives in, a JSON-compatible audit packet out."""
    with rdBase.BlockLogs():
        return _review(Path(root), db)
