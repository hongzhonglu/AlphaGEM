"""R19: reuse strict columns supported by a second publisher.

This is a chemical family link, not evidence of transporter specificity,
physiological direction, EC transfer, or permission to open a column.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked
from .agd_fatty_inventory import _chain
from .agd_finite_family import _coupled, _registered, _signed
from .agd_formula_graph import _query, pattern
from .agd_formula_join import balance
from .agd_formula_trace import _check, _SEED_MANIFEST, _snapshot
from .agd_position_rules import assess
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_replay_forms import _screen
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_variant_wildcards import _source


_TABLES = (
    """CREATE TABLE cross_parent(parent TEXT PRIMARY KEY REFERENCES finite_wildcard,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE cross_family(parent TEXT REFERENCES finite_wildcard,child TEXT REFERENCES annotation_equation,
        decision TEXT NOT NULL, substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,child),CHECK(parent<>child)) WITHOUT ROWID""",
)
_SOURCES = {"seedR": "ModelSEED", "biggR": "BiGG", "vmhR": "VMH", "metacycR": "MetaCyc", "keggR": "KEGG"}
_DIRECT = "missing_or_ambiguous_original"
_MNX = "no_primary_rhea_origin"
_COA = "*C(=O)SCCNC(=O)CCNC(=O)[C@H](O)C(C)(C)COP(=O)([O-])OP(=O)([O-])OC[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1OP(=O)([O-])[O-]"
_CARNITINE = "*C(=O)O[C@H](CC(=O)[O-])C[N+](C)(C)C"
_ACID = "*C(=O)[O-]"
# Classify whole molecules, not every object that happens to have an ester
# or carboxyl group. A class with no positive rule stays unresolved.
_CLASSES = {
    "acyl-coa": (_COA, 2, None),
    "o-acyl-l-carnitines": (_CARNITINE, 2, None),
    "o-long-chain-acyl-l-carnitines": (_CARNITINE, 13, 22),
    "long-chain-fatty-acids": (_ACID, 13, 22),
    "acids": ("*C(=O)O", 2, None),
    "a short-chain fatty alcohol": ("*CO", 1, 6),
    "2-acyl-gpe": ("*C(=O)O[C@H](CO)COP(=O)([O-])OCC[NH3+]", 2, None),
    "acetic ester": ("*OC(C)=O", 1, None),
    "alkanesulfonate": ("*S(=O)(=O)[O-]", 1, None),
}


def _category(name, graph, fragment, charge):
    """A narrow positive witness: count the complete chain from C1.

    A source wildcard may already have a long chain between R and the
    carbonyl. Counting just the R fragment would misclassify C26 as C14.
    """
    mol = Chem.MolFromSmiles(graph)
    label = name.casefold()
    if label not in _CLASSES:
        return "unverified_category", {}
    if Chem.GetFormalCharge(mol) != charge:
        return "member_charge_conflict", {}
    head, low, high = _CLASSES[label]
    if label in {"acetic ester", "alkanesulfonate"}:
        # The core of a sulfonate may include explicit methylene groups.
        # Require a saturated alkyl substituent with no heteroatoms or rings.
        tail = Chem.MolFromSmiles(fragment)
        carbons = sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
        alkyl = (tail.GetNumAtoms() >= 2 and not tail.GetRingInfo().NumRings()
                 and all(a.GetAtomicNum() in (0, 6) and not a.GetFormalCharge() for a in tail.GetAtoms())
                 and all(b.GetBondType() == Chem.BondType.SINGLE for b in tail.GetBonds()))
        if not alkyl or not mol.HasSubstructMatch(_query(head)[0], useChirality=True):
            return "not_simple_alkyl_member", {}
        return "", dict(family=name, carbons=carbons, alkyl_carbons=carbons - (2 if label == "acetic ester" else 0))
    shape = _chain(mol, {head: name})
    if not shape:
        return "no_complete_linear_chain", {}
    if shape["carbons"] < low or high and shape["carbons"] > high:
        return "chain_length_conflict", shape
    return "", shape


def _seed(root):
    raw = Path(root) / "var/reaction-integration/modelseed-2026/raw"
    manifest = json.loads(_check(raw / "snapshot.json", _SEED_MANIFEST).read_bytes())
    return (_snapshot(raw, manifest, "reaction", ("equation", "status", "is_obsolete")),
            _snapshot(raw, manifest, "compound", ("name", "formula", "charge", "smiles", "is_obsolete")))


def _parent_original(db, ref, expected, snapshot):
    ns, code = ref
    item = db.execute("SELECT packet FROM annotation_source WHERE source=? AND accession=?", ref).fetchone()
    if not item:
        return "missing_parent_packet", {}
    packet = json.loads(item[0])
    info = dict(packet=packet, molecules={})
    if (packet["source"], packet["id"]) != ref:
        raise ValueError("Parent original identity changed: " + code)
    if packet.get("projection") or packet.get("selected") == "xref":
        return "projection", info
    if ns == "BiGG" and not packet.get("xml_confirmed"):
        return "no_xml", info
    err, terms = _typed_terms(packet)
    if err or _scope(packet):
        return "invalid_source", info
    if ns in {"ModelSEED", "MetaCyc"} and _parse(packet["equation"], "history") != (packet["terms"], ""):
        return "source_text_mismatch", info
    if ns == "ModelSEED" and snapshot[0].get(code) != (packet["equation"], "OK", "0"):
        return "not_current_source", info
    graphs, column = {}, []
    for mid, role, q in terms:
        raw, graph, issue = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
            WHERE source=? AND accession=?""", (ns, mid)).fetchone()
        obj = info["molecules"][mid] = json.loads(raw)
        if (obj["source"], obj["id"]) != (ns, mid) or obj.get("obsolete"):
            return "source_identity_conflict", info
        f, z, smi = obj.get("formula"), obj.get("charge"), obj.get("smiles")
        if not f or z is None:
            return "missing_composition", info
        if ns == "ModelSEED" and snapshot[1].get(mid) != (obj["name"], f, str(z), smi, "0"):
            return "different_publisher_molecule", info
        f = f.replace("*", "R")
        if issue or not graph:
            status, graph = pattern(smi, f, z)
            if status != "ok":
                return "missing_graph", info
        elif checked(smi, f, z) != graph:
            return "invalid_fixed_graph", info
        graphs[mid] = graph
        column.append((f, z, q))
    if not expected or _signed(terms, graphs) != expected:
        return "different_column", info
    if balance(column):
        return "unbalanced_source", info
    return "verified", info


def _parents(db, wild, specs, snapshot):
    compounds = {m: (f, z, g) for m, (_, f, z, g) in specs.items()}
    rows = list(db.execute("""SELECT w.parent,w.decision,w.detail,e.partition,e.terms FROM finite_wildcard w
        JOIN annotation_equation e ON e.id=w.parent WHERE w.decision IN (?,?) ORDER BY 1""", (_DIRECT, _MNX)))
    if Counter(r[1] for r in rows) != {_DIRECT: 37, _MNX: 180}:
        raise ValueError("Changed R18 source domains")
    owners = {json.loads(d)["source"]["accession"]: p for p, reason, d, _, _ in rows if reason == _DIRECT}
    eligible, counts = {}, Counter()
    for p, reason, d, kind, raw in rows:
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        source = _source(db, p, terms, wild, compounds)
        if not source or dump(source) != dump(json.loads(d)["source"]):
            raise ValueError("R18 parent source mismatch: " + p)
        ref = source["source"], source["accession"]
        if reason == _MNX:
            selected, = db.execute("""SELECT json_extract(packet,'$.preferred') FROM annotation_source
                WHERE source=? AND accession=?""", ref).fetchone()
            ns, _, acc = selected.partition(":")
            ref = _SOURCES[ns], acc
        graphs = {m: wild[m]["core"] if m in wild else specs[m][-1] for m, k, q in terms}
        state, info = _parent_original(db, ref, _signed(terms, graphs), snapshot)
        info.update(representative=source, preferred=ref, partition=kind)
        if state == "verified":
            if reason == _MNX:
                owner = owners.get(ref[1]) if ref[0] == "ModelSEED" else None
                state = "duplicate_publisher_equation" if owner else "secondary_representative"
                info.update(owner=owner)
            else:
                if ref[0] != "ModelSEED" or owners[ref[1]] != p:
                    raise ValueError("Ambiguous primary equation: " + p)
                labels = {}
                for m, k, q in terms:
                    if m in wild:
                        cid, = wild[m]["seed"]
                        obj = info["molecules"][cid]
                        if pattern(obj["smiles"], obj["formula"], obj["charge"]) != ("ok", wild[m]["core"]):
                            raise ValueError("Missing signed wildcard: " + cid)
                        labels[m] = obj["name"]
                eligible[p] = kind, terms, labels
        counts[state] += 1
        db.execute("INSERT INTO cross_parent VALUES(?,?,?)", (p, state, dump(info)))
    return eligible, dict(counts)


_cores = lru_cache(maxsize=128)(_query)


@lru_cache(maxsize=4096)
def _fits(core, graph):
    return core.count("*") == 1 and Chem.MolFromSmiles(graph).HasSubstructMatch(
        _cores(core)[0], useChirality=True)


def _maps(terms, target, labels, wild, specs):
    """Keep every relative role and signed rational coefficient, even H+."""
    before = sorted({k for _, k, _ in terms})
    after = sorted({k for _, k, _ in target})
    if len(terms) != len(target) or len(before) != len(after):
        return
    known = [(specs[m][-1], k, q) for m, k, q in terms if m not in labels]
    slots = [(m, k, q) for m, k, q in terms if m in labels]
    if len(slots) != 2 or slots[0][-1] != -slots[1][-1]:
        return
    dest = [(specs[m][-1], k, q) for m, k, q in target]
    for order in permutations(after):
        roles = dict(zip(before, order, strict=True))
        for sign in (1, -1):
            remaining = dest.copy()
            for g, k, q in known:
                row = g, roles[k], sign * q
                if row not in remaining:
                    break
                remaining.remove(row)
            else:
                changed = {}
                for m, k, q in slots:
                    matches = [g for g, j, v in remaining if (j, v) == (roles[k], sign * q)]
                    if len(matches) != 1 or changed.setdefault(m, matches[0]) != matches[0]:
                        break
                else:
                    if all(_fits(wild[m]["core"], g) for m, g in changed.items()):
                        yield changed, dict(roles=roles, sign=sign)


def _receipts(db, p, t, sig, reader):
    """BiGG must pass the new XML+TSV replay. An MNX entry is never a second publisher."""
    originals = []
    prior = set(db.execute("SELECT source,accession FROM annotation_origin WHERE prior_id=?", (p,)))
    for acc, raw in db.execute("""SELECT accession,detail FROM cross_bigg_source
        WHERE child=? AND decision='exact_column' ORDER BY accession""", (t,)):
        item = json.loads(raw)
        packet = item["packet"]
        if ("BiGG", acc) in prior or p in packet.get("prior_targets", ()):
            continue
        if ((packet["source"], packet["id"], packet["terms"]) != ("BiGG", acc, item["terms"])
                or not packet["xml_confirmed"] or packet.get("projection")
                or item["chemical_key"] != _encode_key(sig)
                or _signed(item["terms"], {m: v["graph"] for m, v in item["molecules"].items()}) != sig):
            raise ValueError("Changed BiGG replay: " + acc)
        originals.append(dict(source="BiGG", accession=acc, equation=item["equation"], terms=item["terms"]))
    for ns, acc, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
        WHERE equation_id=? AND source IN ('KEGG','MetaCyc','Rhea') ORDER BY 1,2""", (t,)):
        item = json.loads(raw)
        if (ns, acc) in prior or p in item.get("prior_targets", ()):
            continue
        if (item["source"], item["id"]) != (ns, acc):
            raise ValueError("Changed target original: " + acc)
        if ns == "Rhea" and (item.get("replacements") or item.get("status") != "Approved"):
            continue
        if ns != "Rhea" and (item.get("selected") not in {"rest", "history"} or
                _parse(item["equation"], item["selected"]) != (item["terms"], "")):
            continue
        if _original(item, sig, reader) == "exact_column":
            originals.append(dict(source=ns, accession=acc, equation=item["equation"], terms=item["terms"]))
    return originals


def _targets(db):
    """Discover registered direct columns independently of legacy projections."""
    count, = db.execute("SELECT count(*) FROM cross_bigg_source").fetchone()
    if count != 28301:
        raise ValueError("Incomplete BiGG source audit")
    return {t for t, in db.execute("""SELECT child FROM cross_bigg_source WHERE decision='exact_column'
        UNION SELECT equation_id FROM annotation_source WHERE source IN ('Rhea','KEGG','MetaCyc')
        AND equation_id IS NOT NULL""")}


def _trial(db, p, t, record, child, sub, detail, wild, specs, reader):
    part, terms, labels = record
    issue, sig = _registered(db, t, part, specs)
    if issue:
        return issue
    concrete = {m: sub.get(m, specs[m][-1]) for m, _, _ in terms}
    if sig != _signed(terms, concrete):
        return "column_mismatch"
    detail.update(chemical_key=_encode_key(sig), originals=_receipts(db, p, t, sig, reader))
    if not detail["originals"]:
        return "no_independent_target_original"
    issue, fragment = _coupled(terms, wild, sub)
    if issue:
        return issue
    detail.update(fragment=fragment, categories={})
    for m, g in sub.items():
        issue, shape = _category(labels[m], g, fragment, wild[m]["charge"])
        detail["categories"][m] = dict(shape, source_name=labels[m])
        if issue:
            return issue
    for m, _, _ in child:
        name, f, z, g = specs[m]
        if (checked(g, f, z) != g or _screen(specs[m], g, True)
                or assess(name, g, g)[0] == "conflict"):
            return "registered_identity_conflict"
    return "registered"


def _review(db, eligible, wild, specs):
    legacy = {(p, t): json.loads(d)["substitutions"] for p, t, d in db.execute(
        "SELECT parent,child,detail FROM finite_legacy WHERE decision='no_independent_original_pair'")}
    if len(legacy) != 2216:
        raise ValueError("Changed unresolved R18 family cohort")
    rows = {(p, t): ("no_independent_target_original" if p in eligible else "outside_verified_parent_domain",
                    sub, dict(legacy=True, annotation_transfer=False)) for (p, t), sub in legacy.items()}
    reader = _source_reader(db, {})
    direct = _targets(db)
    groups = defaultdict(list)
    for p, record in eligible.items():
        part, terms, labels = record
        groups[part, len(terms)].append((p, record))
    for t, part, raw in db.execute("""SELECT id,partition,terms FROM annotation_equation
            WHERE strict_structure ORDER BY id"""):
        if t not in direct:
            continue
        child = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        for p, record in groups[part, len(child)]:
            _, terms, labels = record
            choices = {}
            for sub, alignment in _maps(terms, child, labels, wild, specs):
                choices.setdefault(dump(sub), []).append(alignment)
            if not choices:
                continue
            old = legacy.get((p, t))
            if len(choices) != 1:
                rows[p, t] = "ambiguous_alignment", {}, dict(legacy=bool(old), options=sorted(choices))
                continue
            encoded, = choices
            sub = json.loads(encoded)
            detail = dict(legacy=bool(old), annotation_transfer=False, alignment=choices[encoded])
            if old and old != sub:
                decision = "legacy_conflict"
            else:
                decision = _trial(db, p, t, record, child, sub, detail, wild, specs, reader)
            rows[p, t] = decision, sub, detail
    return rows


def audit(root, db):
    """Append only evidence and associations to a working copy of R18."""
    for sql in _TABLES:
        db.execute(sql)
    wild = {m: json.loads(d) for m, d in db.execute("SELECT mid,detail FROM variant_wildcard")}
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    with rdBase.BlockLogs():
        eligible, counts = _parents(db, wild, specs, _seed(root))
        rows = _review(db, eligible, wild, specs)
    db.executemany("INSERT INTO cross_family VALUES(?,?,?,?,?)",
                   ((p, t, st, dump(sub), dump(info)) for (p, t), (st, sub, info) in sorted(rows.items())))
    accepted = {(p, t): d for (p, t), (st, sub, d) in rows.items() if st == "registered"}
    return dict(parents=counts, decisions=dict(Counter(st for st, _, _ in rows.values())),
                registered=len(accepted), unique_children=len({t for p, t in accepted}),
                covered_parents=len({p for p, t in accepted}),
                old_links=sum(v["legacy"] for v in accepted.values()),
                new_links=sum(not v["legacy"] for v in accepted.values()), snapshot=_SEED_MANIFEST)
