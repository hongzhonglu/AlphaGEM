"""R8. Audit source EC labels against *whole* published equations and ChEBI classes.

No protein-level evidence, flux, or model rule is inferred. A class link is
a retrieval label only; the original parent and direct labels remain intact.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ec_coverage import _PINS, normalize_ec_reason
from .agd_ec_evidence import _edges, _compatible, _RDF_SHA
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA, _ontology, _pattern
from .agd_expand_ec import _match
from .agd_ez_catalogue import _read
from .agd_ez_index import _composition
from .agd_fatty_collisions import _bucket
from .agd_formula_graph import _concrete
from .agd_formula_join import balance, signature
from .agd_union_external import _entries, _parse
from .agd_formula_residual import _form, _replay
from .agd_union_catalogue import _scope, _typed_terms, _tautomer
from .agd_union_prepare import dump

_KEGG = "outputs/ec-v2-20261216/coverage/kegg-ec-reaction.tsv"
_SHA = _PINS["kegg-ec-reaction.tsv"]
_CURRENT = {
    "records-R02417+R05266+R05288+R05442+R05443+R05487+R06464+R07059+R07060+R08091.txt": "8b99c10a54ae05599ccd71e7c77d673d87af8de85b965f6e62ec01616e42ed3e",
    "records-R08095+R08117+R08148+R09451+R09452+R10024+R10025+R10026+R10027+R10028.txt": "7f167a6e215f80d29858ec6d4f1e3fba90610802f888f6806b219b3e7f8f1fba",
    "records-R10031+R10032+R10077+R10260+R10314+R10315+R10316+R10320+R10626+R10627.txt": "ef0b44f7ce4084a88efa4176774f7e6e8dd18cf465771dd34aa5a2ae9102fea2",
    "records-R10628.txt": "496987ab7efb9dc24972f312d57953f09c84157b3e821e971ce77c5667405d35",
    "records-R10671.txt": "4cb6558da45e9644f9d1f9d8ee7d7334d71b3608b19979875b684273a3343f9d"
}


def _reconcile(old, current):
    """An accession can survive replacement of a whole equation or a redox carrier."""
    terms, issue = _parse(current["equation"], "rest")
    if issue:
        return issue

    def key(column):
        return signature([(m, k, Fraction(q)) for m, k, q in column])

    if not key(terms) or key(terms) != key(old["terms"]):
        return "changed_equation"
    if set(current["ec"]) != set(old["ec"]):
        return "changed_ec"
    return "confirmed"


def _current(root, db):
    db.execute("""CREATE TABLE variant_kegg(accession TEXT PRIMARY KEY,
        decision TEXT NOT NULL,detail TEXT NOT NULL) WITHOUT ROWID""")
    decisions = {}
    for filename, pin in sorted(_CURRENT.items()):
        path = "outputs/agd-variant-resolution-20261220/kegg-r8/" + filename
        rows = list(_entries(_read(root, path, pin).decode()))
        if sorted(k for k, v in rows) != sorted(Path(filename).stem.removeprefix("records-").split("+")):
            raise ValueError("Inconsistent current KEGG evidence: " + filename)
        for sid, current in rows:
            old = json.loads(db.execute("""SELECT packet FROM annotation_source
                WHERE source='KEGG' AND accession=?""", (sid,)).fetchone()[0])
            decisions[sid] = _reconcile(old, current)
            detail = dict(archive=old["equation"], labels=old["ec"], current=current, sha256=pin)
            db.execute("INSERT INTO variant_kegg VALUES(?,?,?)", (sid, decisions[sid], dump(detail)))
    return decisions


def _links(root):
    pairs = defaultdict(set)
    for line in _read(root, _KEGG, _SHA).decode().splitlines():
        ec, rid = line.split("\t")
        pairs[rid.removeprefix("rn:")].add(ec.removeprefix("ec:"))
    if len(pairs) != 9753:
        raise ValueError("Incomplete KEGG reaction map")
    return pairs


def _acid(record):
    """Source phosphate acid with no unspecified stereo except neutral phosphate P.

    This does NOT admit the neutral graph to the structure pool. Its terminal
    O-H edit must still be replayed both ways against the strict target.
    """
    graph, charge, formula = record["smiles"], record["charge"], record["formula"]
    if not graph or "." in graph or "*" in graph or charge is None or "P" not in graph:
        return None
    mol = Chem.MolFromSmiles(graph)
    if not mol or any(a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons()
                      for a in mol.GetAtoms()):
        return None
    if (Chem.GetFormalCharge(mol) != charge or not _composition(formula)
            or _composition(re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))) != _composition(formula)):
        return None
    key = Chem.MolToInchiKey(mol)
    if not key:
        return None
    for field in ("inchikey", "graph_inchikey"):
        expected = record.get(field)
        if expected and expected not in (key, [key]):
            return None
    previous = record.get("historical_inchikey")
    if previous and previous[:-2] != key[:-2]:
        return None
    found = False
    for item in Chem.FindPotentialStereo(mol):
        if item.specified == Chem.StereoSpecified.Specified:
            continue
        if item.type != Chem.StereoType.Atom_Tetrahedral:
            return None
        atom = mol.GetAtomWithIdx(item.centeredOn)
        if (atom.GetAtomicNum() != 15 or atom.GetFormalCharge() or atom.GetDegree() != 4
                or any(a.GetAtomicNum() != 8 for a in atom.GetNeighbors())):
            return None
        ends = {(b.GetBondTypeAsDouble(), a.GetTotalNumHs()) for b in atom.GetBonds()
                for a in [b.GetOtherAtom(atom)] if a.GetDegree() == 1 and not a.GetFormalCharge()}
        if not {(1.0, 1), (2.0, 0)} <= ends:
            return None
        found = True
    if found:
        return Chem.MolToSmiles(mol)


@lru_cache(32768)
def _change(source, native, acid):
    a, f, z = source
    b, _, q = native
    if not acid and a == b:
        return {} if z == q else None
    if acid:
        left, right = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
        if (_concrete(b) != "ok" or Chem.MolToInchiKey(left)[:-2] != Chem.MolToInchiKey(right)[:-2]):
            return None
        witness = _replay(right, left)
        if witness and sum(e[-1] for e in witness["reverse"]) == q - z:
            return dict(native_to_acid=witness)
        return None
    verdict, proof = _form(a, b, f, z)
    if verdict == "verified_form" and sum(e[-1] for e in proof["forward"]) == q - z:
        return dict(proton_form=proof)
    if z == q and (tautomer := _tautomer(a, b)):
        return dict(tautomer=tautomer)


@lru_cache(150000)
def _family_key(compound):
    return _bucket(compound[1], compound[2])


def _column(terms, molecules):
    """Coarse net formula index. No molecule is identified by formula."""
    slots, sites, protons = defaultdict(list), set(), Counter()
    for mid, k, q in terms:
        if not q or mid not in molecules:
            return
        compound = molecules[mid]
        family = _family_key(compound)
        sites.add(k)
        if family:
            slots[family, k].append((mid, q))
        elif compound[0] == "[H+]":
            protons[k] += q
        else:
            return
    if not slots or len(sites) > 4:
        return
    key = len(sites), tuple(sorted(f for (f, k), rows in slots.items() for _ in rows))
    return key, tuple(sorted(sites)), slots, protons


def _prove(left, right, raw, compounds, acids):
    """Require one signed ratio, a bijection of sites and a unique match at every slot."""
    if left[0] != right[0]:
        return
    for sites in permutations(right[1]):
        mapping = dict(zip(left[1], sites, strict=True))
        edits, delta = [], Counter()
        ratio = None
        for (family, k), rows in left[2].items():
            candidates = right[2].get((family, mapping[k]), [])
            if len(rows) != len(candidates):
                break
            assigned = set()
            for source, q in rows:
                possible = [(mid, coeff, w) for mid, coeff in candidates
                            if (w := _change(raw[source], compounds[mid], source in acids)) is not None]
                if len(possible) != 1:
                    break
                mid, coeff, witness = possible[0]
                if mid in assigned or (ratio and ratio * q != coeff):
                    break
                ratio = coeff / q
                assigned.add(mid)
                edits.append([source, mid, k, str(q), witness])
                delta[k] -= (compounds[mid][2] - raw[source][2]) * q
            if len(assigned) != len(rows):
                break
        else:
            if len(sites) > 1 and any(delta.values()):
                continue
            if all((left[3][k] + delta[k]) * ratio == right[3][mapping[k]] for k in left[1]):
                return dict(slots=edits, scale=str(ratio), sites=mapping,
                            protons={k: str(delta[k]) for k in left[1]})


def _sources(root, db, gaps, compounds, normalize, offers, notes):
    links = _links(root)
    versions = _current(root, db)
    targets = defaultdict(list)
    for rid, (part, strict, terms) in gaps.items():
        if strict:
            col = _column(terms, compounds)
            if col:
                targets[col[0]].append((rid, col))
    stats = defaultdict(Counter)
    for source in ("KEGG", "Rhea", "ModelSEED", "MetaCyc", "MNX", "BiGG"):
        raw, acids = {}, set()
        for mid, packet, graph, issue in db.execute("""
                SELECT accession,packet,graph,issue FROM annotation_molecule WHERE source=?
                AND issue IN ('','graph_formula_charge_or_stereo')""", (source,)):
            item = json.loads(packet)
            if issue:
                graph = _acid(item)
                if not graph:
                    continue
                acids.add(mid)
            raw[mid] = (graph, item["formula"], int(item["charge"]))
        stats[source]["phosphate_forms"] = len(acids)
        for sid, packet in db.execute("""SELECT accession,packet FROM annotation_source
                WHERE source=? AND json_array_length(packet,'$.ec')>0""", (source,)):
            item = json.loads(packet)
            if source == "KEGG" and set(item["ec"]) != links.get(sid, set()):
                if sid in links:
                    raise ValueError("KEGG frozen evidence mismatch: " + sid)
                continue
            if _scope(item) or item.get("selected") == "xref" or item.get("projection"):
                continue
            issue, terms = _typed_terms(item)
            if issue:
                continue
            valid = []
            for label in item["ec"]:
                ec, reason = normalize(label)
                if ec and reason != "unverified":
                    valid.append((ec, label, reason))
            if not valid:
                continue
            col = _column(terms, raw)
            if not col or col[0] not in targets:
                continue
            if balance([(*raw[mid][1:], q) for mid, k, q in terms]):
                continue
            stats[source]["whole_comparisons"] += 1
            for rid, target in targets[col[0]]:
                proof = _prove(col, target, raw, compounds, acids)
                if not proof:
                    notes[rid]["unmatched_graph_or_stoichiometry"] += 1
                    continue
                for ec, label, reason in valid:
                    if source == "KEGG" and versions.get(sid) != "confirmed":
                        notes[rid]["kegg_" + versions.get(sid, "no_current_record")] += 1
                        continue
                    if source not in {"KEGG", "Rhea"} or reason != "current":
                        notes[rid]["secondary_or_legacy_only"] += 1
                        continue
                    if ec.startswith("7.") != (gaps[rid][0] == "transport"):
                        notes[rid]["topology_class_mismatch"] += 1
                        continue
                    offers[rid][ec, "r8_source", source + ":" + sid, label, reason] = proof
                    stats[source]["exact_links"] += 1
    return {k: dict(v) for k, v in stats.items()}


def _ancestry(child, parent, parents):
    """Named ChEBI is-a edges only, and return the actual path for review."""
    queue, seen = [[child]], {child}
    for path in queue:
        for node in sorted(parents.get(path[-1], ())):
            if node in seen:
                continue
            if node == parent:
                return path + [node]
            seen.add(node)
            queue.append(path + [node])


def _families(root, db, gaps, compounds, normalize, offers, notes):
    """Direct published class EC, every fixed term, and the same ChEBI-backed R."""
    chemicals = {cid: (g, json.loads(p)) for cid, g, p in db.execute("""
            SELECT accession,graph,packet FROM annotation_molecule WHERE source='Rhea'""")}
    # New R7 members can have a current ChEBI structure without being a Rhea
    # participant yet. Accessions locate graphs only; the entire isomer must match.
    wanted = set(chemicals)
    for refs, in db.execute("SELECT json_extract(annotations,'$.cross_references.chebi') FROM metabolite"):
        if refs:
            wanted.update(json.loads(refs))
    for evidence, in db.execute("""SELECT evidence FROM expansion_molecule WHERE status!='conflict'
            UNION ALL SELECT evidence FROM variant_witness"""):
        wanted.update(row["accession"] for row in json.loads(evidence) if row["source"] == "ChEBI")
    parents, smiles = _ontology(root / _CHEBI, wanted)
    concrete = defaultdict(list)
    graphs = {m: row[0] for m, row in compounds.items()}
    needed = set(graphs.values()) - {""}
    for code, text in smiles.items():
        if not text or "*" in text or "." in text:
            continue
        molecule = Chem.MolFromSmiles(text)
        if molecule:
            graph = Chem.MolToSmiles(molecule)
            if graph in needed:
                concrete[graph].append(code)
    by_member = defaultdict(set)
    for rid, (part, strict, terms) in gaps.items():
        if part == "metabolic" and strict:
            for m, k, q in terms:
                by_member[len(terms), graphs[m]].add(rid)
    stats = Counter()
    for sid, text in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND decision='unresolved_compound' AND json_array_length(packet,'$.ec')>0"""):
        item = json.loads(text)
        if item["status"] != "Approved" or item["transport"] or _scope(item):
            continue
        labels = []
        for raw in item["ec"]:
            ec, reason = normalize(raw)
            if ec and reason != "unverified" and not ec.startswith("7."):
                labels.append((ec, raw, reason))
        if not labels:
            continue
        fixed, variables, patterns, names = set(), {}, {}, {}
        for cid, role, count in item["terms"]:
            graph, node = chemicals[cid]
            q = Fraction(count)
            if graph:
                fixed.add((graph, q))
            elif q in (-1, 1) and q not in variables and node["smiles"] and "*" in node["smiles"]:
                pattern = _pattern(node["smiles"])
                if not pattern or pattern != _pattern(smiles.get(cid)):
                    break
                variables[q], patterns[q], names[q] = cid, pattern, node["name"]
            else:
                break
        if (len(variables) != 2 or not fixed or len(fixed) + 2 != len(item["terms"])
                or len(set(patterns.values())) != 2):
            continue
        stats["two_sided_classes"] += 1
        common = set.intersection(*(by_member[len(item["terms"]), g] for g, _ in fixed))
        for rid in sorted(common):
            terms = gaps[rid][2]
            varying = [m for m, k, q in terms if graphs[m] not in {g for g, n in fixed}]
            if len(varying) != 2 or not all(concrete[graphs[m]] for m in varying):
                continue
            paths = {}
            for sign in (-1, 1):
                lookup = {q * sign: m for m, k, q in terms if m in varying}
                if set(lookup) != {-1, 1}:
                    continue
                for q, base in variables.items():
                    lineage = [path for child in sorted(concrete[graphs[lookup[q]]])
                               if (path := _ancestry(child, base, parents))]
                    if not lineage:
                        break
                    paths[base] = lineage
                else:
                    break
                paths.clear()
            if len(paths) != 2:
                continue
            proof = _match(terms, graphs, fixed, patterns, names)
            if not proof or proof["sign"] != sign:
                notes[rid]["no_identical_fragment_or_class"] += 1
                continue
            proof.update(chebi=paths)
            for ec, raw, reason in labels:
                offers[rid][ec, "r8_family", "Rhea:" + sid, raw, reason] = proof
                stats["instances"] += 1
    return dict(stats)


def _subclasses(root, db, gaps, normalize, offers, notes):
    children = {sid: rid for sid, rid in db.execute("""SELECT accession,equation_id FROM annotation_source
        WHERE source='Rhea' AND decision IN ('exact','verified_form','new_closed')""") if rid in gaps}
    for parent, child, sign in _edges(root):
        pid, cid = parent["master_id"], child["master_id"]
        if cid not in children:
            continue
        rid = children[cid]
        for raw in parent["ec"]:
            ec, reason = normalize(raw)
            if not ec or ec.startswith("7.") or reason == "unverified":
                continue
            status = _compatible(parent, child, sign, raw)
            if status == "ok":
                offers[rid][ec, "r8_family", f"Rhea:{pid}:{cid}", raw, reason] = dict(
                    parent=pid, child=cid, orientation=sign, declared=parent["ec"])
            else:
                notes[rid]["rhea_" + status] += 1


def _decision(part, strict, terms, offers, observations, prior, parents):
    """A transport class requires current primary reaction-level topology evidence.

    Keep *all* supported EC labels; several official activities can share a
    complete equation. Neither a transferred transporter code nor an old
    family title establishes the transported substrate class.
    """
    keep, rejected = [], []
    for row in sorted(offers):
        ec, basis, source, raw, normalization = row
        if not strict:
            reason = "incomplete_structure"
        elif ec.startswith("7.") != (part == "transport"):
            reason = "topology_class_mismatch"
        elif part == "transport" and (not source.startswith(("Rhea:", "KEGG:"))
                                      or normalization != "current"):
            reason = "transport_no_current_primary_scope"
        else:
            keep.append(row)
            continue
        rejected.append(dict(source=source, label=raw, ec=ec, reason=reason))
    if keep:
        reason = "added_lookup"
    elif rejected:
        reason = rejected[0]["reason"]
    elif not strict:
        reason = "incomplete_structure"
    elif prior == "scope_conflict":
        reason = prior
    elif part == "transport":
        net = Counter()
        for m, k, q in terms:
            net[m] += q
        reason = "translocation_only_no_verified_ec" if not any(net.values()) else "no_verified_transport_class"
    elif prior in {"split", "deleted", "unverified", "invalid"}:
        reason = "unresolved_prior_" + prior
    elif parents:
        reason = "new_structure_no_independent_equation_ec"
    elif any(key.startswith("kegg_") for key in observations):
        reason = "kegg_version_unconfirmed"
    elif observations["secondary_or_legacy_only"]:
        reason = "requires_current_primary_equation"
    elif observations["no_identical_fragment_or_class"]:
        reason = "class_or_fragment_mismatch"
    elif observations["unmatched_graph_or_stoichiometry"]:
        reason = "no_matching_complete_equation"
    else:
        reason = "no_verified_source_class"
    return reason, keep, dump(dict(r7=prior, expanded_from=sorted(parents), rejected=rejected,
                                   observations=dict(observations)))


def build_ec(root: Path, db: sqlite3.Connection, frozen: sqlite3.Connection) -> dict:
    """Review the original R7 gaps and every new R8 equation before inheritance."""
    gaps = {rid: (part, strict, [(m, k, Fraction(q)) for m, k, q in json.loads(raw)])
            for rid, part, strict, raw in db.execute("""SELECT id,partition,strict_structure,terms
                FROM annotation_inventory WHERE verified_scope_ec=''""")}
    new_ids = {rid for rid, in db.execute("SELECT id FROM annotation_equation WHERE id GLOB 'V8r_*'")}
    if len(gaps.keys() - new_ids) != 38396 or not new_ids.issubset(gaps):
        raise ValueError("Require full R7 no-scoped-EC cohort before any R8 additions")
    compounds = {mid: (g, f, z) for mid, g, f, z in db.execute(
        "SELECT id,smiles,formula,charge FROM annotation_compound")}
    prior = dict(db.execute("SELECT equation_id,reason FROM r7_ec_decision"))
    parents = defaultdict(set)
    for child, parent in db.execute("SELECT child,parent FROM expansion_instance"):
        parents[child].add(parent)
    notes, offers = defaultdict(Counter), defaultdict(dict)

    @lru_cache(None)
    def normalize(raw):
        return normalize_ec_reason(frozen, raw)

    with rdBase.BlockLogs():
        sources = _sources(root, db, gaps, compounds, normalize, offers, notes)
        scopes = _families(root, db, gaps, compounds, normalize, offers, notes)
        _subclasses(root, db, gaps, normalize, offers, notes)
    db.execute("""CREATE TABLE r8_ec_decision(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
        reason TEXT NOT NULL, added_ec TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)))
        WITHOUT ROWID""")
    db.execute("""CREATE TABLE r8_ec_proof(equation_id TEXT NOT NULL,ec TEXT NOT NULL,basis TEXT NOT NULL,
        source_id TEXT NOT NULL,raw_ec TEXT NOT NULL,proof TEXT NOT NULL CHECK(json_valid(proof)),
        PRIMARY KEY(equation_id,ec,basis,source_id,raw_ec),
        FOREIGN KEY(equation_id,ec,basis,source_id,raw_ec)
        REFERENCES annotation_ec(equation_id,ec,basis,source_id,raw_ec)) WITHOUT ROWID""")
    links, proofs, decisions = [], [], []
    for rid in sorted(gaps):
        reason, accepted, detail = _decision(*gaps[rid], offers[rid], notes[rid], prior.get(rid), parents[rid])
        labels = ";".join(sorted({row[0] for row in accepted}))
        decisions.append((rid, reason, labels, detail))
        for row in accepted:
            links.append((rid, *row))
            proofs.append((rid, *row[:-1], dump(offers[rid][row])))
    db.executemany("INSERT INTO annotation_ec VALUES(?,?,?,?,?,?)", links)
    db.executemany("INSERT INTO r8_ec_proof VALUES(?,?,?,?,?,?)", proofs)
    db.executemany("INSERT INTO r8_ec_decision VALUES(?,?,?,?)", decisions)
    counts = Counter(r[1] for r in decisions)
    return dict(reviewed=len(gaps), added=counts["added_lookup"], pairs=len({r[:2] for r in links}),
                r8_new_reviewed=len(new_ids), r8_new_added=len({r[0] for r in links} & new_ids),
                added_evidence=len(links), multi_ec=sum(";" in r[2] for r in decisions),
                added_by_basis=dict(Counter(r[2] for r in links)), decisions=dict(counts),
                r7_new_structure_reviewed=sum(r.startswith("V7r_") for r in gaps),
                r7_new_structure_added=len({r[0] for r in links if r[0].startswith("V7r_")}),
                compared=sources, classes=scopes, kegg_sha256=_SHA, chebi_sha256=_CHEBI_SHA,
                rdf_sha256=_RDF_SHA)
