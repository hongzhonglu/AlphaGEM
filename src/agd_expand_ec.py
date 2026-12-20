"""R7 reaction-only audit: never infer an EC from protein co-occurrence.

Family labels are lookup keys only. No substrate activity, gene rule, flux
or equation is asserted by these links. Replay against the pinned R6 release.
"""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sqlite3

from .agd_ec_coverage import normalize_ec_reason, _PINS
from .agd_ec_evidence import _compatible, _edges, _RDF_SHA
from .agd_ec_substitution import _fragment
from .agd_ez_catalogue import _read, _SPROT, _SPROT_SHA
from .agd_fatty_collisions import _bucket, _column, _proof
from .agd_formula_scope import scope_conflict
from .agd_union_prepare import dump

_CC = "outputs/agd-evidence-expansion-20261220/swiss-cc-2026_04"
_CC_SHA = "fac3dbde849af9e1515310dc75bff8a8823c992a432b9fd3329c137578a2dc14"
_HEADERS_SHA = "8e932482f42fb003b2fc197d1ebd26ba69ed5437df8fe707beab1b817506b64f"
_ENZYME = "outputs/ec-v2-20261216/coverage/enzyme.dat"


def _activities(text):
    """Only a complete pair within one catalytic activity. No EC spillover."""
    for block in text.split("CATALYTIC ACTIVITY: ")[1:]:
        reaction = block.split("; PhysiologicalDirection=")[0]
        labels = re.findall(r"; EC=([^;]+)(?=;|$)", reaction)
        ids = re.findall(r"Rhea:RHEA:(\d+)", reaction)
        if len(ids) == 1:
            yield ids[0], labels[0] if len(labels) == 1 else ""


def _swiss(root, targets, notes, offers, normalize):
    published = _read(root, _SPROT, _SPROT_SHA)
    expected = defaultdict(set)
    for row in csv.DictReader(io.StringIO(published.decode()), delimiter="\t"):
        if row["MASTER_ID"] in targets:
            expected[row["ID"]].add(row["MASTER_ID"])
    seen, confirmed = set(), set()
    folder = root / _CC
    data, headers = sha256(), sha256()
    for path in sorted(folder.glob("*.tsv")):
        payload, receipt = path.read_bytes(), path.with_suffix(".json").read_bytes()
        data.update(payload)
        headers.update(receipt)
        meta = json.loads(receipt)
        if meta["release"] != "2026_04" or meta["sha256"] != sha256(payload).hexdigest():
            raise ValueError("Invalid Swiss-Prot snapshot: " + path.name)
        rows = list(csv.DictReader(io.StringIO(payload.decode()), delimiter="\t"))
        if len(rows) != int(meta["count"]):
            raise ValueError("Incomplete Swiss-Prot response")
        for row in rows:
            entry = row["Entry"]
            if entry not in expected or entry in seen:
                raise ValueError("Swiss-Prot accession mismatch")
            seen.add(entry)
            for master, label in _activities(row["Catalytic activity"]):
                if master not in expected[entry]:
                    continue
                confirmed.add(master)
                rid = targets[master]
                if not label:
                    notes[rid]["cc_without_label"] += 1
                else:
                    ec, reason = normalize(label)
                    if not ec or reason == "unverified":
                        notes[rid]["cc_" + reason + ":" + label] += 1
                    else:
                        offers[rid].append((label, "r7_cc", f"Rhea:{master}:{entry}",
                                            dict(file=path.name, sha256=meta["sha256"])))
    if (set(expected) != seen or data.hexdigest() != _CC_SHA or headers.hexdigest() != _HEADERS_SHA):
        raise ValueError("Swiss-Prot CC snapshot does not match R6 gap set")
    return dict(entries=len(seen), masters=len(confirmed), expected_masters=len(set.union(*expected.values())),
                cc_sha256=_CC_SHA, receipts_sha256=_HEADERS_SHA, links_sha256=_SPROT_SHA)


def _forms(db, gaps, graphs, offers):
    """Whole signed columns only. No compartment flattening, PMF or tautomer shortcut."""
    spec = {m: (f, z) for m, f, z in db.execute("SELECT id,formula,charge FROM annotation_compound")}
    source = defaultdict(list)
    for rid, ec, sid in db.execute("""SELECT equation_id,ec,source_id FROM annotation_ec
            WHERE basis IN ('source_exact','source_verified_form','source_new_closed')
            AND normalization IN ('current','transferred') AND ec NOT LIKE '7.%'"""):
        source[rid].append((ec, sid))
    buckets = {m: _bucket(*s) for m, s in spec.items() if graphs[m]}
    targets, originals = defaultdict(list), defaultdict(list)
    for rid, raw in db.execute("""SELECT id,terms FROM annotation_equation
            WHERE strict_structure=1 AND partition='metabolic'"""):
        if rid not in gaps and rid not in source:
            continue
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        if any(m not in buckets or not buckets[m] and graphs[m] != "[H+]" for m, _, _ in terms):
            continue
        col = _column(terms, buckets)
        if col:
            group = targets if rid in gaps else originals
            group[col[0]].append((rid, col))
    for key in targets.keys() & originals.keys():
        for rid, left in targets[key]:
            for mid, right in originals[key]:
                witness = _proof(left, right, graphs, spec)
                if witness and _proof(right, left, graphs, spec):
                    for ec, sid in source[mid]:
                        offers[rid].append((ec, "r7_whole_form", mid + ":" + sid, witness))


def _rhea(root, targets, notes, offers, normalize):
    """Replay official Rhea edges (all four directions), including closed records."""
    special = {}
    for parent, child, sign in _edges(root):
        pid, cid = parent["master_id"], child["master_id"]
        if len(parent["ec"]) != 1:
            continue
        raw = parent["ec"][0]
        ec, reason = normalize(raw)
        if not ec or reason == "unverified" or ec.startswith("7."):
            continue
        status = _compatible(parent, child, sign, raw)
        if cid in targets:
            rid = targets[cid]
            if status == "ok":
                offers[rid].append((raw, "r7_family", f"Rhea:{pid}:{cid}", dict(sign=sign)))
            else:
                notes[rid]["rhea_" + status] += 1
        if status == "nonconcrete_child" and not child["ec"]:
            special[pid, cid] = (raw, sign)
    return special


def _match(terms, graphs, fixed, patterns, names, *, carbon_range=None):
    """Exact full equation, two single-site changes and one identical stereochemical R."""
    if len(terms) != len(fixed) + 2 or any(k != 0 for m, k, q in terms):
        return
    for sign in (1, -1):
        remaining = {(graphs[m], Fraction(q) * sign): m for m, k, q in terms}
        if len(remaining) != len(terms) or not fixed <= remaining.keys():
            continue
        variable = {q: (g, mid) for (g, q), mid in remaining.items() if (g, q) not in fixed}
        if variable.keys() != patterns.keys():
            continue
        parts, substitutions = set(), {}
        for q, pattern in patterns.items():
            graph, mid = variable[q]
            if carbon_range and q == -1 and not re.fullmatch(r"C{%d,%d}O" % carbon_range, graph):
                break
            piece = _fragment(graph, pattern)
            # Adenine in the invariant CoA moiety is aromatic. Assess the
            # *fatty tail* for aromaticity, not the nucleotide carrier.
            scope_graph = piece if "CoA" in names[q] and "(=O)SCCNC" in pattern else graph
            if not piece or scope_conflict(names[q], pattern, scope_graph, (piece,)):
                break
            parts.add(piece)
            substitutions[pattern] = mid
        else:
            if len(parts) == 1:
                return dict(sign=sign, substitutions=substitutions, fragment=parts.pop())


def _templates(root, db, special, gaps, offers, notes, graphs, frozen):
    """Only supported, explicitly constrained source classes, never free name matches."""
    from .agd_ec_substitution import _pattern

    enzyme = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    # These are explicit authority contracts, not species or target-equation exceptions.
    # ENZYME 1.1.99.20 excludes methanol, treats ethanol separately, and describes
    # C3-C16 linear saturated primary alcohols. Do not broaden to any primary alcohol.
    clauses = {block.splitlines()[0][5:]: " ".join(line[5:].strip() for line in block.splitlines()
               if line.startswith(("CC   ", "CA   "))) for block in enzyme.split("\n//\n") if block.startswith("ID   ")}
    contracts = []
    for (pid, cid), (ec, sign) in special.items():
        if ("C3-C16 linear-chain saturated primary alcohols" in clauses.get(ec, "")
                and "a primary alcohol + A = an aldehyde + AH2." in clauses[ec]):
            contracts.append((pid, cid, ec, sign, (3, 16), {-1: "*CO", 1: "*C=O"}))
    splits = {}
    for raw, definition in frozen.execute("SELECT ec,definition FROM ec_alias WHERE reason='split'"):
        for ec in re.findall(r"\d+\.\d+\.\d+\.\d+", definition):
            if "a hydroperoxide + 2 glutathione = an alcohol + glutathione disulfide + H2O." in clauses.get(ec, ""):
                splits[raw] = ec
    for cid, packet in db.execute("SELECT accession,packet FROM annotation_source WHERE source='Rhea'"):
        item = json.loads(packet)
        if len(item["ec"]) == 1 and item["ec"][0] in splits.values():
            contracts.append((cid, cid, item["ec"][0], 1, None, {-1: "*OO", 1: "*O"}))

    # A generic substitution proof is a locator, not an EC. Reconstruct each
    # instantiated equation against the publisher's current, donor-specific form.
    candidates = defaultdict(set)
    for rid, old, par, label in db.execute("""
            SELECT a.equation_id,g.child_id,g.parent_id,e.ec FROM generic_instance g
            JOIN annotation_alias a ON a.old_id=g.child_id
            LEFT JOIN generic_ec e USING(parent_id,child_id)"""):
        if rid in gaps:
            candidates[rid].add((par, old, label or ""))
    for pid, cid, ec, sign, bounds, patterns in contracts:
        packet, = db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                             (cid,)).fetchone()
        child = json.loads(packet)
        if child["status"] != "Approved" or child["transport"] or child["issue"]:
            continue
        fixed, names = set(), {}
        for chebi, role, q in child["terms"]:
            raw, graph = db.execute("SELECT packet,graph FROM annotation_molecule WHERE source='Rhea' "
                                    "AND accession=?", (chebi,)).fetchone()
            molecule = json.loads(raw)
            num = sign * Fraction(q)
            if graph:
                fixed.add((graph, num))
            elif num in patterns and _pattern(molecule["smiles"]) == patterns[num]:
                names[num] = molecule["name"]
        if len(fixed) + 2 != len(child["terms"]) or names.keys() != patterns.keys():
            continue
        for rid, links in candidates.items():
            links = sorted(x for x in links if (not x[2] if bounds else splits.get(x[2]) == ec))
            if not links:
                continue
            record = gaps[rid]
            if record[0] != "metabolic" or not record[1]:
                continue
            witness = _match(record[2], graphs, fixed, patterns, names, carbon_range=bounds)
            if witness:
                witness.update(instances=links, authority=clauses[ec], hierarchy_sign=sign)
                offers[rid].append((ec, "r7_family", f"Rhea:{pid}:{cid}", witness))
            elif not bounds:
                notes[rid]["split_full_equation_not_matched"] += 1


def _model_records(root, wanted):
    from xml.etree import ElementTree
    from .agd_references import _REFERENCES

    molecules, claims = {}, {}
    for model, path, pin in _REFERENCES.values():
        if model not in wanted:
            continue
        payload = _read(root, path, pin)
        for _, node in ElementTree.iterparse(io.BytesIO(payload)):
            if not node.tag.endswith(("}species", "}reaction")):
                continue
            attrs = {k.split("}")[-1]: v for k, v in node.attrib.items()}
            key = attrs["id"]
            refs = {v.removeprefix("https://").removeprefix("http://").split("identifiers.org/")[-1]
                    for t in node.findall(".//{*}is/{*}Bag/{*}li")
                    for v in t.attrib.values() if "identifiers.org/" in v}
            if node.tag.endswith("}species"):
                molecules[model, key] = (attrs["compartment"], attrs.get("chemicalFormula"),
                                         attrs.get("charge"), refs)
            elif key.removeprefix("R_") in wanted[model]:
                labels = {r.split("/", 1)[-1] for r in refs if r.startswith("ec-code/")}
                terms = [(r.get("species"), sign * Fraction(r.get("stoichiometry", "1")))
                         for sign, side in ((-1, "listOfReactants"), (1, "listOfProducts"))
                         for r in node.findall("{*}" + side + "/{*}speciesReference")]
                claims[model, key.removeprefix("R_")] = (labels, terms, pin)
            node.clear()
    return molecules, claims


def _model_proof(model, source, target, molecules, joins, spec, graphs, identity, method):
    from .agd_ez_index import _composition
    from .agd_formula_join import signature

    if not source or len(source) != len(target):
        return
    verified, replay = [], []
    for key, q in source:
        site, formula, charge, refs = molecules[model, key]
        ids = joins.get((model, key.removeprefix("M_")), set())
        if len(ids) != 1 or not formula or charge is None:
            return
        mid, = ids
        if mid not in spec or not graphs[mid]:
            return
        f, z = spec[mid]
        if Fraction(charge) != z or _composition(f) != _composition(formula):
            return
        checked = {ref: identity[ref] for ref in refs if ref in identity}
        if checked and set(checked.values()) != {graphs[mid]}:
            return
        # A historic model pointer has no guaranteed signed graph proof.
        # Require current exact structures for *every* participant in that case.
        if not checked and method == "previous_accepted_reference_link":
            return
        verified.append((graphs[mid], site, q))
        replay.append([key, site, mid, str(q), sorted(checked)])
    expected = signature([(graphs[m], k, Fraction(q)) for m, k, q in target])
    if expected and signature(verified) == expected:
        return replay


def _authority(terms, graphs, record, chemicals):
    """Even a signed SBML equation can carry an EC for a *different* reaction.

    Accept exact activity records or the fully replayable elongation class:
    two single-R acyl-CoA sites and a conserved unbranched hydrocarbon chain.
    The ExPASy elongase entries explicitly include C16/C18 extensions.
    """
    from .agd_ec_substitution import _pattern
    from .agd_formula_join import signature
    from rdkit import Chem

    if record["transport"] or record["issue"] or record["status"] != "Approved":
        return
    fixed, patterns, names = set(), {}, {}
    for cid, role, q in record["terms"]:
        graph, molecule = chemicals[cid]
        num = Fraction(q)
        if graph:
            fixed.add((graph, num))
        elif (num in (-1, 1) and num not in patterns
              and "very-long-chain" in molecule["name"] and "CoA" in molecule["name"]):
            pattern = _pattern(molecule["smiles"])
            if not pattern or "(=O)SCCNC" not in pattern:
                return
            patterns[num], names[num] = pattern, molecule["name"]
        else:
            return
    if len(fixed) + len(patterns) != len(record["terms"]):
        return
    if not patterns:
        expected = signature([(g, 0, q) for g, q in fixed])
        if expected and signature([(graphs[m], k, Fraction(q)) for m, k, q in terms]) == expected:
            return dict(rhea=record["id"], exact=True)
    elif len(patterns) == 2:
        result = _match(terms, graphs, fixed, patterns, names)
        if not result:
            return
        tail = Chem.MolFromSmiles(result["fragment"])
        if any(a.GetAtomicNum() not in (0, 6) or a.IsInRing() or a.GetDegree() > 2 for a in tail.GetAtoms()):
            return
        # 21 carbons in the complete CoA moiety, validated by the class graphs above.
        lengths = [sum(a.GetAtomicNum() == 6 for a in Chem.MolFromSmiles(graphs[mid]).GetAtoms()) - 21
                   for mid in result["substitutions"].values()]
        if min(lengths) >= 16:
            return dict(rhea=record["id"], cut=result, length=sorted(lengths))


def _models(root, db, gaps, graphs, normalize, notes, offers):
    """Re-read the pinned SBML. The same model record must contain both EC and full equation."""
    signed = {"signed_current_graph_and_site", "signed_relative_transport", "previous_accepted_reference_link"}
    refs = set(db.execute("SELECT model,source_id,reaction_id,legacy_id,level FROM reference_reaction"))
    records = defaultdict(list)
    for family, source, key, raw, labels in db.execute("""SELECT m.family_id,m.source,m.source_id,m.ec,r.source_ec
            FROM annotation_member m JOIN annotation_record r USING(source,source_id)
            WHERE m.ec_basis='declared' AND m.source LIKE 'model:%'"""):
        if raw in json.loads(labels):
            records[family].append((source[6:], key, raw))
    wanted, rows = defaultdict(set), []
    for fid, prior, legacy, method, raw, part, rid in db.execute("""
            SELECT f.family_id,f.reaction_id,f.legacy_id,f.method,y.ec,y.partition,a.equation_id
            FROM family_target f JOIN annotation_family y USING(family_id)
            JOIN annotation_alias a ON a.old_id=f.reaction_id"""):
        if rid not in gaps:
            continue
        if method not in signed:
            notes[rid]["other_family_method:" + method] += 1
            continue
        ec, reason = normalize(raw)
        if not ec or reason == "unverified":
            notes[rid][reason] += 1
            continue
        if part != gaps[rid][0] or (part == "transport") != ec.startswith("7."):
            notes[rid]["model_topology_class_mismatch"] += 1
            continue
        if not gaps[rid][1]:
            notes[rid]["model_unresolved_structure"] += 1
            continue
        matches = [(model, key) for model, key, label in records[fid]
                   if label == raw and (model, key, prior, legacy, method) in refs]
        if not matches:
            notes[rid]["model_no_same_declared_record"] += 1
        for model, key in matches:
            wanted[model].add(key)
            rows.append((rid, model, key, method, fid, raw))
    molecules, claims = _model_records(root, wanted)
    joins = defaultdict(set)
    for model, key, mid in db.execute("""SELECT model,source_id,metabolite_id FROM reference_metabolite
            WHERE level IN ('same_graph','named_crossref_and_composition')"""):
        joins[model, key].add(mid)
    spec = {m: (f, z) for m, f, z in db.execute("SELECT id,formula,charge FROM annotation_compound")}
    namespaces = {"Rhea": "chebi/", "MNX": "metanetx.chemical/", "KEGG": "kegg.compound/"}
    identity = {namespaces[s] + code: graph for s, code, graph in db.execute(
        "SELECT source,accession,graph FROM annotation_molecule WHERE graph!=''") if s in namespaces}
    chemicals = {code: (graph, json.loads(packet)) for code, graph, packet in db.execute(
        "SELECT accession,graph,packet FROM annotation_molecule WHERE source='Rhea'")}
    authorities = defaultdict(list)
    for packet, in db.execute("SELECT packet FROM annotation_source WHERE source='Rhea'"):
        record = json.loads(packet)
        for raw in record["ec"]:
            authorities[normalize(raw)[0]].append(record)
    for rid, model, key, method, fid, raw in rows:
        labels, terms, pin = claims.get((model, key), (set(), [], ""))
        if raw not in labels:
            notes[rid]["model_missing_declared_ec"] += 1
            continue
        proof = _model_proof(model, terms, gaps[rid][2], molecules, joins, spec, graphs, identity, method)
        if not proof:
            notes[rid]["model_full_replay_failed"] += 1
            continue
        supported = [w for record in authorities[normalize(raw)[0]]
                     if (w := _authority(gaps[rid][2], graphs, record, chemicals))]
        if supported:
            offers[rid].append((raw, "r7_family", f"{model}:{key}:{fid}",
                                dict(method=method, sha256=pin, replay=proof, scope=supported)))
        else:
            notes[rid]["model_missing_independent_scope"] += 1


def _decision(rid, partition, rows, notes, normalize):
    valid = []
    for raw, basis, source, proof in sorted(rows, key=lambda item: item[:3]):
        ec, reason = normalize(raw)
        if not ec or reason == "unverified":
            notes[reason] += 1
        elif ec.startswith("7.") and partition != "transport":
            notes["scope_conflict"] += 1
        else:
            valid.append((rid, ec, basis, source, raw, reason))
    if len({row[1] for row in valid}) > 1:
        return "conflicting_whole_equation_claims", []
    if valid:
        return "added_lookup", valid
    for label in ("scope_conflict", "split", "deleted", "unverified", "invalid",
                  "model_missing_independent_scope", "model_full_replay_failed",
                  "model_topology_class_mismatch", "model_unresolved_structure"):
        if notes[label]:
            return label, []
    if partition == "transport":
        return "transport_no_verified_class", []
    if notes["parent_without_ec"]:
        return "no_verified_parent_ec", []
    if notes["source_without_ec"]:
        return "source_no_complete_ec", []
    return "no_verified_source_with_ec", []


def build_ec(root: Path, db: sqlite3.Connection, frozen: sqlite3.Connection) -> dict:
    """Run on an unmodified R6 copy. The caller controls commit and release views."""
    from functools import lru_cache

    gaps = {}
    for rid, part, strict, terms in db.execute("""SELECT id,partition,strict_structure,terms
            FROM annotation_equation e WHERE NOT EXISTS (
                SELECT 1 FROM annotation_ec a WHERE a.equation_id=e.id)"""):
        gaps[rid] = (part, strict, json.loads(terms))
    exceptions = list(db.execute("""SELECT equation_id,ec,CASE WHEN scope_conflict
            THEN 'scope_conflict' ELSE 'unverified' END FROM annotation_lookup
            WHERE scope_conflict OR unverified_only ORDER BY 1,2"""))
    blocked = {rid for rid, in db.execute("""SELECT equation_id FROM annotation_lookup
            GROUP BY equation_id HAVING min(scope_conflict OR unverified_only)""")}
    if (len(gaps), len(blocked), len(exceptions)) != (37627, 7, 74):
        raise ValueError("Expected the original R6 EC cohorts")

    @lru_cache(None)
    def normalize(raw):
        return normalize_ec_reason(frozen, raw)

    notes, offers, targets = defaultdict(Counter), defaultdict(list), {}
    for rid, source, acc, packet in db.execute("""SELECT equation_id,source,accession,packet
            FROM annotation_source WHERE decision IN ('exact','verified_form','new_closed')"""):
        if rid not in gaps:
            continue
        if source == "Rhea":
            targets[acc] = rid
        labels = json.loads(packet)["ec"]
        if not labels:
            notes[rid]["source_without_ec"] += 1
        for raw in labels:
            notes[rid][normalize(raw)[1]] += 1
    for rid, raw in db.execute("""SELECT a.equation_id,e.ec FROM reaction_ec_evidence e
            JOIN annotation_alias a ON e.reaction_id=a.old_id"""):
        if rid in gaps:
            notes[rid][normalize(raw)[1]] += 1
    for rid, raw in db.execute("""SELECT a.equation_id,e.ec FROM generic_instance g
            JOIN annotation_alias a ON a.old_id=g.child_id LEFT JOIN generic_ec e USING(parent_id,child_id)
            UNION ALL SELECT a.equation_id,f.source_ec FROM fatty_instance f
            JOIN annotation_alias a ON a.old_id=f.equation_id"""):
        if rid in gaps and not raw:
            notes[rid]["parent_without_ec"] += 1
    swiss = _swiss(root, targets, notes, offers, normalize)
    graphs = dict(db.execute("SELECT id,smiles FROM annotation_compound"))
    _forms(db, gaps, graphs, offers)
    special = _rhea(root, targets, notes, offers, normalize)
    _templates(root, db, special, gaps, offers, notes, graphs, frozen)
    _models(root, db, gaps, graphs, normalize, notes, offers)
    db.execute("""CREATE TABLE r7_ec_exception(equation_id TEXT REFERENCES annotation_equation,
        ec TEXT NOT NULL, reason TEXT NOT NULL, PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""")
    db.executemany("INSERT INTO r7_ec_exception VALUES(?,?,?)", exceptions)
    db.execute("""CREATE TABLE r7_ec_decision(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
        reason TEXT NOT NULL, added_ec TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)))
        WITHOUT ROWID""")
    links, decisions = set(), []
    for rid in sorted(gaps.keys() | blocked):
        if rid in blocked:
            reason, valid = "scope_conflict", []
            notes[rid]["scope_conflict"] += 1
        else:
            reason, valid = _decision(rid, gaps[rid][0], offers[rid], notes[rid], normalize)
        links.update(valid)
        evidence = sorted(offers[rid], key=lambda row: row[:3])
        decisions.append((rid, reason, valid[0][1] if valid else "",
                          dump(dict(observations=notes[rid], comparisons=evidence))))
    db.executemany("INSERT INTO annotation_ec VALUES(?,?,?,?,?,?)", sorted(links))
    db.executemany("INSERT INTO r7_ec_decision VALUES(?,?,?,?)", decisions)
    counts = Counter(r[1] for r in decisions)
    return dict(no_label=len(gaps), only_conflicts=len(blocked), exceptions=len(exceptions),
                added=counts["added_lookup"], added_evidence=len(links), decisions=dict(counts),
                added_by_basis=dict(Counter(b for rid, b in {(r[0], r[2]) for r in links})),
                swiss=swiss, enzyme_sha256=_PINS["enzyme.dat"], rhea_sha256=_RDF_SHA)
