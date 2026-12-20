"""Read-only discrepancy audit for a pinned sample of chemical labels.

A conflicting *complete column* does not exclude secondary chemistry.
No AGD identifier selects a verdict; a trace record fixes only what to check.
"""
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from . import agd_direct_scope as direct
from .agd_domain_authority import _fields
from .agd_ec_evidence import _edges
from .agd_formula_join import balance
from .agd_source_resolution import _source


_DIR = "outputs/agd-relative-series-20261221/conflicts/"
_PIN = "c81174a7ea7c32ae6381c8ad8d68488e59cc0bbd56e42f9a3b5cc6feaba01ae0"


def _archive(root):
    manifest = json.loads(direct._read(root, _DIR + "evidence-manifest.json", _PIN))
    pins = {_DIR + "evidence-manifest.json": _PIN}
    blobs = {}
    for name, meta in manifest["sources"].items():
        receipt = meta["receipt"]
        actual = json.loads(direct._read(root, _DIR + receipt, meta["receipt_sha256"]))
        expected = {k: v for k, v in meta.items() if k not in {"receipt", "receipt_sha256"}}
        if actual != expected or actual["status"] != 200 or actual["url"] != actual["final"]:
            raise ValueError("Source receipt changed: " + receipt)
        pins[_DIR + receipt] = meta["receipt_sha256"]
        pins[_DIR + name] = actual["sha256"]
        blobs[name] = direct._read(root, _DIR + name, actual["sha256"]).decode()
    for name, digest in manifest["sha256"].items():
        pins[_DIR + name] = digest
        blobs[name] = direct._read(root, _DIR + name, digest).decode()
    trace = json.loads(blobs["annotation-trace.json"])
    if len(trace["records"]) != manifest["records"]:
        raise ValueError("Incomplete review set")
    expected = {k: direct._PINS_EXTRA[k] for k in (direct._ENZYME, direct._AUDIT_FILE, direct._RDF_FILE)}
    if trace["pins"] != expected:
        raise ValueError("Changed canonical releases")
    text = direct._read(root, direct._ENZYME, expected[direct._ENZYME]).decode()
    for ec, entry in trace["enzyme"].items():
        if text.partition("ID   " + ec + "\n")[2].partition("//")[0].partition("DR   ")[0] != entry:
            raise ValueError("Changed ENZYME record: " + ec)
    return trace, text, blobs, {**pins, **expected}


def _rhea(root, db, trace, blobs):
    """Check only the hierarchy induced by the archived masters, in all four directions."""
    sources, links, kegg = {}, [], {}
    for parent, child, sign in _edges(root):
        if all(x["master_id"] in trace["rhea"] for x in (parent, child)):
            links.append(dict(parent=parent["master_id"], child=child["master_id"], sign=sign,
                              child_aliases=child["direction_aliases"], parent_aliases=parent["direction_aliases"]))

    def order(x):
        return x["child"], x["parent"]

    if sorted(links, key=order) != sorted(trace["relations"], key=order):
        raise ValueError("Changed subclass relations")
    for code, packet in trace["rhea"].items():
        raw, = db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                          (code,)).fetchone()
        src = _source(root, code)
        if (json.loads(raw) != packet or src["master_id"] != code or packet["id"] != code
                or src["rhea_status"] != packet["status"] or src["equation"] != packet["equation"]
                or src["direction_aliases"] != packet["direction_aliases"] or set(src["ec"]) != set(packet["ec"])):
            raise ValueError("Rhea master changed: " + code)
        if src["rhea_status"] != "Approved":
            continue
        if src["complete_structure"]:
            graphs = {}
            for term in src["participants"]:
                key = term["accession"]
                graph, = db.execute("SELECT graph FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                                    (key,)).fetchone()
                if not graph or direct._strict(graph, term["formula"], term["charge"], term["inchikey"]) != graph:
                    raise ValueError("Changed Rhea participant graph: " + key)
                graphs[key] = graph
            src = dict(src, participants=[dict(t, graph=graphs[t["accession"]]) for t in src["participants"]])
        sources[code] = src
        for rid in packet["refs"].get("KEGG", []):
            row, = _fields(blobs[rid + ".txt"])
            if (row["ENTRY"].split() != [rid, "Reaction"]
                    or set(row["ENZYME"].split()) != set(src["ec"])
                    or not set(row["DBLINKS"].split()) & set(src["direction_aliases"])):
                raise ValueError("Rhea/KEGG cross-link changed: " + rid)
            kegg[code] = dict(id=rid, equation=row["EQUATION"], comment=row.get("COMMENT", ""))
    return sources, kegg


def _verify(db, rid, entry, definitions):
    ec, parts = entry["scrutinized_ec"], entry["components"]
    terms, strict = db.execute("SELECT terms,strict_structure FROM replay_equation WHERE id=?", (rid,)).fetchone()
    if (not strict or json.loads(terms) != [[p["mid"], p["role"], p["q"]] for p in parts]
            or balance([(p["formula"], p["charge"], Fraction(p["q"])) for p in parts])):
        raise ValueError("Changed chemical column: " + rid)
    for p in parts:
        fields = db.execute("SELECT name,formula,charge,smiles FROM acid_active_compound WHERE id=?",
                            (p["mid"],)).fetchone()
        if fields and fields[0] != p["name"] and not db.execute("""SELECT 1 FROM paired_display
                WHERE mid=? AND previous_name=? AND name=? AND json_extract(detail,'$.graph')=?""",
                (p["mid"], p["name"], fields[0], p["smiles"])).fetchone():
            raise ValueError("Unverified change of display name: " + p["mid"])
        if (not fields or list(fields[1:]) != [p[k] for k in ("formula", "charge", "smiles")]
                or direct._strict(p["smiles"], p["formula"], p["charge"], p["inchikey"]) != p["smiles"]):
            raise ValueError("Changed compound: " + p["mid"])
    labels = [dict(basis=a, source=b, raw_ec=c, normalization=d) for a, b, c, d in db.execute("""
        SELECT basis,source_id,raw_ec,normalization FROM annotation_ec
        WHERE equation_id=? AND ec=? ORDER BY basis,source_id,raw_ec""", (rid, ec))]
    origin = [dict(source=a, id=b, raw_ec=json.loads(c), equation=d) for a, b, c, d in db.execute("""
        SELECT source,accession,json_extract(packet,'$.ec'),json_extract(packet,'$.equation')
        FROM annotation_origin JOIN annotation_source USING(source,accession)
        WHERE prior_id=? ORDER BY source,accession""", (rid,))]
    decision, raw = db.execute("SELECT decision,detail FROM reconcile_ec WHERE equation_id=? AND ec=?",
                               (rid, ec)).fetchone()
    if (entry["origin"] != origin or entry["annotation_ec"] != labels or decision != entry["reconcile_decision"]
            or json.loads(raw).get("checks", []) != entry["checks"]):
        raise ValueError("Changed attribution: " + rid)
    transfers, current = [], []
    for label in labels:
        old, basis = label["raw_ec"], label["basis"]
        if direct._resolve(definitions, old) != (ec, label["normalization"]):
            raise ValueError("EC normalization changed: " + old)
        if not basis.startswith("source_"):
            continue  # Own and frozen rows are copies, not independent witnesses.
        family, key = label["source"].split(":", 1)
        raw, link, target = db.execute("""
            SELECT packet,decision,equation_id FROM annotation_source WHERE source=? AND accession=?""",
                                       (family, key)).fetchone()
        obj = json.loads(raw)
        if (target != rid or basis != "source_" + link or old not in obj["ec"]
                or (obj["source"], obj["id"]) != (family, key)):
            raise ValueError("Broken raw EC link: " + label["source"])
        (current if old == ec else transfers).append(label)
    if not current and not transfers:
        raise ValueError("Missing source attribution: " + rid)
    active = [dict(ec=k, ready=bool(ok), basis=base) for k, ok, base in db.execute("""
        SELECT ec,ez_ready,evidence FROM annotation_lookup WHERE equation_id=? ORDER BY ec""", (rid,))]
    return dict(current_sources=current, transferred_sources=transfers, transfer_only=not current,
                lookup=active, lookup_changed=active != entry["lookup"],
                annotation_present=any(x["ec"] == ec for x in active))


def _orientation(parts, source):
    """No rescaling, compartment collapse or proton adjustment."""
    if not source["complete_structure"] or not source["source_balance"] or source["source_parse_issues"]:
        return 0
    if source["known_source_locations"] or source["source_transport"]:
        return 0
    expected = Counter((t["graph"], t["inchikey"], t["formula"], int(t["charge"]), 0, Fraction(t["signed_coefficient"]))
                       for t in source["participants"])
    for sign in (1, -1):
        actual = Counter((p["smiles"], p["inchikey"], p["formula"], p["charge"], p["role"], sign * Fraction(p["q"]))
                         for p in parts)
        if actual == expected:
            return sign
    return 0


def _sabio(blobs, entry):
    links, parts = [], entry["components"]
    for source in entry["origin"]:
        if source["source"] != "SABIO-RK":
            continue
        name = f"sabio-reaction-{source['id']}.json"
        row = json.loads(blobs[name])["data"]
        if str(row["id"]) != source["id"]:
            raise ValueError("Wrong SABIO reaction")
        terms = []
        for t in row["compound_in_reaction"]:
            key = t["compound_id"]
            path = f"sabio-compound-{key}.json"
            if path not in blobs:
                continue
            c = json.loads(blobs[path])["data"]
            if key != c["id"]:
                raise ValueError("Wrong SABIO compound")
            keys = [Chem.InchiToInchiKey(x) for x in c["inchi"]]
            candidates = [p["mid"] for p in parts if any(k and p["inchikey"][:-1] == k[:-1] for k in keys)]
            terms.append(dict(compound=key, name=c["name"], source_keys=keys,
                              agd_same_key_excluding_charge_layer=candidates))
        links.append(dict(source=name, equation=row["reaction_equation"], compounds=terms))
    if entry["sabio_original"] != links:
        raise ValueError("Changed SABIO links")
    return links


def _oxygen(parts, main, notes, links, blobs):
    """An explicit in-vitro oxygen clause, the full unchanged pair, and the assay-side equation."""
    if ("Molecular oxygen can replace fumarate in vitro." not in notes
            or len(parts) != 4 or len(main["participants"]) != 4 or any(t["role"] for t in parts)):
        return False
    omitted = {(t["name"], t["signed_coefficient"]) for t in main["participants"]
               if t["name"] in ("fumarate", "succinate")}
    if omitted != {("fumarate", "-1"), ("succinate", "1")}:
        return False
    fixed = {(t["inchikey"], Fraction(t["signed_coefficient"])) for t in main["participants"]
             if t["name"] not in {"fumarate", "succinate"}}
    for sign in (1, -1):
        if {(p["smiles"], sign * Fraction(p["q"])) for p in parts if p["smiles"] in {"O=O", "OO"}} != {
                ("O=O", -1), ("OO", 1)}:
            continue
        actual = {(p["inchikey"], sign * Fraction(p["q"])): p["mid"] for p in parts
                  if p["smiles"] not in {"O=O", "OO"}}
        if set(actual) != fixed or len(fixed) != 2:
            continue
        for link in links:
            row = json.loads(blobs[link["source"]])["data"]
            linked = {c["compound"]: c["agd_same_key_excluding_charge_layer"] for c in link["compounds"]}
            expected = Counter()
            for t in row["compound_in_reaction"]:
                q = Fraction(t["stoch_value"]) * {"Product": 1, "Substrate": -1}[t["role"]]
                mids = linked.get(t["compound_id"], [])
                if len(mids) == 1:
                    expected[mids[0], q] += 1
                else:
                    expected[t["compound_name"], q] += 1
            required = Counter((mid, q) for (_, q), mid in actual.items())
            required.update([("O2", -1), ("H2O2", 1)])
            if expected == required:
                return True
    return False


def _range_check(fixed, generic):
    """Narrowly compare KEGG's two-sided n slots with a single different product."""
    match = re.fullmatch(r"multistep-reaction \(n = (\d+)-(\d+)\)", generic["comment"])
    if not match:
        return None

    def parse(equation):
        result = {}
        for sign, side in zip((-1, 1), equation.split(" <=> "), strict=True):
            for token in side.split(" + "):
                m = re.fullmatch(r"(?:(n|[1-9]\d*) )?(C\d{5})", token)
                if not m or m[2] in result:
                    return {}
                result[m[2]] = sign, m[1] or "1"
        return result

    a, b = parse(fixed["equation"]), parse(generic["equation"])
    slots = {k: v[0] for k, v in b.items() if v[1] == "n"}
    if (len(a) != 4 or len(b) != 4 or len(slots) != 2 or set(slots.values()) != {1, -1}
            or any(k not in a or a[k][0] != sign or not a[k][1].isdigit() for k, sign in slots.items())):
        return None
    common = (a.keys() & b.keys()) - slots.keys()
    values = {int(a[k][1]) for k in slots}
    if (len(values) != 1 or len(common) != 1 or any(a[k] != (-1, "1") or a[k] != b[k] for k in common)
            or any(a[k] != (1, "1") for k in a.keys() - b.keys())
            or any(b[k] != (1, "1") for k in b.keys() - a.keys())):
        return None
    lo, hi = map(int, match.groups())
    if not 0 < lo <= hi:
        raise ValueError("Malformed repeat interval")
    n, = values
    return dict(n=n, limits=[lo, hi], in_range=lo <= n <= hi, slots=slots, specific=fixed, generic=generic)


def _repeat_terms(specific, generic, n):
    def terms(record, variable):
        slots = []
        for t in record["participants"]:
            if t["side"] == "right" and t["coefficient"] == "1":
                if variable != (not t["inchikey"] and t["accession"].startswith("POLYMER:")):
                    return []
                continue
            q = str(n) if variable and t["coefficient"] == "N" else t["coefficient"]
            slots.append((t["side"], q, t["accession"], t["inchikey"]))
        return sorted(slots)

    a, b = terms(specific, False), terms(generic, True)
    return len(a) == 3 and a == b and Counter(t["coefficient"] for t in generic["participants"]) == {
        "1": 2, "N": 2}


def _other_paths(exact, relations, sources, kegg, clauses, notes):
    """Return explicit other acceptor scopes, preserving direct versus ancestor evidence."""
    results = []
    todo = [[code] for code in exact]
    while todo:
        path = todo.pop()
        code = path[-1]
        for edge in relations:
            if edge["child"] == code and edge["parent"] in sources:
                if edge["parent"] in path:
                    raise ValueError("Cycle in Rhea masters")
                todo.append(path + [edge["parent"]])
        if code not in kegg:
            continue
        for label in sources[code]["ec"]:
            eq = sources[code]["equation"]
            pattern = rf"\(EC {re.escape(label)}\) uses ([a-z]+) as electron acceptor\."
            note = re.search(pattern, notes)
            if (note and eq in clauses.get(label, ()) and " + a " + note[1] + " = " in eq):
                results.append(dict(path=path, alternate_ec=label, note=note[0], equation=eq,
                                    kegg=kegg[code], explicit_on_child=label in sources[path[0]]["ec"]))
    return results


def _disjoint(main, actual):
    """Counterevidence to identical columns, never to possible secondary activity."""
    keys = [{t["inchikey"] for t in obj["participants"]} for obj in (main, actual)]
    return all(keys) and keys[0].isdisjoint(keys[1]) and main["complete_structure"] and actual["complete_structure"]


def collect(root, db):
    """Return {(equation_id, ec): (finding, evidence)}, summary. Read-only."""
    root = Path(root)
    trace, text, blobs, pins = _archive(root)
    with rdBase.BlockLogs():
        sources, kegg = _rhea(root, db, trace, blobs)
    definitions, clauses, notes = direct._definitions(text), direct._clauses(text), dict(direct._notes(text))
    results = {}
    with rdBase.BlockLogs():
        for rid, entry in trace["records"].items():
            ec, parts = entry["scrutinized_ec"], entry["components"]
            report = _verify(db, rid, entry, definitions)
            sabio = _sabio(blobs, entry)
            linked = [t["id"] for t in entry["origin"] if t["source"] == "Rhea" and t["id"] in sources]
            exact = {code: sign for code in linked if (sign := _orientation(parts, sources[code]))}
            main, = [code for code in kegg if ec in sources[code]["ec"]
                     and sources[code]["equation"] in clauses.get(ec, ())]
            ref = sources[main]
            other = _other_paths(exact, trace["relations"], sources, kegg, clauses, notes[ec])
            disjoint = [code for code in exact if code in kegg and _disjoint(ref, sources[code])]
            report.update(scrutinized_ec=ec, origin=entry["origin"], components=parts,
                          sabio_compound_links=sabio, current_clause=ref["equation"],
                          primary_rhea=main, primary_kegg=kegg[main], exact_signed_rhea=exact,
                          previous_decision=entry["reconcile_decision"], previous_checks=entry["checks"],
                          disjoint_rhea=disjoint, other_acceptor_paths=other,
                          annotation_changed=False, excludes_secondary_activity=False,
                          archive_sha256=_PIN)
            if main in exact:
                state = "main_equation"
            elif _oxygen(parts, ref, notes[ec], sabio, blobs):
                state = "in_vitro_substitution"
                report["comment"] = "Molecular oxygen can replace fumarate in vitro."
            elif disjoint:
                state = "disjoint_equation"
            elif other:
                state = ("different_acceptor_direct" if any(x["explicit_on_child"] for x in other)
                         else "different_acceptor_ancestor")
            elif report["transfer_only"]:
                state = "transfer_only_unconfirmed"
            else:
                state = "current_unconfirmed"
            results[rid, ec] = state, report
            if state != "main_equation":
                continue
            for code, packet in kegg.items():
                proof = _range_check(kegg[main], packet)
                if not proof or not _repeat_terms(ref, sources[code], proof["n"]):
                    continue
                for other_ec in sources[code]["ec"]:
                    if sources[code]["equation"] not in clauses.get(other_ec, ()):
                        continue
                    if (rid, other_ec) in results:
                        raise ValueError("Duplicate review key")
                    verdict = "inside_source_range_only" if proof["in_range"] else "outside_source_range"
                    detail = dict(registered_main_ec=ec, registered_rhea=main, scrutinized_ec=other_ec,
                                  generic_rhea=code, repeat_check=proof, archive_sha256=_PIN,
                                  annotation_present=any(x["ec"] == other_ec for x in report["lookup"]),
                                  excludes_secondary_activity=False, annotation_changed=False)
                    results[rid, other_ec] = verdict, detail
    counts = Counter(state for state, proof in results.values())
    return results, dict(records=len(trace["records"]), checks=len(results), decisions=dict(counts),
                         transfer_only=sum(x.get("transfer_only", False) for _, x in results.values()),
                         input_sha256=pins, annotation_changes=0)
