"""R18. Recheck missing ModelSEED drawings against the publisher's old-ID map.

An old-ID row is not a merger or proof of a structure. Keep the original
identifier, check the legacy external accession, source drawings and the
whole original column. Only link a separately witnessed, strict R17 column.
No EC, reaction bound, direction, GPR or structural replacement is inferred.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check, _rows, _snapshot
from .agd_ionic_sites import _validated
from .agd_original_forms import _ledger
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_replay_forms import _screen
from .agd_union_catalogue import _encode_key, _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump


_BASE = "var/reaction-integration/modelseed-2026/raw"
_ARCHIVE = "outputs/agd-source-domains-20261221/missing"
_SNAPSHOT = "d3afe63ecffbf7ee625e7a1b20b63ad3825919cb4fb020638fa57c98b644e250"
_ALIASES = "Provenance/Archived_Files/Compounds_Aliases.tsv"
_ALL = "Structures/All_ModelSEED_Structures.txt"
_PICK = "Structures/Pick_Reasons.txt"
_ABSENT = "Structures/AtomMappings/compounds_without_structure.txt"
_PINS = {
    _ALIASES: "5ea219d31f845b56a9c73353098cd0078762ce28105e8ad7e20a07d2a15e72eb",
    _ALL: "84eb7daebdba543855966d94738ac76b32e338c8e8accd5e4d50de25445d99f1",
    _PICK: "49177f1de74f5f965f810aa08d5e13126436c5349321be6e8ff5d95a59621c36",
    _ABSENT: "05ea76f6ab27bc8482de212338826a867bc3d9a069e53d75c558a2c4bbc716f5",
}
_FIELDS = ("name", "formula", "charge", "smiles", "inchikey", "aliases", "is_obsolete")
_SCHEMA = (
    """CREATE TABLE finite_missing(mid TEXT PRIMARY KEY REFERENCES recovery_missing,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE finite_missing_member(mid TEXT REFERENCES finite_missing,graph TEXT,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(mid,graph)) WITHOUT ROWID""",
    """CREATE TABLE finite_missing_parent(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE finite_missing_trial(parent TEXT REFERENCES finite_missing_parent,ordinal INTEGER,
        child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
        substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,ordinal),CHECK((child IS NOT NULL)=(decision='registered')),
        CHECK(child IS NULL OR child<>parent)) WITHOUT ROWID""",
)


def _inventory(root, ids):
    base, folder = root / _BASE, root / _ARCHIVE
    manifest = json.loads(_check(base / "snapshot.json", _SNAPSHOT).read_bytes())
    chemicals = {k: dict(zip(_FIELDS, values, strict=True)) for k, values in
                 _snapshot(base, manifest, "compound", _FIELDS).items()}
    rxns = _snapshot(base, manifest, "reaction", ("equation", "status", "is_obsolete"))
    files = {name: _check(folder / name, sha) for name, sha in _PINS.items()}
    aliases, drawings, picks = defaultdict(list), defaultdict(dict), defaultdict(list)
    wanted = set(ids)
    for row in _rows(files[_ALIASES], csv.QUOTE_NONE):
        before, after = row["Old MS ID"], row["MS ID"]
        if before in ids and before != after:
            aliases[before].append(row)
            if after:
                wanted.add(after)
    for row in _rows(files[_PICK], csv.QUOTE_NONE):
        if row["ID"] in wanted:
            picks[row["ID"]].append(row)
    with files[_ALL].open() as stream:
        for line in stream:
            key, _, rest = line.partition("\t")
            if key not in wanted:
                continue
            kind, stage, code, source, f, z, value = rest.rstrip("\n").split("\t")
            group = drawings[key, source, code, stage]
            if kind in group:
                raise ValueError("Repeated archived structural field: " + key)
            group[kind] = (value, f, z)
    archive = defaultdict(list)
    for (key, source, code, stage), group in drawings.items():
        if "SMILE" not in group:
            continue
        g, f, z = group["SMILE"]
        graph = checked(g, f, int(z)) if re.fullmatch(r"-?\d+", z) else None
        archive[key].append(dict(source=source, accession=code, stage=stage, smiles=g, formula=f,
                                 charge=z, graph=graph, inchikey=group.get("InChIKey", [""])[0]))
    return chemicals, rxns, aliases, archive, picks, set(files[_ABSENT].read_text().splitlines())


def _names(text):
    refs = defaultdict(set)
    for field in text.split("|"):
        key, _, values = field.partition(": ")
        if values:
            refs[key].update(values.split("; "))
    return refs


def _identity(old, new, links, proofs):
    """Do not turn a stale or split external mapping into a replacement."""
    if len({r["MS ID"] for r in links}) != 1:
        return "ambiguous_redirect"
    names = _names(new["aliases"])
    if old["name"] not in names["Name"]:
        return "legacy_name_not_attested"
    if not any(r["External ID"] in names[r["Source"]] or
               r["External ID"] in names["BiGG"] and
               r["External ID"] in _names(old["aliases"])["BiGG"] for r in links):
        return "external_id_not_retained"
    counts = r"\b(mono|di|tri|tetra|penta|hexa|hepta|octa|nona|deca)prenyl"
    if set(re.findall(counts, old["name"].lower())) - set(re.findall(counts, new["name"].lower())):
        return "named_prenyl_length_conflict"
    if len({r["source"] for r in proofs}) < 2:
        return "insufficient_archive_sources"
    return "supported_redirect"


def _inspect(code, spec, inventory):
    chemicals, _, aliases, archive, picks, absent = inventory
    original, links = chemicals[code], aliases[code]
    name, f, z, raw = spec
    if (raw or original["is_obsolete"] != "0" or original["smiles"] or original["inchikey"]
            or (original["name"], original["formula"], int(original["charge"])) != (name, f, z)):
        raise ValueError("Changed original missing compound: " + code)
    info = dict(accession=code, original=original, archived_aliases=links, unstructured=code in absent,
                selection=picks[code], attempts={})
    choices = {}
    for target in sorted({row["MS ID"] for row in links}):
        trial = info["attempts"][target] = {}
        row = chemicals.get(target)
        if not row or row["is_obsolete"] != "0":
            trial["decision"] = "retired_or_empty_target"
            continue
        trial["target"] = row
        if not row["smiles"] or not row["inchikey"]:
            trial["decision"] = "target_missing_identity"
            continue
        if (row["formula"], row["charge"]) != (f, str(z)):
            trial["decision"] = "composition_mismatch"
            continue
        g = checked(row["smiles"], f, z)
        if not g or Chem.MolToInchiKey(Chem.MolFromSmiles(g)) != row["inchikey"]:
            trial["decision"] = "incomplete_target_or_key"
            continue
        proofs = [r for r in archive[target] if (r["graph"], r["formula"], r["charge"], r["inchikey"])
                  == (g, f, str(z), row["inchikey"])]
        decision = _screen(spec, g, True) or _identity(original, row, links, proofs)
        trial.update(decision=decision, proofs=proofs)
        choices[g] = dict(decision=decision, source="ModelSEED", accession=target, proofs=proofs)
    # No preferred drawing was selected by the publisher. Keep all strict
    # variants separately, even if they share the same full InChIKey.
    for record in archive[code]:
        graph = record["graph"]
        if graph and (record["formula"], record["charge"]) == (f, str(z)):
            choices.setdefault(graph, dict(decision="unselected_original", source="ModelSEED",
                                          accession=code, proofs=[]))["proofs"].append(record)
    if archive[code]:
        info["original_drawings"] = archive[code]
    if len(choices) > 1:
        for item in choices.values():
            item["decision"] = "competing_drawings"
    reasons = {item["decision"] for item in choices.values()} or {
        x["decision"] for x in info["attempts"].values()}
    decision = (next(iter(reasons)) if len(reasons) == 1 else
                "multiple_unverified_targets" if reasons else "no_archived_redirect_or_structure")
    return decision, info, choices


def _replay(source, slots, choices, specs, inventory):
    """Read the original unnormalized equation. Only validated, reversible
    per-atom form changes may reconcile its fixed participants and protons.
    """
    chemicals, rxns = inventory[:2]
    written, parse_issue = _parse(source["equation"], "history")
    problem, left = _typed_terms(source)
    if (source["source"] != "ModelSEED" or source.get("projection") or _scope(source)
            or source["status"] != "OK" or problem or parse_issue or written != source["terms"]
            or rxns.get(source["id"]) != (source["equation"], "OK", "0")):
        return "unconfirmed_parent_original", {}
    if not choices.keys() <= {m for m, k, q in left}:
        return "missing_source_slot", {}
    compounds = {m: (g, *specs[m][1:3]) for m, k, q, g in slots}
    for cid, _, _ in left:
        row = chemicals.get(cid)
        if not row or row["is_obsolete"] != "0":
            return "obsolete_source_participant", dict(code=cid)
        f, z = row["formula"], int(row["charge"])
        if cid in choices:
            graph = choices[cid]
            if checked(graph, f, z) != graph:
                return "parent_replacement_mismatch", dict(code=cid)
        else:
            mol = _validated((row["smiles"], f, z), False)
            if not mol or not row["inchikey"] or Chem.MolToInchiKey(mol) != row["inchikey"]:
                return "unverified_fixed_identity", dict(code=cid)
            graph = Chem.MolToSmiles(mol)
        compounds[cid] = graph, f, z
    result, proof = _ledger(left, [(m, k, Fraction(q)) for m, k, q, g in slots], compounds)
    if result == "verified_column":
        # An actual missing slot must be identical and retain its source ID;
        # reversible form proofs apply only to the other, fixed participants.
        for item in proof["slots"]:
            cid, mid = item["mid"], item["target"]
            if cid in choices and choices[cid] != compounds[mid][0]:
                return "wrong_missing_slot", proof
    return result, dict(proof, source_drawings={cid: compounds[cid] for cid, _, _ in left})



def _signed_terms(packet, redirects):
    """Replace only the historical ID. Preserve every side, role and coefficient."""
    return sorted((redirects.get(cid, cid), str(role), Fraction(q)) for cid, role, q in packet["terms"])


def _original_only(db, slots, redirects, key, proof, inventory, read):
    """A missing strict key may already have a separately curated ionic form.

    Require a second current publisher equation written with the redirected
    accession. Keep its former ionic target and independent non-SEED evidence
    explicitly separate from the new signed column.
    """
    if len(redirects) != 1 or proof["partition"] != "metabolic":
        return "no_registered_column"
    old, new = next(iter(redirects.items()))
    parents = [r["packet"] for r in proof["parent_originals"] if r["decision"] == "verified_column"]
    if len(parents) != 1 or not re.fullmatch(r"cpd[0-9]+", new):
        return "ambiguous_parent"
    parent = parents[0]
    if sum(c == old for c, k, q in parent["terms"]) != 1:
        return "repeated_slot"
    _, rxns = inventory[:2]
    witnesses = []
    for sid, raw, rid in db.execute("""SELECT accession,packet,equation_id FROM annotation_source
            WHERE source='ModelSEED' AND decision='verified_form' AND instr(packet,?) ORDER BY 1""", (new,)):
        packet = json.loads(raw)
        if (sid == parent["id"] or packet["id"] != sid or packet["source"] != "ModelSEED"
                or _signed_terms(packet, {}) != _signed_terms(parent, redirects)
                or rxns.get(sid) != (packet["equation"], "OK", "0")
                or _parse(packet["equation"], "history") != (packet["terms"], "")
                or _original(packet, key, read) != "exact_column"):
            continue
        links = {ns: sorted(set(parent["refs"].get(ns, ())) & set(packet["refs"].get(ns, ())))
                 for ns in ("KEGG", "MetaCyc")}
        if not all(links.values()):
            continue
        forms = []
        for target, ns, code, record in db.execute("""SELECT s.equation_id,s.source,s.accession,s.packet
                FROM annotation_source s JOIN replay_equation r ON r.id=s.equation_id
                WHERE r.strict_structure AND r.partition='metabolic' AND
                (s.equation_id=? OR s.source IN ('KEGG','MetaCyc') AND s.decision='verified_form')
                ORDER BY 1,2,3""", (rid,)):
            if target != rid and code not in links.get(ns, ()):
                continue
            linked = json.loads(record)
            issue, source_terms = _typed_terms(linked)
            if (issue or _scope(linked) or linked.get("projection")
                    or (linked["source"], linked["id"]) != (ns, code)
                    or any(not read(ns, m) for m, k, q in source_terms)):
                continue
            native, stored = db.execute("SELECT terms,chemical_key FROM replay_equation WHERE id=?",
                                        (target,)).fetchone()
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(native)]
            compounds = {m: (g, f, z) for m, g, f, z in db.execute("""
                SELECT id,smiles,formula,charge FROM witness_compound WHERE id IN
                (SELECT mid FROM annotation_term WHERE equation_id=?)""", (target,))}
            compounds.update({m: (g, *db.execute("SELECT formula,charge FROM witness_compound WHERE id=?",
                                                 (m,)).fetchone()) for m, k, q, g in slots})
            other = signature([(compounds[m][0], k, q) for m, k, q in terms])
            if not other or other == key or _encode_key(other) != stored:
                continue
            status, ledger = _ledger([(m, k, Fraction(q)) for m, k, q, g in slots], terms, compounds)
            if status != "verified_column":
                continue
            compounds.update({m: read(ns, m) for m, _, _ in source_terms})
            linked_status, linked_ledger = _ledger(source_terms, terms, compounds)
            if linked_status != "verified_column":
                continue
            receipts = []
            for src, acc, text in db.execute("""SELECT source,accession,packet FROM annotation_source
                    WHERE equation_id=? AND source!='ModelSEED' ORDER BY 1,2""", (target,)):
                item = json.loads(text)
                if _original(item, other, read) == "exact_column":
                    receipts.append(dict(source=src, accession=acc, equation=item["equation"], terms=item["terms"]))
            forms.append(dict(target=target, via=ns + ":" + code, chemical_key=stored,
                              exact=False, ledger=ledger, linked_packet=linked,
                              linked_ledger=linked_ledger, originals=receipts))
        if any(r["target"] == rid for r in forms) and any(r["originals"] for r in forms):
            witnesses.append(dict(source="ModelSEED", accession=sid, equation=packet["equation"],
                                  terms=packet["terms"], packet=packet, shared_links=links,
                                  ionic_forms=forms, redirected=redirects))
    proof["originals"] = witnesses
    return "verified_original" if len(witnesses) == 1 else "no_unique_independent_original"


def _primary_form(packet, terms, compounds, read):
    """Recompute a linked primary down to its signed slots before using an MNX copy."""
    source = packet["source"]
    if (source != "KEGG" or _scope(packet) or packet.get("projection")
            or packet.get("selected") != "rest" or not packet.get("receipt")
            or packet.get("source_equations", {}).get("rest") != packet["equation"]
            or _parse(packet["equation"], "rest") != (packet["terms"], "")):
        return None
    issue, left = _typed_terms(packet)
    if issue or any(not read(source, cid) for cid, _, _ in left):
        return None
    merged = dict(compounds)
    merged.update({cid: read(source, cid) for cid, _, _ in left})
    outcome, ledger = _ledger(left, terms, merged)
    if outcome == "verified_column":
        return dict(source=source, accession=packet["id"], packet=packet, ledger=ledger)


def _independent(originals, forms):
    """A ModelSEED accession relayed by another namespace is not independent."""
    for item in originals:
        if item["source"] not in {"ModelSEED", "MNX"}:
            return True
        if item["source"] == "MNX" and any(
                item.get("preferred") == "keggR:" + ref["accession"]
                and item["accession"] in ref["packet"].get("refs", {}).get("MNX", ()) for ref in forms):
            return True
    return False


def _trial(db, parent, partition, terms, changes, members, state):
    specs, inventory, lookup, read, codes = state
    slots = [[m, k, q, changes.get(m, specs[m][3])] for m, k, q in terms]
    proof = dict(terms=slots, original_terms=terms, partition=partition, annotation_transfer=False,
                 parent_originals=[], originals=[], rejected_originals=[])
    key = signature([(g, k, Fraction(q)) for m, k, q, g in slots])
    if (not key or any(checked(g, *specs[m][1:3]) != g for m, k, q, g in slots)
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q, g in slots])):
        return "incomplete_or_unbalanced", None, proof
    digest = _encode_key(key)
    target = lookup.get(digest)
    proof.update(chemical_key=digest, target=target[0] if target else None)
    issues = {m: members[m][g]["decision"] for m, g in changes.items()
              if members[m][g]["decision"] != "supported_redirect"}
    if issues:
        return "unresolved_identity", None, dict(proof, issues=issues)
    source_ids = {codes[m]: g for m, g in changes.items()}
    origins = set()
    for ns, acc, raw in db.execute("""SELECT source,accession,packet FROM annotation_origin
            JOIN annotation_source USING(source,accession) WHERE prior_id=? ORDER BY 1,2""", (parent,)):
        origins.add((ns, acc))
        if ns != "ModelSEED":
            continue
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (ns, acc):
            raise ValueError("Parent original ID conflict: " + acc)
        decision, record = _replay(packet, slots, source_ids, specs, inventory)
        proof["parent_originals"].append(dict(accession=acc, decision=decision, packet=packet, proof=record))
    if not any(r["decision"] == "verified_column" for r in proof["parent_originals"]):
        return "no_matching_parent_original", None, proof
    if not target:
        redirects = {codes[m]: members[m][g]["accession"] for m, g in changes.items()}
        return _original_only(db, slots, redirects, key, proof, inventory, read), None, proof
    child, part, native = target
    destination = [[m, k, q, specs[m][3]] for m, k, q in json.loads(native)]
    proof["target_terms"] = destination
    proof["primary_forms"] = []
    if (parent == child or partition != part
            or key != signature([(g, k, Fraction(q)) for m, k, q, g in destination])
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q, g in destination])
            or any(checked(g, *specs[m][1:3]) != g for m, k, q, g in destination)):
        return "target_conflict", None, proof
    for ns, acc, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
            WHERE equation_id=? ORDER BY source,accession""", (child,)):
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (ns, acc):
            raise ValueError("Child original ID conflict: " + acc)
        reason = ("parent_accession" if (ns, acc) in origins or parent in packet.get("prior_targets", [])
                  else _original(packet, key, read))
        if reason == "exact_column":
            proof["originals"].append(dict(source=ns, accession=acc, equation=packet["equation"],
                                           terms=packet["terms"], preferred=packet.get("preferred")))
        else:
            if ns == "KEGG" and reason == "different_column":
                target_terms = [(m, k, Fraction(q)) for m, k, q, _ in destination]
                compounds = {m: (g, *specs[m][1:3]) for m, k, q, g in destination}
                if evidence := _primary_form(packet, target_terms, compounds, read):
                    proof["primary_forms"].append(evidence)
            proof["rejected_originals"].append(dict(source=ns, accession=acc, reason=reason))
    if not _independent(proof["originals"], proof["primary_forms"]):
        return "no_independent_target_original", None, proof
    return "registered", child, proof


def audit(root, db):
    """Audit the R17 cohort and store only evidence, not catalogue rows."""
    codes = {m: json.loads(raw)["accession"] for m, raw in db.execute("""
        SELECT mid,detail FROM recovery_missing WHERE decision='no_original_graph_or_key'
        AND json_extract(detail,'$.source')='ModelSEED' ORDER BY mid""")}
    if len(codes) != 610 or len(set(codes.values())) != len(codes):
        raise ValueError("Incomplete R17 no-key cohort")
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM witness_compound")}
    weak = dict(db.execute("SELECT mid,reason FROM expansion_molecule"))
    lookup = {}
    for key, rid, part, raw in db.execute("""
            SELECT chemical_key,id,partition,terms FROM replay_equation WHERE strict_structure"""):
        if key in lookup:
            raise ValueError("Nonunique strict column: " + key)
        lookup[key] = rid, part, raw
    for sql in _SCHEMA:
        db.execute(sql)
    molecules, member_counts, parents, trials = Counter(), Counter(), Counter(), Counter()
    covered, children, members = set(), set(), {}
    with rdBase.BlockLogs():
        inventory = _inventory(Path(root), set(codes.values()))
        state = specs, inventory, lookup, _source_reader(db, {}), codes
        for mid, code in codes.items():
            decision, info, choices = _inspect(code, specs[mid], inventory)
            members[mid] = choices
            molecules[decision] += 1
            db.execute("INSERT INTO finite_missing VALUES(?,?,?)", (mid, decision, dump(info)))
            for graph, item in sorted(choices.items()):
                member_counts[item["decision"]] += 1
                db.execute("INSERT INTO finite_missing_member VALUES(?,?,?,?)",
                           (mid, graph, item["decision"], dump(item)))
        for parent, part, raw, status in db.execute("""SELECT e.id,e.partition,e.terms,o.structure
                FROM replay_equation e JOIN original_outcome o USING(id)
                WHERE e.id IN (SELECT equation_id FROM annotation_term JOIN finite_missing USING(mid))
                ORDER BY e.id"""):
            terms = json.loads(raw)
            active = sorted({m for m, _, _ in terms if m in members})
            if not active or status != "missing_required_evidence":
                raise ValueError("Changed R17 missing-graph parent: " + parent)
            covered.update(active)
            missing = [m for m in active if not members[m]]
            others = {m: weak[m] for m, _, _ in terms if m not in members and m in weak}
            rows = []
            if missing:
                decision = "no_source_drawing"
            elif others:
                decision = "other_unverified_participant"
            else:
                for ordinal, assignment in enumerate(product(*(sorted(members[m]) for m in active))):
                    changes = dict(zip(active, assignment, strict=True))
                    reason, child, proof = _trial(db, parent, part, terms, changes, members, state)
                    trials[reason] += 1
                    rows.append((parent, ordinal, child, reason, dump(changes), dump(proof)))
                    if child:
                        children.add(child)
                if len(rows) > 1 and any(row[2] for row in rows):
                    raise ValueError("Ambiguous missing-member registration: " + parent)
                reasons = {r[3] for r in rows}
                decision = next(iter(reasons)) if len(reasons) == 1 else "multiple_rejections"
            info = dict(original_terms=terms, affected=active, missing=missing,
                        other_blockers=others, attempts=len(rows), partition=part)
            parents[decision] += 1
            db.execute("INSERT INTO finite_missing_parent VALUES(?,?,?)", (parent, decision, dump(info)))
            db.executemany("INSERT INTO finite_missing_trial VALUES(?,?,?,?,?,?)", rows)
    if db.execute("""SELECT json_extract(detail,'$.chemical_key') FROM finite_missing_trial
            WHERE decision='verified_original' GROUP BY 1 HAVING count(*)>1""").fetchone():
        raise ValueError("Nonunique original drawing")
    if covered != codes.keys() or sum(parents.values()) != 779:
        raise ValueError("Incomplete R17 original-equation review")
    return dict(molecules=sum(molecules.values()), decisions=dict(molecules), members=dict(member_counts),
                parents=sum(parents.values()), parent_decisions=dict(parents), trials=dict(trials),
                registered=trials["registered"], verified_original=trials["verified_original"], unique_children=len(children),
                sha256=dict(_PINS, snapshot=_SNAPSHOT))
