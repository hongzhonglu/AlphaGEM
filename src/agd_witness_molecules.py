"""R15: verify individual drawings separately from source-scoped, signed whole columns."""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import rdBase

from .agd_expand_stereo import refines
from .agd_expand_witness import stereo_conflict
from .agd_formula_join import balance, signature
from .agd_ionic_assignments import _signature
from .agd_position_columns import positions
from .agd_reconcile_registry import _from_sdf, _metacyc
from .agd_recovery_labels import _archive_molecule
from .agd_replay_ec import _key
from .agd_replay_forms import _screen
from .agd_union_catalogue import _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump


_TABLE = """CREATE TABLE witness_molecule_trial(
    parent TEXT,ordinal INTEGER,assignment_id TEXT NOT NULL REFERENCES replay_assignment,
    decision TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,ordinal),
    FOREIGN KEY(parent,ordinal) REFERENCES replay_origin) WITHOUT ROWID"""


def _column(packet, code):
    """Check the publisher's history against its source-specific MNX copy, not a normalized MNXR."""
    versions = packet.get("source_equations", {})
    if (packet["source"] != "MetaCyc" or packet["id"] != code or _scope(packet)
            or packet.get("projection") or packet.get("selected") != "history"
            or not versions.get("xref") or versions.get("history") != packet["equation"]):
        return None
    original, issue = _parse(packet["equation"], "history")
    other, problem = _parse(versions["xref"], "xref")
    if issue or problem or original != packet["terms"] or "kegg" in versions["xref"].lower():
        return None
    first, terms = _typed_terms(packet)
    second, reference = _typed_terms(dict(terms=other))
    if first or second or not signature(terms) or signature(terms) != signature(reference):
        return None
    return terms


def _sdf_site(spec, graph, item, packet, blocks, archived):
    """Re-read a unique directly linked MetaCyc frame. A drawing alone is not an equation."""
    name, formula, charge, old = spec
    code = item["accession"]
    if (not any(link["direct"] and link["source"] == "MetaCyc" and link["accession"] == code
                for link in item["links"]) or packet["id"] != code or packet["source"] != "MetaCyc"
            or item["source"] != "MetaCyc" or len(blocks.get(code, ())) != 1):
        return "missing_direct_frame", {}
    if (packet.get("origin") != "structure_archive" or packet.get("formula") != formula
            or packet.get("charge") != charge or not old or not packet.get("smiles")
            or not _key(old) or packet.get("historical_inchikey") != _key(old)
            or _key(packet["smiles"]) != _key(old) or not refines(packet["smiles"], old)
            or not refines(old, packet["smiles"])):
        return "source_identity_unconfirmed", {}
    text, digest = blocks[code][0]
    issue, proof = _from_sdf(old, formula, charge, text, archived.get(code, ()))
    if issue:
        return issue, {}
    if (item["sdf_sha256"] != digest or proof["graph"] != graph or not refines(old, graph)
            or proof["geometry_not_in_key"] or any(item[k] != v for k, v in proof.items() if k != "graph")):
        return "source_stereo_mismatch", {}
    if issue := stereo_conflict(name, graph, old) or stereo_conflict(packet["name"], graph, old):
        return issue, {}
    return "direct_frame", dict(proof, sdf_sha256=digest, accession=code, original_key=_key(old))


def _joint(db, packet, code, by_accession, changes, specs, record, materials):
    """All changed sites must occur together in one original; never join independent equations."""
    terms = _column(packet, code)
    if not terms:
        return "unconfirmed_source_column", {}
    witnessed = set()
    source, ledger, frames, fixed = [], [], {}, {}
    for cid, k, q in terms:
        matches = by_accession.get(cid, ())
        if len(matches) > 1:
            return "ambiguous_frame", dict(id=cid)
        if matches:
            mid, item = matches[0]
            raw, issue = db.execute("""SELECT packet,issue FROM annotation_molecule
                WHERE source='MetaCyc' AND accession=?""", (cid,)).fetchone()
            if issue != "graph_formula_charge_or_stereo":
                return "source_identity_unconfirmed", dict(id=cid, issue=issue)
            graph = changes[mid]
            status, proof = _sdf_site(specs[mid], graph, item, json.loads(raw), *materials)
            if status != "direct_frame":
                return status, dict(id=cid, mid=mid)
            witnessed.add(mid)
            frames[cid] = dict(proof, mid=mid)
            _, f, z, _ = specs[mid]
        else:
            site = _archive_molecule(db, "MetaCyc", cid)
            if not site:
                return "unconfirmed_fixed_slot", dict(id=cid)
            (graph, f, z), fixed[cid] = site
        source.append((cid, k, q, graph))
        ledger.append((f, z, q))
    if witnessed != changes.keys():
        return "missing_joint_slot", dict(missing=sorted(changes.keys() - witnessed))
    if delta := balance(ledger):
        return "source_imbalance", dict(delta=delta)
    if _signature(source) != record:
        return "source_column_mismatch", {}
    return "verified", dict(frames=frames, fixed=fixed, original=packet["terms"],
                            equations=packet["source_equations"])


def _receipts(db, selected):
    """Keep accession evidence distinct from stereo class membership and bare compatible graphs."""
    bank, wanted = {}, set()
    for mid, graph in selected:
        records, frames = [], []
        for stage, sql in (
            ("R7", "SELECT evidence FROM expansion_molecule WHERE status='verified_member' AND mid=? AND smiles=?"),
            ("R8", "SELECT evidence FROM variant_witness WHERE mid=? AND smiles=?"),
            ("R9", "SELECT detail FROM reconcile_member WHERE mid=? AND graph=?"),
        ):
            row = db.execute(sql, (mid, graph)).fetchone()
            if not row:
                continue
            for entry in json.loads(row[0]):
                proof = entry["proof"]
                if proof.get("method") == "stereo_refinement":
                    continue
                if entry["smiles"] != graph or not entry["accession"]:
                    raise ValueError("Invalid member receipt for " + mid)
                records.append(dict(stage=stage, source=entry["source"], id=entry["accession"],
                                    rule=proof.get("relation") or proof["method"],
                                    member_only=bool(proof.get("member_only"))))
                for witness in proof.get("witnesses", ()):
                    if witness["source"] == "MetaCyc" and proof["method"] == "publisher_registry_refinement":
                        frames.append(witness)
                        wanted.add(witness["accession"])
        ccd = db.execute("SELECT detail FROM replay_ccd_member WHERE mid=? AND graph=?", (mid, graph)).fetchone()
        if ccd:
            for entry in json.loads(ccd[0])["evidence"]:
                records.append(dict(stage="CCD", source="CCD", id=entry["ccd"]["code"],
                                    rule="ligand_only", member_only=True))
        if not records:
            raise ValueError("Missing member receipt for " + mid)
        bank[mid, graph] = records, frames
    return bank, wanted


def _review(db, row, specs, bank, materials, sources, known):
    parent, ordinal, uid, raw, receipts, key, normalized, parent_raw, space = row
    terms, evidence = json.loads(raw), json.loads(receipts)
    record = uid, key, normalized
    changes = {m: g for m, k, q, g in terms if g != specs[m][3]}
    old = sorted(json.loads(parent_raw))
    if (not changes or _signature(terms) != record or sorted(t[:3] for t in terms) != old
            or changes.keys() != evidence.keys() or any(changes.get(m, g) != g for m, k, q, g in terms)
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q, g in terms])):
        raise ValueError(f"Invalid R11 origin {parent}@{ordinal}")
    info = dict(terms=terms, chemical_key=key, address_count=int(space), molecules={}, originals=[])
    by_accession = defaultdict(list)
    for mid, graph in changes.items():
        member, frames = bank[mid, graph]
        if sorted({r["stage"] for r in member}) != sorted(evidence[mid]):
            raise ValueError("Missing provenance: " + mid)
        info["molecules"][mid] = member
        for item in frames:
            by_accession[item["accession"]].append((mid, item))
    problems = {m: issue for m, k, q, g in terms if (issue := _screen(specs[m], g, True))}
    problems.update({m: note for m, (state, note) in positions(specs, terms).items() if state == "conflict"})
    if problems:
        return "structure_conflict", changes, dict(info, issues=problems)

    alternatives = set()
    for original, detail in db.execute("""SELECT changes,detail FROM reconcile_trial
            WHERE parent=? AND decision='multiple_equivalents'""", (parent,)):
        if json.loads(original) == changes:
            alternatives.update(json.loads(detail)["equivalence"])
    attempts, actual = [], []
    for source, accession, status, target, packet in sources[parent]:
        item = dict(source=source, accession=accession, prior=status)
        info["originals"].append(item)
        if target:
            item["existing"] = target
        if (source != "MetaCyc" or status != "unresolved_compound"
                or not any(c in by_accession for c, k, q in packet["terms"])):
            continue
        result, proof = _joint(db, packet, accession, by_accession, changes, specs, record, materials)
        item.update(result=result, proof=proof)
        attempts.append(result)
        if result == "verified":
            actual.append(accession)
    if key in known:
        return "registered_column", changes, dict(info, registered=known[key])
    if alternatives:
        return "multiple_equivalents", changes, dict(info, registered=sorted(alternatives))
    if any(stages == ["CCD"] for stages in evidence.values()):
        return "ligand_without_equation", changes, info
    if any(item.get("existing") for item in info["originals"]):
        return "other_registered_structure", changes, info
    if len(actual) == 1:
        # R10's complete skeleton comparison excludes alternate ionization forms.
        # Never treat a failed stereochemical match itself as proof of novelty.
        prior, = db.execute("SELECT decision FROM ionic_decision WHERE parent=?", (parent,)).fetchone()
        if prior != "no_registered_skeleton":
            return "registered_skeleton_review", changes, dict(info, prior=prior)
        return "verified", changes, dict(info, source="MetaCyc", accession=actual[0])
    if attempts:
        return attempts[0] if len(attempts) == 1 else "nonunique_source_review", changes, info
    if len(changes) > 1:
        return "no_joint_equation", changes, info
    if int(space) > 1:
        return "alternative_stereoisomers", changes, info
    return "member_without_equation", changes, info


def audit(root, db):
    """Classify every R14 witnessed address, without adding molecules, equations or EC evidence."""
    rows = list(db.execute("""SELECT o.parent,o.ordinal,o.assignment_id,o.terms,o.evidence,
            a.chemical_key,a.terms,e.terms,s.size
        FROM boundary_outcome b CROSS JOIN position_active_origin o ON o.parent=b.id
        CROSS JOIN replay_trial t USING(parent,ordinal,assignment_id)
        JOIN replay_assignment a ON a.id=o.assignment_id JOIN annotation_equation e ON e.id=o.parent
        JOIN replay_space s USING(parent)
        WHERE b.structure='hypotheses_only' AND t.decision='witnessed_molecules' ORDER BY 1,2"""))
    parents = {row[0] for row in rows}
    if (len(rows), len(parents), len({row[2] for row in rows})) != (397, 191, 364):
        raise ValueError("Incomplete R14 witnessed cohort")
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    known = dict(db.execute("SELECT chemical_key,id FROM replay_equation"))
    members = {(m, g) for row in rows for m, _, _, g in json.loads(row[3]) if g != specs[m][-1]}
    bank, wanted = _receipts(db, sorted(members))
    materials = _metacyc(root, wanted)
    sources = defaultdict(list)
    for p, source, accession, basis in db.execute(
            "SELECT prior_id,source,accession,basis FROM annotation_origin ORDER BY 2,3"):
        if p not in parents:
            continue
        if source == "MetaCyc" and "source_records" not in json.loads(basis):
            raise ValueError("Missing MetaCyc source lineage: " + accession)
        status, target, raw = db.execute("""SELECT decision,equation_id,packet FROM annotation_source
            WHERE source=? AND accession=?""", (source, accession)).fetchone()
        sources[p].append((source, accession, status, target, json.loads(raw)))
    if parents != sources.keys():
        raise ValueError("Missing original equations")
    db.execute(_TABLE)
    counts = Counter()
    with rdBase.BlockLogs():
        for row in rows:
            status, changes, info = _review(db, row, specs, bank, materials, sources, known)
            db.execute("INSERT INTO witness_molecule_trial VALUES(?,?,?,?,?,?)",
                       (*row[:3], status, dump(changes), dump(info)))
            counts[status] += 1
    return dict(parents=len(parents), addresses=len(rows), molecules=len(members),
                originals=sum(map(len, sources.values())), decisions=dict(counts))
