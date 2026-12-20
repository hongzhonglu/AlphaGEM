"""Invert new evidence against large R11 spaces without expanding combinations.

A digit is a stereochemical choice, not a reaction. Only full published
columns with exact, independently corroborated structures can be receipts.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
from tempfile import NamedTemporaryFile

from rdkit import rdBase

from .agd_finite_digits import _chunk
from .agd_finite_domains import _axis, address, rank_of
from .agd_finite_inverse import _address, _inputs, _key, _mappings
from .agd_union_prepare import dump
from .agd_witness_retry import _retry


_CACHE = "outputs/agd-broad-audit-20261221/axis"
_MAX_DIGIT = 1 << 16
_CHUNK = 512


def _jobs(inputs, prior):
    labels, specs, forms, spaces, _ = inputs
    groups = defaultdict(set)
    for p, screen in prior.items():
        for axis, (mids, n, common) in zip(screen["axes"], spaces[p]["axes"], strict=True):
            if axis["screened"] or n > _MAX_DIGIT:
                continue
            if (mids != axis["mids"] or str(n) != axis["radix"] or common or axis["exclude"]
                    or any(labels.get(m, (None, None))[1] is not None for m in mids)):
                raise ValueError("Unexpected dependent molecular axis: " + p)
            for m in mids:
                if n != 1 << len(forms[m]["axes"]):
                    raise ValueError("Changed binary digit: " + m)
                groups[dump([specs[m], forms[m], n])].add(m)
    for key, group in sorted(groups.items()):
        original, form, n = json.loads(key)
        for start in range(0, n, _CHUNK):
            yield sorted(group), original, form, start, min(n, start + _CHUNK)


def _digest(jobs):
    # Invalidate old replays if inputs, stereochemical checks or RDKit changed.
    h = sha256(rdBase.rdkitVersion.encode())
    for module in ("finite_digits", "replay_forms", "replay_descriptors", "position_columns",
                   "position_rules", "expand_witness", "variant_space", "formula_graph"):
        h.update(Path(__file__).with_name("agd_" + module + ".py").read_bytes())
    for job in jobs:
        h.update(dump(job).encode())
    return h.hexdigest()


def _unpack(jobs, items):
    masks, counts = defaultdict(int), defaultdict(Counter)
    for job, row in zip(jobs, items, strict=True):
        mids, _, _, start, end = job
        bits, tally = int(row["mask"], 16), row["counts"]
        if ((row["mids"], row["start"], row["end"]) != (mids, start, end)
                or bits < 0 or bits.bit_length() > end - start
                or bits.bit_count() != tally.get("passed", 0) or sum(tally.values()) != end - start
                or any(type(v) is not int or v <= 0 for v in tally.values())):
            raise ValueError("Invalid digit chunk: " + mids[0])
        for m in mids:
            if sum(counts[m].values()) != start:
                raise ValueError("Truncated or overlapping digit: " + m)
            masks[m] |= bits << start
            counts[m].update(tally)
    return masks, counts


def _digits(root, inputs, prior):
    jobs = list(_jobs(inputs, prior))
    fingerprint = _digest(jobs)
    folder = Path(root) / _CACHE
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / (fingerprint + ".json")
    if path.exists():
        packet = json.loads(path.read_bytes())
        items = packet["items"]
        if packet["input"] != fingerprint or sha256(dump(items).encode()).hexdigest() != packet["output"]:
            raise ValueError("Changed digit replay cache")
        masks, counts = _unpack(jobs, items)
    else:
        with Pool(20, maxtasksperchild=12) as pool:
            items = list(pool.imap(_chunk, jobs, chunksize=1))
        masks, counts = _unpack(jobs, items)
        packet = dict(input=fingerprint, output=sha256(dump(items).encode()).hexdigest(), items=items)
        with NamedTemporaryFile(mode="w", dir=folder, delete=False) as stream:
            stream.write(dump(packet))
        Path(stream.name).replace(path)
    return masks, counts, dict(input=fingerprint, output=packet["output"], jobs=len(jobs),
                               screened=sum(j[-1] - j[-2] for j in jobs), mids=len(masks))


_SCHEMA = (
    """CREATE TABLE broad_sample(parent TEXT REFERENCES broad_inverse,ordinal TEXT,
        assignment_id TEXT NOT NULL,chemical_key TEXT NOT NULL,canonical TEXT NOT NULL,
        decision TEXT NOT NULL,terms TEXT NOT NULL,evidence TEXT NOT NULL,
        PRIMARY KEY(parent,ordinal)) WITHOUT ROWID""",
    "CREATE INDEX broad_sample_key ON broad_sample(assignment_id)",
    """CREATE TABLE broad_domain(parent TEXT PRIMARY KEY REFERENCES finite_domain,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE broad_digit(mid TEXT PRIMARY KEY REFERENCES replay_form,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE broad_inverse(parent TEXT PRIMARY KEY REFERENCES broad_domain,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE broad_match(parent TEXT REFERENCES broad_inverse,ordinal TEXT NOT NULL,
        source TEXT NOT NULL,accession TEXT NOT NULL,chemical_key TEXT NOT NULL,
        decision TEXT NOT NULL CHECK(decision='verified_drawing'),
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        FOREIGN KEY(source,accession,parent) REFERENCES annotation_origin,
        PRIMARY KEY(parent,ordinal,source,accession)) WITHOUT ROWID""",
)


def _refine(parent, screen, inputs, masks):
    """Replace independent on-demand axes only. Prior exclusions stay excluded."""
    from math import prod

    labels, specs, forms, spaces, _ = inputs
    desc = spaces[parent]
    axes = []
    for old, definition in zip(screen["axes"], desc["axes"], strict=True):
        if old["screened"] or not all(m in masks for m in old["mids"]):
            axes.append(old)
            continue
        row = _axis(dict(old, passing_digits=None), definition, inputs, desc, masks)
        if not row["screened"] or int(row["count"]) > int(old["count"]):
            raise ValueError("Unresolved or expanded digit: " + parent)
        axes.append(row)
    kept = prod(int(a["count"]) for a in axes)
    new = dict(screen, axes=axes, retained=str(kept), rejected=str(int(screen["size"]) - kept))
    replays = {}
    for raw, old in screen["replay"].items():
        index = int(raw)
        rank = rank_of(new, index)
        if rank is None or address(new, rank) != index:
            raise ValueError("Prior replay lost: " + parent)
        record, trial = _retry(desc, specs, forms, index, labels)
        if not record or record[0] != old["assignment_id"] or trial[0] != old["decision"]:
            raise ValueError("Changed replay: " + parent)
        replays[raw] = dict(old, rank=str(rank))
    partial = any(not a["screened"] for a in axes)
    passed = len(replays) if partial else kept
    new.update(passed=str(passed), undetermined=str(kept - passed), replay=replays)
    if passed < int(screen["passed"]) or int(new["rejected"]) < int(screen["rejected"]):
        raise ValueError("Inconsistent digit totals: " + parent)
    return ("on_demand" if kept > passed else "exact" if kept else "excluded"), new


def _domains(root, db, inputs):
    previous = {}
    for p, state, raw, old in db.execute("""SELECT f.parent,f.decision,f.detail,i.decision
            FROM finite_domain f JOIN finite_inverse i USING(parent) JOIN direct_outcome o ON o.id=f.parent
            WHERE o.structure IN ('indexed_partial','indexed_hypotheses_only') ORDER BY 1"""):
        if old != "no_match" or state not in ("exact", "on_demand"):
            raise ValueError("Unexpected previous inverse: " + p)
        previous[p] = state, json.loads(raw)
    if not previous:
        raise ValueError("Missing indexed audit")
    masks, counts, report = _digits(root, inputs, {p: s for p, (v, s) in previous.items() if v == "on_demand"})
    for m, values in sorted(counts.items()):
        if sum(values.values()) != 1 << len(inputs[2][m]["axes"]):
            raise ValueError("Incomplete digit: " + m)
        db.execute("INSERT INTO broad_digit VALUES(?,?)", (m, dump(dict(counts=values, mask=hex(masks[m])))))
    screens, transitions = {}, Counter()
    for p, (old, screen) in previous.items():
        state, screen = _refine(p, screen, inputs, masks)
        screens[p] = screen
        transitions[old + "_to_" + state] += 1
        db.execute("INSERT INTO broad_domain VALUES(?,?,?)", (p, state, dump(screen)))
    return screens, dict(report, transitions=dict(transitions))


def _sources(db, columns, screens):
    """R18 already screened native sources. Revisit the subsequent complete columns."""
    from .agd_union_catalogue import _typed_terms

    index, hits, counts = defaultdict(list), defaultdict(list), Counter()
    for p in screens:
        index[_key(columns[p])].append(p)
    seen = set()
    for table in ("cross_bigg_source", "direct_xml"):
        for code, state, child, raw in db.execute(f"""SELECT accession,decision,child,detail FROM {table}
                WHERE decision IN ('exact_column','no_strict_target') ORDER BY accession"""):
            detail = json.loads(raw)
            issue, v = _typed_terms(detail["packet"])
            if (issue or code in seen or detail["accession"] != code or detail["source"] != "BiGG"
                    or detail["packet"]["terms"] != detail["terms"] or detail["annotation_transfer"]):
                raise ValueError("Inconsistent source column: " + code)
            seen.add(code)
            counts[table] += 1
            target = [(m, k, q, detail["molecules"][m]["graph"]) for m, k, q in v]
            for p in index.get(_key(target), ()):
                hits[p].append((table, code, state, child, target, detail))
    # Check every strict drawing added after the R18 inverse audit. A matching
    # registered graph would disallow a new original; it is not a source receipt.
    graphs = dict(db.execute("SELECT id,smiles FROM finite_compound"))
    changes = {(p, m): g for p, m, g in db.execute("SELECT * FROM direct_repair")}
    existing = defaultdict(list)
    for rid, raw in db.execute("""SELECT id,terms FROM replay_equation WHERE strict_structure AND id IN (
            SELECT equation_id FROM annotation_term WHERE mid IN (SELECT mid FROM finite_repair)
            UNION SELECT parent FROM direct_receipt) ORDER BY id"""):
        counts["new_registered"] += 1
        terms = [(m, k, Fraction(q), changes.get((rid, m), graphs[m])) for m, k, q in json.loads(raw)]
        for p in index.get(_key(terms), ()):
            existing[p].append(rid)
    return hits, existing, dict(counts)


def _witnesses(name, molecule, bank):
    """Require the exact name in ChEBI and an independent full drawing, not a prefix."""
    records, index, _ = bank
    key = molecule["inchikey"]
    expected = tuple(molecule[k] for k in ("graph", "formula", "charge", "inchikey"))
    evidence = []
    for ns, code in sorted(index.get(key, ())):
        if ns not in ("ChEBI", "MetaCyc", "KEGG", "ModelSEED"):
            continue
        row = records[ns, code].get(molecule["graph"])
        if row and tuple(row[k] for k in ("graph", "formula", "charge", "inchikey")) == expected:
            evidence.append(row)

    def norm(value):
        return "".join(value.casefold().split())

    if (not name or norm(name) != norm(molecule["name"])
            or not any(norm(name) == norm(v) for e in evidence if e["source"] == "ChEBI" for v in e["names"])
            or not any(e["source"] != "ChEBI" for e in evidence)):
        return []
    return evidence


def _publisher(db, candidate, species, xml):
    from .agd_cross_bigg import _check_source
    from .agd_expand_witness import _strict

    table, code, state, child, target, data = candidate
    original, = db.execute("""SELECT packet FROM annotation_source
        WHERE source='BiGG' AND accession=?""", (code,)).fetchone()
    packet = json.loads(original)
    molecules = data["molecules"]
    old = {data["chemical_key"]: child} if child else {}
    status, checked, proof = _check_source(packet, xml, molecules.get, old)
    if (packet != data["packet"] or (state, child) != (status, checked)
            or any(data[k] != v for k, v in proof.items()) or set(molecules) != {m for m, *_ in target}):
        raise ValueError("Original publication changed: " + code)
    for m, rec in molecules.items():
        label, f, z, links = species[m]
        key = rec.get("inchikey")
        if (not key or not label or rec["name"] != label or links.get("inchikey") != {key}
                or (rec["formula"], rec["charge"]) != (f, z) or _strict(rec["graph"], f, z, key) != rec["graph"]):
            return "missing_or_inconsistent_full_key"
    return ""


def _candidate(db, parent, data, mapping, targets, inputs, screen, bank, info):
    from .agd_formula_join import signature
    from .agd_ionic_assignments import _signature

    labels, specs, forms, spaces, columns = inputs
    desc = spaces[parent]
    mapped = [(m, k, q, targets[j][3]) for (m, k, q, _), j
              in zip(columns[parent], mapping["slots"], strict=True)]
    sig = signature([(g, k, q) for _, k, q, g in targets])
    reason = _address(desc, specs, forms, labels, mapped, sig, info)
    if reason != "exact":
        return reason
    i = int(info["ordinal"])
    rank = rank_of(screen, i)
    if rank is None or address(screen, rank) != i:
        raise ValueError("Confirmed address outside retained domain: " + parent)
    info.update(rank=str(rank), mapping=mapping, source_chemical_key=data["chemical_key"])
    origins = list(db.execute("""SELECT prior_id,basis FROM annotation_origin
        WHERE source='BiGG' AND accession=?""", (data["accession"],)))
    if (len(origins) != 1 or origins[0][0] != parent or "reaction_accession" not in json.loads(origins[0][1])
            or data["packet"]["prior_targets"] != [parent]):
        return "not_unique_original"
    if desc["edits"] or desc["coupling"] or data["chemical_key"] != _signature(info["terms"])[1]:
        return "changed_original"
    if db.execute("SELECT 1 FROM replay_equation WHERE strict_structure AND chemical_key=?",
                  (data["chemical_key"],)).fetchone():
        return "registered_key"
    original = [list(v) for v in db.execute("""SELECT mid,role,q FROM annotation_term
            WHERE equation_id=? ORDER BY slot""", (parent,))]
    if sorted(original) != sorted(desc["column"]):
        return "changed_original_slots"
    changes, proofs = {}, {}
    for (m, k, q, g), j in zip(mapped, mapping["slots"], strict=True):
        name, f, z, old = specs[m]
        token = targets[j][0]
        rec = data["molecules"][token]
        if (g, f, z) != (rec["graph"], rec["formula"], rec["charge"]):
            return "inconsistent_composition"
        if g == old:
            continue
        if not old or not (evidence := _witnesses(name, rec, bank)):
            return "missing_independent_drawing"
        # The positional parser may not cover the trivial name. Its vetoes
        # already ran in _address; require exact graph and named primary evidence.
        changes[m] = g
        proofs[m] = dict(source_id=token, name=name, graph=g, formula=f, charge=z,
                         inchikey=rec["inchikey"], evidence=evidence, basis="named_full_graph")
    if not changes:
        return "no_changed_drawing"
    graph = {m: g for m, k, q, g in mapped}
    terms = [[m, k, q, graph[m]] for m, k, q in original]
    if sorted(info["terms"]) != sorted(terms) or _signature(terms)[0] != info["assignment_id"]:
        raise ValueError("Full signature changed: " + parent)
    info.update(original_terms=terms, substitutions=changes, proofs=proofs,
                match="exact_column", annotation_transfer=False)
    return "verified_drawing"


def _resolve(trials):
    passed = [v for v in trials if v["decision"] == "verified_drawing"]
    if not passed:
        return ("unconfirmed" if trials else "no_match"), []
    if len({(r["ordinal"], r["source_chemical_key"], dump(r["terms"])) for r in passed}) != 1:
        return "competing_originals", []
    if len({r["accession"] for r in passed}) != len(passed):
        return "ambiguous_mapping", []
    return "verified_drawing", passed


def _limits(screen, forms):
    """Two different full replays disprove uniqueness, regardless of the unscreened tail.

    This certificate is about the drawing space and the archived molecule set.
    It does not veto a complete, independent source column.
    """
    examples = {}
    for i, sample in screen["replay"].items():
        examples.setdefault(sample["assignment_id"], i)
    missing = [a["mids"] for a in screen["axes"]
               if any(not forms[m]["records"] for m in a["mids"])]
    return dict(multiple_drawings=len(examples) > 1, examples=examples, axes_without_records=missing,
                exhaustively_screened=int(screen["undetermined"]) == 0)


def audit(root, db):
    """Update the structural screen and index source proofs, never transfer ECs."""
    from .agd_direct_xml import _bank, _CHEBI, _CHEBI_SHA
    from .agd_formula_trace import _check
    from .agd_union_models import _PINS, _XML, _read_xml

    for sql in _SCHEMA:
        db.execute(sql)
    root = Path(root)
    states, matches = Counter(), Counter()
    with rdBase.BlockLogs():
        inputs = _inputs(db)
        screens, digits = _domains(root, db, inputs)
        hits, registered, examined = _sources(db, inputs[-1], screens)
        species, xml = _read_xml(_check(root / _XML, _PINS[_XML]))
        wanted = {d["inchikey"] for p, records in hits.items() for *_, data in records
                  for d in data["molecules"].values() if d.get("inchikey") and
                  any(inputs[1][m][3] != d["graph"] and inputs[1][m][1:3] == (d["formula"], d["charge"])
                      for m, _, _, _ in inputs[-1][p])}
        bank = _bank(db, _check(root / _CHEBI, _CHEBI_SHA), set(), wanted)
        for p, screen in screens.items():
            trials = []
            for candidate in hits.get(p, ()):
                table, acc, _, _, target, data = candidate
                check = _publisher(db, candidate, species, xml)
                maps = list(_mappings(inputs[-1][p], target))
                if not maps:
                    raise ValueError("Unmapped molecular skeleton: " + acc)
                for mapping in maps:
                    info = dict(table=table, accession=acc, mapping=mapping)
                    info["decision"] = check or _candidate(db, p, data, mapping, target, inputs,
                                                           screen, bank, info)
                    trials.append(info)
                    matches[info["decision"]] += 1
            state, receipts = _resolve(trials)
            detail = dict(prior="no_match", source_trials=trials, registered=registered.get(p, []),
                          limits=_limits(screen, inputs[2]),
                          scope="exact_signed_skeleton", annotation_transfer=False)
            db.execute("INSERT INTO broad_inverse VALUES(?,?,?)", (p, state, dump(detail)))
            labels, specs, forms, spaces, _ = inputs
            examples = detail["limits"]["examples"]
            if len(examples) < 2:
                raise ValueError("Missing distinct indexed drawings: " + p)
            for uid, ordinal in sorted(examples.items()):
                record, trial = _retry(spaces[p], specs, forms, int(ordinal), labels)
                if not record or record[0] != uid or trial[1] != uid:
                    raise ValueError("Changed indexed example: " + p)
                db.execute("INSERT INTO broad_sample VALUES(?,?,?,?,?,?,?,?)",
                           (p, str(ordinal), *record, trial[0], trial[3], trial[4]))
            states[state] += 1
            for row in receipts:
                db.execute("INSERT INTO broad_match VALUES(?,?,?,?,?,?,?)",
                           (p, row["ordinal"], "BiGG", row["accession"], row["source_chemical_key"],
                            state, dump(row)))
    return dict(reviewed=sum(states.values()), decisions=dict(states), sources=examined,
                trials=dict(matches), receipts=db.execute("SELECT count(*) FROM broad_match").fetchone()[0],
                digits=digits)
