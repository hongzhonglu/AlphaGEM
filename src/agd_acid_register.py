"""R22: register source-backed formal phosphate ions as separate drawings.

Retain the original MNX column, its R11 address and the actual materialized
IDs separately. No global substitution, ion abundance, EC or flux is implied.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from .agd_expand_sides import _check, _classify, _currency
from .agd_expand_witness import _strict
from .agd_formula_join import balance
from .agd_ionic_assignments import _signature
from .agd_ionic_phosphate import _ledger, _phosphate
from .agd_replay_assignments import page
from .agd_replay_forms import _screen
from .agd_rescue_equations import _column
from .agd_union_catalogue import _scope, _typed_terms
from .agd_union_prepare import dump
from .agd_variant_phosphate import _project
from .agd_witness_labels import _source_molecule


_SCHEMA = (
    """CREATE TABLE acid_added(parent TEXT REFERENCES acid_original,child TEXT,
        relation TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        proof TEXT NOT NULL CHECK(json_valid(proof)),PRIMARY KEY(parent,child),CHECK(parent<>child),
        UNIQUE(parent)) WITHOUT ROWID""",
    """CREATE TABLE acid_equation(id TEXT PRIMARY KEY,name TEXT NOT NULL,
        partition TEXT NOT NULL CHECK(partition='metabolic'),kind TEXT NOT NULL CHECK(kind='derived'),
        terms TEXT NOT NULL CHECK(json_valid(terms)),strict_structure INTEGER NOT NULL CHECK(strict_structure=1),
        ez_ready INTEGER NOT NULL CHECK(ez_ready IN (0,1)),flux_id TEXT CHECK(flux_id IS NULL),
        chemical_key TEXT NOT NULL UNIQUE) WITHOUT ROWID""",
    """CREATE TABLE acid_compound(id TEXT PRIMARY KEY,name TEXT NOT NULL,formula TEXT NOT NULL,
        charge INTEGER NOT NULL,smiles TEXT NOT NULL UNIQUE) WITHOUT ROWID""",
    """CREATE TABLE acid_term(equation_id TEXT REFERENCES acid_equation,slot INTEGER,mid TEXT NOT NULL,
        role INTEGER NOT NULL,q TEXT NOT NULL,PRIMARY KEY(equation_id,slot),
        UNIQUE(equation_id,mid,role)) WITHOUT ROWID""",
    """CREATE TABLE acid_side(equation_id TEXT REFERENCES acid_equation,
        side TEXT CHECK(side IN ('negative','positive')),status TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,side)) WITHOUT ROWID""",
)


def _source(db, parent, source, accession, original, specs, proofs):
    """Reconstruct signed source slots independently of the normalized key."""
    row = db.execute("""SELECT packet FROM annotation_origin JOIN annotation_source USING(source,accession)
        WHERE prior_id=? AND source=? AND accession=?""", (parent, source, accession)).fetchone()
    rec = json.loads(row[0]) if row else {}
    if (source != "MNX" or (rec.get("source"), rec.get("id")) != (source, accession)
            or rec.get("projection") or _scope(rec) or rec["transport"] or rec["balance_flag"] != "B"
            or [[m, k, str(q)] for m, k, q in _column(rec["equation"])] != rec["terms"]):
        raise ValueError("Not an exact MNX original: " + parent)
    issue, entries = _typed_terms(rec)
    mapped = {(g, k, Fraction(q)): m for m, k, q, g in original}
    if issue or len(entries) != len(original) or len(mapped) != len(entries):
        raise ValueError("Invalid publisher slots: " + parent)
    for code, k, q in entries:
        packet, = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                             (source, code)).fetchone()
        item = json.loads(packet)
        mol = Chem.MolFromSmiles(item["smiles"])
        g = Chem.MolToSmiles(mol) if mol else None
        mid = mapped.pop((g, k, q), None)
        if (not mid or (item["source"], item["id"]) != (source, code) or item.get("obsolete")
                or (code == "MNXM1") != (g == "[H+]") or code in {"MNXM01", "MNXM02", "MNXM03"}
                or mid in proofs and proofs[mid]["source_id"] != code
                or specs[mid][1:] != (item["formula"], item["charge"], g)
                or not _source_molecule(g, item["formula"], item["charge"], g, item["inchikey"])):
            raise ValueError("Unverified publisher molecule: " + code)
    if mapped:
        raise ValueError("Unmatched source slot: " + parent)


def _issuer(entry):
    source, code = entry["source"], entry["accession"]
    if source == "ChEBI":
        return code.startswith("CHEBI:") and code[6:].isdigit()
    if source == "KEGG":
        from .agd_primary_kegg import _PIN

        return (len(code) == 6 and code[0] == "C" and code[1:].isdigit()
                and entry["form"] == "acid" and bool(entry.get("originals"))
                and entry.get("manifest_sha256") == _PIN)
    if source == "SABIO-RK":
        from .agd_primary_sabio import _PIN, _PUB_PIN

        pub = entry.get("pubchem") or {}
        cid = str(pub.get("cid", ""))
        drawing = entry.get("published_smiles") or (
            cid.isdigit() and int(cid) > 0 and pub.get("originals") and pub.get("match") == "name_and_inchikey"
            and pub.get("manifest_sha256") == _PUB_PIN)
        return (code.isdigit() and entry["form"] == "acid" and bool(drawing)
                and bool(entry.get("originals")) and entry.get("manifest_sha256") == _PIN)
    if source == "VMH":
        from .agd_primary_vmh import _PIN

        return (bool(code) and entry["form"] == "acid" and entry.get("provenance") == "COBRA.papers/Recon3D_star"
                and bool(entry.get("reaction_accession")) and bool(entry.get("originals"))
                and entry.get("model_form", {}).get("ion_record_verified") is False
                and entry.get("manifest_sha256") == _PIN)
    if source == "MetaCyc":
        return (bool(code) and entry["form"] == "acid" and bool(entry.get("reaction_accession"))
                and bool(entry.get("fingerprint")) and entry.get("provenance") == "ModelSEED Structures/MetaCyc")
    return False


def _ion(spec, proof):
    """Full keys belong to their own drawing, never to an unobserved conjugate."""
    ion = _phosphate(spec[1:])
    if not ion or not proof.get("evidence"):
        raise ValueError("Missing reversible or primary evidence")
    old_key, new_key = ion["inchikeys"]
    old = proof["original"]
    new = (ion["formula"], ion["charge"], ion["intermediate"])
    if (any(proof[field] != ion[field] for field in ("forward", "reverse"))
            or proof["sites"] != ion["original_atom_sites"]
            or (old["name"], old["formula"], old["charge"], old["graph"], old["inchikey"]) != (*spec, old_key)
            or (proof["id"], proof["formula"], proof["charge"], proof["graph"], proof["inchikey"])
            != (ion["id"], *new, new_key) or _strict(new[2], new[0], new[1], new_key) != new[2]):
        raise ValueError("Acid/ion drawing mismatch")
    for entry in proof["evidence"]:
        acid = entry["form"] == "acid"
        g = spec[3] if acid else new[2]
        key = old_key if acid else new_key
        mol = _source_molecule(entry["graph"], entry["formula"], entry["charge"], g, key)
        if (not _issuer(entry)
                or entry["form"] not in ("acid", "ion") or entry["inchikey"] != key
                or not mol or entry["inchi"] != Chem.MolToInchi(mol)
                or Chem.InchiToInchiKey(entry["inchi"]) != key):
            raise ValueError("Unverified primary full key")
    return ion


def _audit(db, parent, ordinal, source, code, old_key, key, detail, specs, proton):
    old, terms = detail["original_terms"], detail["terms"]
    base = db.execute("""SELECT e.name,e.terms,e.chemical_key FROM replay_equation e
        JOIN broad_outcome o USING(id,partition,strict_structure) WHERE e.id=? AND NOT e.strict_structure
        AND NOT o.children AND e.partition='metabolic' AND o.structure='hypotheses_only'""", (parent,)).fetchone()
    slots = [list(t) for t in db.execute("""SELECT mid,role,q FROM annotation_term
        WHERE equation_id=? ORDER BY slot""", (parent,))]
    # Non-strict R6 columns were keyed on the individual IDs, not their structures.
    prior = _signature([[m, k, q, "id:" + m] for m, k, q in slots])
    if (not base or not prior or base[2] != prior[1] or prior[1] != detail["prior_key"] or old_key == key
            or slots != json.loads(base[1]) or old != [[m, k, q, specs[m][3]] for m, k, q in slots]
            or _signature(old)[1] != old_key or _signature(terms)[:2] != ("IA10_" + key, key)
            or len({k for m, k, q in slots}) != 1 or not detail["proofs"]):
        raise ValueError("Inconsistent parent and original: " + parent)
    replay = page(db, parent, ordinal, 1)
    item, = replay["items"]
    if (replay["coupling"] or replay["mode"] != "explicit" or replay["verified_children"]
            or item["terms"] != terms or item["assignment_id"] != "IA10_" + key
            or item["chemical_key"] != key or item["issues"] or item["ordinal"] != ordinal
            or set(replay["edits"]) != set(detail["proofs"])):
        raise ValueError("Changed R11 address: " + parent)
    _source(db, parent, source, code, old, specs, detail["proofs"])
    ions = {m: _ion(specs[m], proof) for m, proof in detail["proofs"].items()}
    fixed = [(m, k, Fraction(q)) for m, k, q in slots]
    materials = {m: specs[m][1:] for m, _, _ in fixed}
    materials[proton] = specs[proton][1:]
    for m, ion in ions.items():
        materials[ion["id"]] = ion["formula"], ion["charge"], ion["intermediate"]
    choices = {m: {"mid": data["id"]} for m, data in ions.items()}
    ledger = _ledger(fixed, materials, ions, proton)
    projected = _project(fixed, choices, materials, proton)
    calculated = [[ions[m]["id"] if m in ions else m, k, q] for m, k, q, _ in terms]
    if (ledger["transport_coupling_changed"] or ledger != detail["protons"] or not projected
            or projected["terms"] != detail["calculated_terms"]
            or sorted(calculated) != sorted(projected["terms"]) or projected["proof"] != detail["projection"]
            or any(materials[t[0]][2] != drawing[3] for t, drawing in zip(calculated, terms, strict=True))):
        raise ValueError("Unverified proton count or changed coupling: " + parent)
    return base[0], ions


def _sides(terms, key, specs, currency):
    """Classify both signed sides, independently of a physiological direction."""
    checks, ledger, drawings = {}, [], []
    halves = {"negative": [], "positive": []}
    for mid, role, q in terms:
        spec = specs[mid]
        name, f, z, g = spec
        if name == "PMF" or _screen(spec, g, True):
            raise ValueError("Unverified registered structure: " + mid)
        checks[mid] = _check(g, f, z, currency)
        ledger.append((f, z, Fraction(q)))
        halves["negative" if Fraction(q) < 0 else "positive"].append([mid, role, q])
        drawings.append([mid, role, q, g])
    if (len({k for _, k, _ in terms}) != 1 or balance(ledger)
            or not (record := _signature(drawings)) or record[1] != key):
        raise ValueError("Unbalanced or changed child column")
    sides = [(label, *_classify(data, checks, "metabolic")) for label, data in halves.items()]
    if not all(d["strict_structure"] and d["assay_direction"] is None for _, _, d in sides):
        raise ValueError("Unverified side")
    return drawings, sides


def _materialize(db, name, key, terms, ions, specs, graphs, currency):
    """Reuse a verified graph globally; only the source-local binding changes."""
    aliases = {}
    for m, ion in sorted(ions.items()):
        g = ion["intermediate"]
        matches = graphs.get(g, [])
        if not matches:
            mid = ion["id"]
            spec = specs[m][0], ion["formula"], ion["charge"], g
            if mid in specs:
                raise ValueError("Ionic molecule ID collision: " + mid)
            db.execute("INSERT INTO acid_compound VALUES(?,?,?,?,?)", (mid, *spec))
            specs[mid] = spec
            graphs[g] = [mid]
        elif len(matches) == 1:
            mid, = matches
            if specs[mid][1:] != (ion["formula"], ion["charge"], g):
                raise ValueError("Inconsistent materialized molecule: " + mid)
        else:
            raise ValueError("Ambiguous molecular identity: " + m)
        aliases[m] = mid
    slots = [[aliases.get(m, m), k, q] for m, k, q, _ in terms]
    drawings, sides = _sides(slots, key, specs, currency)
    if [row[3] for row in drawings] != [t[3] for t in terms]:
        raise ValueError("Changed materialized graph")
    ready = int(any(s == "materials_ready" for _, s, _ in sides))
    child = "A22r_" + key
    db.execute("INSERT INTO acid_equation VALUES(?,?,?,?,?,?,?,?,?)",
               (child, name, "metabolic", "derived", dump(slots), 1, ready, None, key))
    db.executemany("INSERT INTO acid_term VALUES(?,?,?,?,?)", ((child, i, *t) for i, t in enumerate(slots)))
    db.executemany("INSERT INTO acid_side VALUES(?,?,?,?)", ((child, k, s, dump(d)) for k, s, d in sides))
    return child, drawings


def _existing(db, child, key, specs, currency):
    raw, = db.execute("""SELECT terms FROM replay_equation WHERE id=? AND chemical_key=?
        AND partition='metabolic' AND strict_structure""", (child, key)).fetchone()
    overrides = dict(db.execute("SELECT mid,graph FROM broad_active_repair WHERE equation_id=?", (child,)))
    slots = json.loads(raw)
    local = {m: (*specs[m][:3], overrides.get(m, specs[m][3])) for m, _, _ in slots}
    drawings, sides = _sides(slots, key, local, currency)
    known = {k: (s, json.loads(d)) for k, s, d in db.execute("""SELECT side,status,detail
        FROM broad_active_side WHERE equation_id=?""", (child,))}
    if known != {k: (s, d) for k, s, d in sides}:
        raise ValueError("Changed signed sides: " + child)
    return drawings


def _register(db, extend):
    if not extend:
        for sql in _SCHEMA:
            db.execute(sql)
    baseline, available = db.execute("SELECT count(*),coalesce(sum(ez_ready),0) FROM acid_equation").fetchone()
    prior_compounds, = db.execute("SELECT count(*) FROM acid_compound").fetchone()
    currency = _currency(db)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM finite_compound")}
    if extend:
        specs.update({m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM acid_compound")})
    proton, = [m for m, s in specs.items() if s[0] != "PMF" and s[1:] == ("H", 1, "[H+]")]
    graphs, known = defaultdict(list), defaultdict(list)
    for mid, spec in specs.items():
        if spec[3]:
            graphs[spec[3]].append(mid)
    for rid, key, strict in db.execute("SELECT id,chemical_key,strict_structure FROM replay_equation"):
        known[key].append((rid, strict))
    counts = Counter()
    for p, i, src, code, old, key, child, state, raw in db.execute("""SELECT * FROM acid_original
            WHERE decision IN ('verified_normalization','registered')
            AND parent NOT IN (SELECT parent FROM acid_added) ORDER BY parent"""):
        detail = json.loads(raw)
        if ((i, src, code, old, key) != tuple(detail[k] for k in (
                "ordinal", "source", "accession", "source_chemical_key", "chemical_key"))
                or type(i) is not int or detail["annotation_transfer"] or detail["flux_transfer"]
                or detail["missing"] or (state == "registered") != bool(child)):
            raise ValueError("Invalid ionic receipt: " + p)
        name, ions = _audit(db, p, i, src, code, old, key, detail, specs, proton)
        if child:
            if known[key] != [(child, 1)]:
                raise ValueError("Not a unique strict child: " + p)
            drawings = _existing(db, child, key, specs, currency)
            counts["reused"] += 1
        else:
            if key in known:
                raise ValueError("Already known column: " + p)
            child, drawings = _materialize(db, name, key, detail["terms"], ions, specs, graphs, currency)
            known[key].append((child, 1))
            counts["new"] += 1
        substitutions = {m: ion["intermediate"] for m, ion in ions.items()}
        evidence = dict(ordinal=i, source=src, accession=code, chemical_key=key, terms=detail["terms"],
                        registered_terms=drawings, original_terms=detail["original_terms"], source_chemical_key=old,
                        prior_key=detail["prior_key"],
                        protons=detail["protons"], annotation_transfer=False, flux_transfer=False,
                        evidence_basis=detail["evidence_basis"], original_decision=state)
        db.execute("INSERT INTO acid_added VALUES(?,?,?,?,?)",
                   (p, child, "r23_ionic_normalization" if extend else "r22_ionic_normalization",
                    dump(substitutions), dump(evidence)))
    n, ready = db.execute("SELECT count(*),coalesce(sum(ez_ready),0) FROM acid_equation").fetchone()
    compounds, = db.execute("SELECT count(*) FROM acid_compound").fetchone()
    return dict(links=sum(counts.values()), reused=counts["reused"], new_equations=n - baseline,
                new_compounds=compounds - prior_compounds, materials_ready=ready - available)


def register(db, *, extend=False):
    """Append a transaction-safe, origin-specific structural overlay only."""
    db.execute("SAVEPOINT acid_registry")
    try:
        with rdBase.BlockLogs():
            return _register(db, extend)
    except BaseException:
        db.execute("ROLLBACK TO acid_registry")
        raise
    finally:
        db.execute("RELEASE acid_registry")
