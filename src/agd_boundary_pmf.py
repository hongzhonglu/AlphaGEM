"""R14: associate, never fuse, a PMF column and a publisher's registered transfer.

MNXM01 and MNXM1 share identifiers but have distinct roles. Validate the MNX
column and the independent source in their own vocabularies. Only the one
unchanged cargo's structure may be related by a reversible representation.
No balancing proton, species, EC, direction or membrane label is inferred.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_expand_witness import _FROZEN, _XREF, _strict
from .agd_formula_join import balance, signature
from .agd_formula_residual import _form
from .agd_formula_trace import _check
from .agd_position_rules import assess
from .agd_reconcile_columns import _publisher
from .agd_replay_forms import _screen
from .agd_rescue_equations import _column
from .agd_union_catalogue import _encode_key, _tautomer
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_variant_sources import _equal


_SCHEMA = (
    """CREATE TABLE boundary_pmf(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
       decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE boundary_pmf_trial(parent TEXT REFERENCES boundary_pmf,
       child TEXT REFERENCES annotation_equation,decision TEXT NOT NULL,
       substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
       detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,child)) WITHOUT ROWID""",
    """CREATE TABLE boundary_pmf_origin(parent TEXT REFERENCES boundary_pmf,
       source TEXT,accession TEXT,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
       PRIMARY KEY(parent,source,accession),
       FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID""",
)
# These publishers name a distinct free proton explicitly, including its side.
_PUBLISHERS = {"ModelSEED": ("cpd00067", "seed.compound", "seedR:"),
               "MetaCyc": ("PROTON", "metacyc", "metacycR:")}


def _definitions(root):
    path = _check(Path(root) / "var/reaction-integration" / _XREF, _FROZEN[_XREF])
    names = {}
    with path.open() as stream:
        for line in stream:
            if line.startswith(("MNXM01\t", "MNXM1\t")):
                mid, ref, label = line.rstrip("\n").split("\t", 2)
                if ref == mid:
                    names[mid] = label
            if len(names) == 2:
                break
    if ("Proton Motive Force" not in names.get("MNXM01", "") or
            "balancing chemical equations" not in names.get("MNXM1", "")):
        raise ValueError("Missing distinct MNX definitions")
    return names


def _pair(terms, carrier):
    """One cargo and one carrier each cross two sites; retain their signed ratio."""
    if len(terms) != 4:
        return None
    roles = defaultdict(dict)
    for code, role, amount in terms:
        role = str(role)
        try:
            q = Fraction(amount)
        except (ValueError, TypeError, ZeroDivisionError):
            return None
        if (code in roles[role] or not q or role in {"", "?", "None", "unassigned"}
                or code in {"MNXM1", "MNXM02", "MNXM03", "WATER"}):
            return None
        roles[role][code] = q
    if len(roles) != 2:
        return None
    a, b = roles.values()
    if len(a) != 2 or carrier not in a or a != {m: -q for m, q in b.items()}:
        return None
    cargo, = a.keys() - {carrier}
    return cargo, a[cargo] / a[carrier]


def _cargo_form(left, right):
    """A different ion on each side cannot be corrected with additional protons."""
    _, f, z, a = left
    _, ff, zz, b = right
    if z is None or not _equal(f, z, ff, zz):
        return "cargo_composition_change", {}
    for spec in (left, right):
        g = spec[3]
        if (g == "[H+]" or _screen(spec, g, True) or assess(spec[0], g, g)[0] == "conflict"):
            return "non_strict_or_conflicting_cargo", {}
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(a))
    if not key or key != Chem.MolToInchiKey(Chem.MolFromSmiles(b)):
        return "different_cargo_key", {}
    if a == b:
        return "identical", dict(key=key)
    status, forward = _form(a, b, f, z)
    if status == "verified_form":
        reverse, proof = _form(b, a, ff, zz)
        if reverse == "verified_form":
            return "reversible_form", dict(key=key, forward=forward, reverse=proof)
    tautomer = _tautomer(a, b)
    if tautomer:
        return "reversible_tautomer", tautomer
    return "no_reversible_edit", {}


def _same_molecule(db, source, code, spec):
    row = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
        WHERE source=? AND accession=?""", (source, code)).fetchone()
    if not row or row[2] or row[1] != spec[3]:
        return False
    node = json.loads(row[0])
    key = node.get("inchikey") or node.get("historical_inchikey")
    return (node.get("source") == source and node["id"] == code and not node.get("obsolete") and key
            and _equal(spec[1], spec[2], node.get("formula"), node.get("charge"))
            and _strict(node["smiles"], spec[1], spec[2], key) == spec[3])


def _parent(terms, markers, mnx):
    if (mnx.get("issue") != "proton_motive_force" or not mnx.get("transport")
            or mnx.get("balance_flag") != "B" or mnx.get("source") != "MNX"):
        return None
    if [[m, k, str(q)] for m, k, q in _column(mnx["equation"])] != mnx["terms"]:
        return None
    original = _pair(mnx["terms"], "MNXM01")
    # Use a token distinct from all molecular structures, including [H+].
    parent = _pair([("PMF" if m in markers else m, k, q) for m, k, q in terms], "PMF")
    if not original or not parent or original[1] != parent[1]:
        return None
    return parent[0], original[0], original[1]



def _review(db, parent, mnx, source, rec, child, markers, specs):
    row = db.execute("""SELECT partition,strict_structure,terms,chemical_key
        FROM annotation_equation WHERE id=?""", (child,)).fetchone()
    if not row or row[0] != "transport" or not row[1]:
        return "not_strict_transport", {}, {}
    reason, proof = _publisher(db, source, rec, row[3], True)
    if reason != "exact_original":
        return reason, {}, {}
    if not parent or source not in _PUBLISHERS:
        return "outside_single_cargo_proof", {}, {}
    if (source == "ModelSEED" and rec.get("status") != "OK"
            or source == "MetaCyc" and rec.get("selected") != "history"):
        return "unverified_publisher_status", {}, {}
    carrier, namespace, prefix = _PUBLISHERS[source]
    code = rec["id"]
    if (code not in mnx["refs"].get(source, [])
            or (mnx["id"] not in rec["refs"].get("MNX", []) and mnx["preferred"] != prefix + code)):
        return "missing_reaction_link", {}, {}
    slots, issue = _parse(rec["equation"], "history")
    if issue or slots != rec["terms"]:
        return "publisher_text_disagrees", {}, {}
    terms = json.loads(row[2])
    ions = {m for m, k, q in terms if specs[m][1:] == ("H", 1, "[H+]") and specs[m][0] != "PMF"}
    if len(ions) != 1 or any(m in markers for m, k, q in terms):
        return "missing_unique_free_proton", {}, {}
    proton, = ions
    original = _pair(slots, carrier)
    target = _pair(terms, proton)
    mid, mnxm, ratio = parent
    if not original or not target or ratio != target[1] or ratio != original[1]:
        return "different_coupling", {}, {}
    key = signature([(specs[m][3], k, Fraction(q)) for m, k, q in terms])
    if (not key or _encode_key(key) != row[3]
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q in terms])):
        return "child_column_disagrees", {}, {}
    right, publisher = target[0], original[0]
    row = db.execute("SELECT annotations FROM metabolite WHERE id=?", (mid,)).fetchone()
    links = json.loads(row[0]).get("cross_references", {}) if row else {}
    if mnxm not in links.get("metanetx.chemical", []) or publisher not in links.get(namespace, []):
        return "missing_cargo_link", {}, {}
    form, details = _cargo_form(specs[mid], specs[right])
    if form not in {"identical", "reversible_form", "reversible_tautomer"}:
        return form, {}, {}
    if not (_same_molecule(db, "MNX", mnxm, specs[mid])
            and _same_molecule(db, source, publisher, specs[right])
            and _same_molecule(db, source, carrier, specs[proton])):
        return "unverified_source_molecule", {}, {}
    return ("verified", {mid: specs[right][3]},
            dict(publisher=proof, ratio=str(ratio), child_terms=terms, form=form,
                 edit=details, parent_cargo=[mid, mnxm], child_cargo=[right, publisher]))


def _audit(db):
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute(
        "SELECT id,name,formula,charge,smiles FROM annotation_compound")}
    parents = {}
    for pid, raw in db.execute("SELECT parent,detail FROM replay_space WHERE mode='blocked'"):
        blockers = json.loads(raw)["blockers"]
        if "abstract_pmf" in blockers.values():
            parents[pid] = blockers
    markers = {m for v in parents.values() for m, reason in v.items() if reason == "abstract_pmf"}
    if any(specs[m][0] != "PMF" for m in markers):
        raise ValueError("PMF marker is not an abstract source participant")
    origins = defaultdict(list)
    for parent, source, code in db.execute("SELECT DISTINCT prior_id,source,accession FROM annotation_origin"):
        if parent in parents:
            origins[parent].append((source, code))
    states, reasons, forms = Counter(), Counter(), Counter()
    for pid, blockers in sorted(parents.items()):
        records = {}
        for source, code in sorted(origins[pid]):
            raw, state, child = db.execute("""SELECT packet,decision,equation_id
                FROM annotation_source WHERE source=? AND accession=?""", (source, code)).fetchone()
            rec = json.loads(raw)
            if source != rec.get("source") or code != rec.get("id"):
                raise ValueError(f"Origin mismatch: {pid} {source} {code}")
            records[source, code] = (rec, state, child)
        mnx, = (r for (s, _), (r, _, _) in records.items() if s == "MNX")
        raw, category = db.execute("SELECT terms,partition FROM annotation_equation WHERE id=?", (pid,)).fetchone()
        terms = json.loads(raw)
        parent = _parent(terms, markers, mnx) if category == "transport" else None
        witnesses = defaultdict(list)
        changes, origin_rows = {}, []
        for (source, code), (rec, state, child) in records.items():
            detail = dict(baseline=state, child=child)
            if source == "MNX":
                reason = "abstract_mnx"
            elif rec.get("projection") or source in {"VMH", "SABIO-RK"}:
                reason = "projection"
            elif not child:
                reason = state
            else:
                reason, subst, proof = _review(db, parent, mnx, source, rec, child, markers, specs)
                if reason == "verified":
                    if changes.setdefault(child, subst) != subst:
                        raise ValueError(f"Inconsistent publisher evidence for {pid} {child}")
                witnesses[child].append(dict(source=source, code=code, result=reason, proof=proof))
            reasons[reason] += 1
            origin_rows.append((pid, source, code, reason, dump(detail)))
        decision = ("ambiguous" if len(changes) > 1 else "registered" if changes else
                    "no_matching_publisher" if witnesses else "no_registered_original")
        states[decision] += 1
        detail = dict(mnx=mnx["id"], mnx_terms=mnx["terms"], terms=terms, blockers=blockers,
                      supported=sorted(changes), sources=len(records), children=len(witnesses))
        db.execute("INSERT INTO boundary_pmf VALUES(?,?,?)", (pid, decision, dump(detail)))
        db.executemany("INSERT INTO boundary_pmf_origin VALUES(?,?,?,?,?)", origin_rows)
        for child, items in sorted(witnesses.items()):
            result = decision if child in changes else "rejected"
            if result == "registered":
                forms[next(item["proof"]["form"] for item in items if item["result"] == "verified")] += 1
            db.execute("INSERT INTO boundary_pmf_trial VALUES(?,?,?,?,?)",
                       (pid, child, result, dump(changes.get(child, {})), dump(dict(witnesses=items))))
    return dict(parents=len(parents), decisions=dict(states), origins=dict(reasons), forms=dict(forms))


def audit(root, db):
    """Attach only independent existing equations; preserve the outer transaction."""
    defs = _definitions(root)
    db.execute("SAVEPOINT pmf_review")
    try:
        for stmt in _SCHEMA:
            db.execute(stmt)
        with rdBase.BlockLogs():
            report = _audit(db)
    except BaseException:
        db.execute("ROLLBACK TO pmf_review")
        raise
    finally:
        db.execute("RELEASE pmf_review")
    return dict(report, definitions=defs)
