"""R10 phosphate-acid drawings: source replay and a local formal ionic notation.

Only an explicitly represented terminal P–OH can lose H+ here. The anion is
a bookkeeping convention, not a claim about its abundance or its transport.
No entry is a new reaction, molecule assignment, flux, or EC relationship.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json

from rdkit import Chem, rdBase

from .agd_expand_stereo import checked
from .agd_expand_witness import _seq
from .agd_formula_join import balance, signature
from .agd_reconcile_inorganic import _drawing, _original, _source_reader
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import digest, dump
from .agd_variant_phosphate import _ionize, _project


def _phosphate(spec):
    """R8's two-way O/H edit, restricted to unambiguous P(V) and unchanged stereo."""
    formula, charge, graph = spec
    ion = _ionize(graph, formula, charge)
    if not ion or any(site["element"] != "P" for site in ion["original_atom_sites"]):
        return None
    if any(edit[2:] != ["O", -1] for edit in ion["forward"]):
        return None
    keys = [Chem.MolToInchiKey(Chem.MolFromSmiles(g)) for g in (graph, ion["intermediate"])]
    if not all(keys) or keys[0].rsplit("-", 1)[0] != keys[1].rsplit("-", 1)[0]:
        return None
    return dict(ion, inchikeys=keys, id="P10_" + digest(ion["intermediate"]))


def _reader(db, candidates):
    """Permit the literal *source* acid in an original, never substitute its anion."""
    strict = _source_reader(db, {})

    @lru_cache(None)
    def read(source, code):
        normal = strict(source, code)
        if normal:
            return normal
        row = db.execute("""SELECT packet FROM annotation_molecule
            WHERE source=? AND accession=? AND issue='graph_formula_charge_or_stereo'""",
                         (source, code)).fetchone()
        if not row:
            return None
        obj = json.loads(row[0])
        if (obj.get("source") != source or obj.get("id") != code or obj.get("obsolete")
                or source == "MNX" and code in {"MNXM01", "MNXM02", "MNXM03"}):
            return None
        f, z = obj.get("formula"), obj.get("charge")
        if not f or z is None or not obj.get("smiles"):
            return None
        mol = _drawing(obj["smiles"], f, z)
        if not mol:
            return None
        g = Chem.MolToSmiles(mol)
        if g not in candidates:
            return None
        keys = [k for field in ("inchikey", "graph_inchikey") for k in _seq(obj.get(field)) if k]
        if keys and {k.removeprefix("InChIKey=") for k in keys} != {Chem.MolToInchiKey(mol)}:
            return None
        return g, f, z

    return read


def _originals(db, parent, key, reader):
    accepted, rejected = [], []
    for source, code, raw in db.execute("""SELECT source,accession,packet
            FROM annotation_origin JOIN annotation_source USING(source,accession)
            WHERE prior_id=? ORDER BY source,accession""", (parent,)):
        record = json.loads(raw)
        if record.get("source") != source or record.get("id") != code:
            raise ValueError("Inconsistent source: " + parent)
        reason = _original(record, key, reader)
        if reason == "exact_column":
            accepted.append(dict(source=source, accession=code, terms=record["terms"]))
        else:
            rejected.append(dict(source=source, accession=code, reason=reason))
    return accepted, rejected


def _cohort(db):
    allowed = set()
    for mid, raw in db.execute("SELECT mid,detail FROM variant_axis WHERE mode='unsupported_centres'"):
        axis = json.loads(raw)
        if axis["blockers"] == ["requires_ionic_replay"] and not axis["axes"]:
            allowed.add(mid)
    result = {}
    for parent, part, raw, detail in db.execute("""SELECT e.id,e.partition,e.terms,r.detail
            FROM annotation_equation e JOIN reconcile_decision r ON r.equation_id=e.id
            WHERE r.decision='missing_member' ORDER BY e.id"""):
        missing = set(json.loads(detail)["missing"])
        if missing and missing <= allowed:
            terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
            if not missing <= {m for m, _, _ in terms}:
                raise ValueError("Unknown missing participant: " + parent)
            result[parent] = part, terms, missing
    return result


def _ledger(terms, compounds, ions, proton):
    """Count actual terminal edits at each relative site, never net across a membrane."""
    local, initial = Counter(), Counter()
    for m, role, q in terms:
        if m in ions:
            local[role] -= q * (ions[m]["charge"] - compounds[m][1])
        if compounds[m][2] == "[H+]":
            if m != proton:
                raise ValueError("Unresolved proton identity")
            initial[role] += q
    roles = sorted({k for m, k, q in terms})
    return dict(original={str(k): str(initial[k]) for k in roles},
                change={str(k): str(local[k]) for k in roles},
                final={str(k): str(initial[k] + local[k]) for k in roles},
                net_change=str(sum(local.values())),
                transport_coupling_changed=len(roles) > 1 and any(local.values()))


def _audit(db, compounds, cohort, ions, proton):
    reader = _reader(db, {ion["original"] for ion in ions.values()})
    links = defaultdict(list)
    for parent, target in db.execute("""SELECT parent,target FROM ionic_trial
            WHERE decision='verified_column' ORDER BY parent,target"""):
        links[parent].append(target)
    counts, categories, authorities = Counter(), Counter(), Counter()
    recorded, overlap, changed = set(), 0, 0
    for parent, (part, terms, missing) in cohort.items():
        keys = [(compounds[m][2], k, q) for m, k, q in terms]
        key = signature(keys) if all(g for g, k, q in keys) else None
        if balance([(*compounds[m][:2], q) for m, k, q in terms]):
            raise ValueError("Unbalanced parent: " + parent)
        exact, rejected = _originals(db, parent, key, reader)
        blocked = sorted({m for m, k, q in terms if m not in missing and
                          (not compounds[m][2] or checked(compounds[m][2], *compounds[m][:2])
                           != compounds[m][2])})
        ledger = _ledger(terms, compounds, ions, proton)
        detail = dict(partition=part, terms=[[m, k, str(q)] for m, k, q in terms],
                      acid_edits={m: ions[m] for m in sorted(missing)}, protons=ledger,
                      originals=exact, rejected=rejected, other_blockers=blocked,
                      registered_targets=links[parent], flux_bounds=[0, 0], ec=[],
                      scope="formal_ionic_normalization_only", independent_ionic_evidence=False)
        if blocked:
            decision = "other_unresolved_participants"
        else:
            choices = {m: {"mid": ions[m]["id"]} for m in missing}
            calc = _project(terms, choices, compounds, proton)
            if (not calc or calc["proof"]["local_protons"] != ledger["change"]
                    or calc["proof"]["original_protons"] != ledger["original"]):
                raise ValueError("Phosphate replay failed: " + parent)
            sig = signature([(compounds[m][2], k, Fraction(q)) for m, k, q in calc["terms"]])
            detail.update(calculated_terms=calc["terms"], chemical_key=_encode_key(sig))
            if not exact:
                decision = "no_exact_original"
            else:
                decision = "source_backed_normalization"
                categories[part] += 1
                recorded.add(detail["chemical_key"])
                overlap += int(bool(links[parent]))
                changed += int(ledger["transport_coupling_changed"])
                authorities.update(r["source"] for r in exact)
        counts[decision] += 1
        db.execute("INSERT INTO ionic_phosphate VALUES(?,?,?)", (parent, decision, dump(detail)))
    return dict(parents=len(cohort), participants=len(ions), graphs=len({i["id"] for i in ions.values()}),
                decisions=dict(counts), confirmed_partitions=dict(categories),
                confirmed_normalizations=len(recorded), original_sources=dict(authorities),
                confirmed_overlap_registered=overlap, confirmed_transport_coupling_change=changed,
                scope="formal_ionic_normalization_only")


def build(db):
    """Append exactly one isolated audit row per R9 parent with only phosphate gaps."""
    cohort = _cohort(db)
    if len(cohort) != 244:
        raise ValueError("Changed R9 phosphate cohort")
    compounds = {m: (f, z, g) for m, f, z, g in db.execute(
        "SELECT id,formula,charge,smiles FROM annotation_compound ORDER BY id")}
    proton = next(m for m, spec in compounds.items() if spec == ("H", 1, "[H+]"))
    with rdBase.BlockLogs():
        ions = {}
        for m in sorted({m for _, _, missing in cohort.values() for m in missing}):
            ion = _phosphate(compounds[m])
            if not ion:
                raise ValueError("Cannot validate the R9 P(V) drawing: " + m)
            spec = ion["formula"], ion["charge"], ion["intermediate"]
            if compounds.setdefault(ion["id"], spec) != spec:
                raise ValueError("Conflicting ionic graph: " + m)
            ions[m] = ion
        db.execute("SAVEPOINT phosphate")
        try:
            db.execute("""CREATE TABLE ionic_phosphate(
                parent TEXT PRIMARY KEY REFERENCES annotation_equation,
                decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))
            ) WITHOUT ROWID""")
            stats = _audit(db, compounds, cohort, ions, proton)
        except BaseException:
            db.execute("ROLLBACK TO phosphate")
            raise
        finally:
            db.execute("RELEASE phosphate")
        return stats
