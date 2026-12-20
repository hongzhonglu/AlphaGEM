"""Recover MetaCyc acid drawings from two distinct ModelSEED archives.

The structure archive gives the signed acid and its composition. The history
table's SMILES and full key are for the ion, but its formula belongs to the
acid and its charge is unknown. Require both graphs *and* both complete
equations; never reinterpret the historical formula or infer an EC.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_formula_join import balance
from .agd_formula_sources import _FROZEN
from .agd_formula_trace import _check
from .agd_ionic_assignments import _signature
from .agd_ionic_phosphate import _phosphate
from .agd_rescue_equations import _PINS, _SRC
from .agd_union_external import _DIR, _RAW, _parse, _table
from .agd_union_prepare import digest
from .agd_witness_labels import _source_molecule


_STRUCTURES = _SRC + "MetaCyc/smiles.tsv"
_HISTORY = _DIR["MetaCyc"] + "/MetaCyc_compounds.tsv"
_EQUATIONS = _DIR["MetaCyc"] + "/MetaCyc_reactions.tsv"
_XREF = "full/reference-snapshots/mnx45-chem_xref.tsv"
_FILES = {
    _STRUCTURES: _PINS[_STRUCTURES], _XREF: _FROZEN[_XREF],
    _HISTORY: "bc27ce62e7411f0b4b7eabdc170763c058919755d0e586bdd8af0120d2304a0a",
    _EQUATIONS: "0959abe127b0075b97baa1e44403dcf11bb3e6cb4aded5856c2796937a01dffa",
}
_SOURCES = {"metacycM": "MetaCyc", "biggM": "BiGG", "sabiorkM": "SABIO-RK", "vmhM": "VMH"}


def _pick(path, key, wanted):
    records = {}
    for row in _table(path):
        code = row[key]
        if code in wanted:
            if code in records:
                raise ValueError("Ambiguous archived compound or equation: " + code)
            records[code] = row
    return records


def _archives(root, cases):
    paths = {name: _check(Path(root) / _RAW / name, sha) for name, sha in _FILES.items()}
    ids = {row["ledger"]["preferred"].removeprefix("metacycR:") for row in cases.values()}
    equations = _pick(paths[_EQUATIONS], "id", ids)
    wanted = {m for r in equations.values() for m, _, _ in _parse(r["equation"], "history")[0]}
    history = _pick(paths[_HISTORY], "id", wanted)
    structures = _pick(paths[_STRUCTURES], "external_id", wanted)
    refs = defaultdict(set)
    with paths[_XREF].open() as stream:
        for line in stream:
            code, _, rest = line.partition("\t")
            if code.startswith(("metacycM:", "metacyc.compound:")) and code.split(":")[1] in wanted:
                refs[code].add(rest.split("\t")[0])
    return equations, history, structures, refs


def _member(slot, proof, acid, history):
    """Each snapshot must reproduce its own drawn identity without field splicing."""
    code = slot["preferred"].removeprefix("metacycM:")
    f, z, g, key = (slot[k] for k in ("formula", "charge", "graph", "inchikey"))
    old = proof["original"]
    mol = _source_molecule(acid["smiles"], f, z, g, key)
    if (not mol or proof["evidence"] or slot["preferred"] != "metacycM:" + code
            or proof["source_id"] != slot["source_id"]
            or (acid["external_id"], acid["formula"], acid["charge"]) != (code, f, str(z))
            or (old["formula"], old["charge"], old["graph"], old["inchikey"]) != (f, z, g, key)
            or history["id"] != code or old["name"] not in history["names"].split("|")
            or history["charge"] != "10000000" or history["formula"] != f):
        return
    ion = _phosphate((f, z, g))
    if (not ion or ion["inchikeys"] != [key, history["inchikey"]]
            or (ion["id"], ion["intermediate"], ion["formula"], ion["charge"], history["inchikey"])
            != tuple(proof[k] for k in ("id", "graph", "formula", "charge", "inchikey"))
            or any(ion[k] != proof[k] for k in ("forward", "reverse"))
            or ion["original_atom_sites"] != proof["sites"]
            or not _source_molecule(history["smiles"], proof["formula"], proof["charge"],
                                    proof["graph"], history["inchikey"])):
        return
    return dict(source="MetaCyc", accession=code, form="acid", names=history["names"].split("|"),
                graph=g, inchikey=key, inchi=Chem.MolToInchi(mol), formula=f, charge=z,
                provenance="ModelSEED Structures/MetaCyc", shared_mnx_origin=True,
                history=dict(graph=history["smiles"], inchikey=history["inchikey"],
                             charge=history["charge"], formula=history["formula"],
                             formula_is_acid=True, charge_unknown=True, ion_record_verified=False))


def _review(db, parent, row, stock):
    equations, history, structures, refs = stock
    rid = row["ledger"]["preferred"].removeprefix("metacycR:")
    record = db.execute("""SELECT packet FROM annotation_source JOIN annotation_origin USING(source,accession)
        WHERE prior_id=? AND source='MetaCyc' AND accession=?""", (parent, rid)).fetchone()
    if (not record or rid not in equations or row["ledger"]["preferred"] != "metacycR:" + rid
            or row["protons"]["transport_coupling_changed"] or row["protons"]["net_change"] != "0"):
        return {}
    published = json.loads(record[0])
    equation = equations[rid]["equation"]
    terms, issue = _parse(equation, "history")
    if (issue or published["source"] != "MetaCyc" or published["id"] != rid or published.get("projection")
            or published["selected"] != "history" or published["equation"] != equation
            or published["terms"] != terms or published["refs"].get("MNX") != [row["accession"]]
            or {k for _, k, _ in terms} != {"0"}):
        return {}
    acid_slots, ion_slots, left, right, witnesses = [], [], [], [], {}
    for code, role, q in terms:
        acid, previous = structures.get(code), history.get(code)
        if not acid or not previous:
            return {}
        mol = Chem.MolFromSmiles(acid["smiles"])
        if not mol:
            return {}
        g = Chem.MolToSmiles(mol)
        choices = [s for s in row["ledger"]["slots"] if (s["graph"], str(s["role"]), s["coefficient"])
                   == (g, role, q)]
        if len(choices) != 1:
            return {}
        slot, = choices
        m, f, z = slot["mid"], slot["formula"], slot["charge"]
        if (acid["formula"] != f or acid["charge"] != str(z)
                or not _source_molecule(g, f, z, g, slot["inchikey"])):
            return {}
        acid_slots.append([m, int(role), q, g])
        left.append((f, z, Fraction(q)))
        if m in row["proofs"]:
            if any(refs.get(ns + code) != {slot["source_id"]} for ns in ("metacycM:", "metacyc.compound:")):
                return {}
            proof = row["proofs"][m]
            witness = _member(slot, proof, acid, previous)
            if not witness:
                return {}
            witness.update(equation=equation, reaction_accession=rid,
                           fingerprint=digest([_FILES, equations[rid], acid, previous]))
            witnesses[m] = [witness]
            g, f, z = proof["graph"], proof["formula"], proof["charge"]
        elif (previous["formula"] != f or previous["inchikey"] != slot["inchikey"]
              or not _source_molecule(previous["smiles"], f, z, g, previous["inchikey"])):
            return {}
        ion_slots.append([m, int(role), q, g])
        right.append((f, z, Fraction(q)))
    if (set(witnesses) != set(row["missing"]) or balance(left) or balance(right)
            or sorted(acid_slots) != sorted(row["original_terms"]) or sorted(ion_slots) != sorted(row["terms"])
            or _signature(acid_slots)[1] != row["source_chemical_key"]
            or _signature(ion_slots)[1] != row["chemical_key"]):
        return {}
    return witnesses


def collect(root, db):
    """Count each distinct molecule once for coverage; bind evidence per original."""
    inventory, cases, reasons, failures = defaultdict(set), {}, Counter(), []
    for parent, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent"""):
        row = json.loads(raw)
        for slot in row["ledger"]["slots"]:
            mid = slot["mid"]
            ns, _, code = slot["preferred"].partition(":")
            if mid not in row["missing"] or ns not in _SOURCES:
                continue
            source = _SOURCES[ns]
            if source == "MetaCyc":
                cases[parent] = row
                continue
            elif source == "BiGG":
                packets = [json.loads(v) for v, in db.execute("""SELECT packet FROM annotation_molecule
                    WHERE source='BiGG' AND accession GLOB ?""", (code + "_*",))]
                if not packets or any(v["inchikey"] or v["smiles"] for v in packets):
                    raise ValueError("Changed BiGG molecule inventory: " + code)
                reason = "no_publisher_graph_or_key"
            else:
                packet, = db.execute("""SELECT packet FROM annotation_molecule WHERE source=? AND accession=?""",
                                     (source, slot["preferred"])).fetchone()
                if json.loads(packet).get("mnx_projection") != [slot["source_id"]]:
                    raise ValueError("Changed MNX projection: " + slot["preferred"])
                reason = "mnx_projection_only"
            inventory[source].add(mid)
            failures.append(dict(parent=parent, mid=mid, source=source, accession=code, reason=reason))
            reasons[reason] += 1
    stock = _archives(root, cases)
    hits = {}
    with rdBase.BlockLogs():
        for parent, row in cases.items():
            found = _review(db, parent, row, stock)
            hits.update({(parent, m): evidence for m, evidence in found.items()})
            for slot in row["ledger"]["slots"]:
                m = slot["mid"]
                if m not in row["missing"] or not slot["preferred"].startswith("metacycM:"):
                    continue
                inventory["MetaCyc"].add(m)
                if m in found:
                    reasons["verified_acid"] += 1
                else:
                    reasons["no_complete_dual_archive"] += 1
                    failures.append(dict(parent=parent, mid=m, source="MetaCyc",
                                         accession=slot["preferred"].split(":")[1],
                                         reason="no_complete_dual_archive"))
    pins = {str(_RAW / name): sha for name, sha in _FILES.items()}
    return hits, dict(inputs=pins, sha256=pins, reviewed=sum(reasons.values()), failures=failures,
                      confirmed_slots=len(hits), confirmed_compounds=len({m for p, m in hits}),
                      molecules={s: len(m) for s, m in sorted(inventory.items())}, decisions=dict(reasons),
                      hits=len(hits), parents=len({p for p, m in hits}))
