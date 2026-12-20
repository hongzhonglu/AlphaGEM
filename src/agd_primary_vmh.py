"""R23: compare VMH drawings with the archived BiGG model, not an MNX alias.

VMH supplies the literal SMILES, InChI and full key of the acid. Its *model*
composition is explicitly charged. Verify that separate convention on the
published column; never call the R22 intermediate a published VMH ion.
"""
from collections import Counter
import csv
from fractions import Fraction
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_acid_originals import _refs, _seq, _source_molecule
from .agd_ez_index import _molecule
from .agd_formula_join import balance
from .agd_formula_trace import _check
from .agd_primary_kegg import _check_acid
from .agd_variant_phosphate import _formula


_FOLDER = Path("outputs/agd-primary-vmh-20261221")
_PIN = "ff497861741fbef2922cfb50c426307056b274ad4c8440bf31b4c7493857d0f8"
_MET = "VMH_Metabolites.tsv"
_RXN = "VMH_Reactions.tsv"
_BIGG = "https://bigg.ucsd.edu/api/v2/universal/metabolites/"


def _table(path, ids):
    records = {}
    with path.open(encoding="latin-1", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            code = row["abbreviation"]
            if code in ids:
                if code in records:
                    raise ValueError("Duplicate VMH identifier: " + code)
                records[code] = row
    return records


def _terms(text):
    """Limited to explicit unit coefficients in one compartment."""
    sides = text.strip().split(" -> ")
    if len(sides) != 2:
        return []
    terms = []
    for q, side in zip((-1, 1), sides):
        for term in side.split(" + "):
            hit = re.fullmatch(r"(\w+)\[(\w+)\]", term)
            if not hit:
                return []
            terms.append((*hit.groups(), q))
    if len({s for c, s, q in terms}) != 1 or len({c for c, s, q in terms}) != len(terms):
        return []
    return terms


def _load(root, ids, reactions, bigg):
    base = Path(root) / _FOLDER
    manifest = json.loads(_check(base / "manifest.json", _PIN).read_bytes())
    files = {k: _check(base / k, v["sha256"]) for k, v in manifest.items()}
    if files.keys() != {_MET, _RXN} | {c + ".json" for c in bigg}:
        raise ValueError("Unexpected frozen VMH/BiGG coverage")
    equations = _table(files[_RXN], reactions)
    needed = ids | {c for rec in equations.values() for c, s, q in _terms(rec["formula"])}
    compounds = _table(files[_MET], needed)
    api = {}
    for c in bigg:
        key = c + ".json"
        receipt = manifest[key]
        obj = json.loads(files[key].read_bytes())
        if (receipt["status"] != 200 or receipt["url"] != _BIGG + c or receipt["final"] != _BIGG + c
                or not receipt["content_type"].startswith("application/json") or obj["bigg_id"] != c):
            raise ValueError("Unbound BiGG response: " + c)
        api[c] = obj
    return manifest, equations, compounds, api


def _name_conflict(mol, name):
    """Require one beta hydroxyl and its stated absolute configuration."""
    labels = re.findall(r"3\(([RS])\)-hydroxy", name, re.I)
    if not labels:
        return False
    centers = mol.GetSubstructMatches(Chem.MolFromSmarts("S-C(=O)-C-[C;X4](-[O;H1])-C"))
    if len(centers) != 1 or len(labels) != 1:
        return True
    current = dict(Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))
    return current.get(centers[0][4]) != labels[0].upper()


def _stereo_conflict(mol, slots):
    """Do not infer an unreported alkene isomerization along a retained acyl chain."""
    def alkene(g):
        return [str(b.GetStereo()) for b in g.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE and not b.IsInRing()
                and b.GetBeginAtom().GetAtomicNum() == b.GetEndAtom().GetAtomicNum() == 6]

    geometries = alkene(mol)
    # A set of E/Z labels cannot certify the positions in a polyene.
    if len(geometries) > 1 or any(g not in ("STEREOE", "STEREOZ") for g in geometries):
        return True
    return bool(geometries and any(alkene(other) not in ([], geometries)
                                    for t in slots if (other := Chem.MolFromSmiles(t["graph"]))))


def _drawn(row):
    """The drawing, not the chargedFormula field, defines the graph's actual charge."""
    mol, _ = _molecule(row.get("smile"))
    if (not mol or Chem.MolToInchi(mol) != row["inchiString"]
            or Chem.MolToInchiKey(mol) != row["inchiKey"]):
        return None
    return _source_molecule(row["smile"], _formula(mol), Chem.GetFormalCharge(mol),
                            Chem.MolToSmiles(mol), row["inchiKey"])


def _charged(row, mol):
    """Replay only the explicit terminal phosphate hydrogens; do not enumerate ions."""
    ion = Chem.RWMol(mol)
    sites = []
    if Chem.GetFormalCharge(mol) != int(row["charge"]):
        for i, *_ in mol.GetSubstructMatches(Chem.MolFromSmarts("[O;D1;H1;+0]-[P;D4;v5;+0](=O)")):
            a = ion.GetAtomWithIdx(i)
            a.SetNoImplicit(True)
            a.SetNumExplicitHs(0)
            a.SetFormalCharge(-1)
            sites.append(i)
        Chem.SanitizeMol(ion)
    if (_formula(ion), Chem.GetFormalCharge(ion)) != (row["chargedFormula"], int(row["charge"])):
        return None
    restored = Chem.RWMol(ion)
    for i in sites:
        a = restored.GetAtomWithIdx(i)
        a.SetNumExplicitHs(1)
        a.SetFormalCharge(0)
    Chem.SanitizeMol(restored)
    if Chem.MolToSmiles(restored) != Chem.MolToSmiles(mol):
        return None
    return Chem.MolToSmiles(ion), sites


def _column(terms, compounds, code, slot, slots):
    """Align every model participant to the source; only the witnessed acid differs."""
    net = {t["graph"]: t for t in slots}
    if len(net) != len(slots) or not terms:
        return
    scale = {Fraction(q) / Fraction(slot["coefficient"]) for c, site, q in terms if c == code}
    if len(scale) != 1:
        return
    scale, = scale
    proton = Fraction(net.pop("[H+]", {}).get("coefficient", 0)) * scale
    column, edits = [], {}
    for c, _, q in terms:
        rec = compounds.get(c)
        if not rec or not (mol := _drawn(rec)) or not (charged := _charged(rec, mol)):
            return
        graph, sites = charged
        formula, z = rec["chargedFormula"], int(rec["charge"])
        column.append((formula, z, q))
        if graph == "[H+]":
            proton -= q
            continue
        if c == code:
            proton -= q * (z - slot["charge"])
            graph = Chem.MolToSmiles(mol)
        source = net.pop(graph, None)
        if (not source or Fraction(source["coefficient"]) * scale != q
                or c != code and (formula, z) != (source["formula"], source["charge"])):
            return
        edits[c] = dict(mid=source["mid"], sites=sites)
    if not net and not proton and not balance(column):
        return dict(model_scale=str(scale), terminal_oxygen_edits=edits)


def _compare(db, parent, info, slot, refs, stock):
    manifest, equations, compounds, api = stock
    code = slot["preferred"].split(":")[1]
    rec = compounds.get(code)
    if not rec:
        return "no_vmh_record", None
    if not (mol := _drawn(rec)):
        if rec["inchiString"].startswith("InChI="):
            g = Chem.MolFromInchi(rec["inchiString"])
            if g and (_formula(g), str(Chem.GetFormalCharge(g))) != (rec["chargedFormula"], rec["charge"]):
                return "inconsistent_inchi_and_model_form", None
        return "no_verified_vmh_drawing", None
    if (_name_conflict(mol, rec["fullName"]) or rec["fullName"] != info["proofs"][slot["mid"]]["original"]["name"]):
        return "name_structure_conflict", None
    if _stereo_conflict(mol, info["ledger"]["slots"]):
        return "unexplained_alkene_geometry", None
    if (not _source_molecule(rec["smile"], slot["formula"], slot["charge"], slot["graph"], slot["inchikey"])
            or slot["source_id"] not in _seq(refs.get("metanetx.chemical"))):
        return "different_vmh_graph", None
    origin = info["ledger"]["preferred"]
    if not origin.startswith("biggR:") or not slot["preferred"].startswith("biggM:"):
        return "no_independent_model_crosscheck", None
    rid = origin.split(":")[1]
    if rid not in equations:
        return "missing_original_reaction", None
    text = equations[rid]["formula"]
    terms = _terms(text)
    obj = api[code]
    sites = {s["bigg_id"] for s in obj["compartments_in_models"] if s["model_bigg_id"] == "Recon3D"}
    bigg = db.execute("""SELECT packet FROM annotation_origin JOIN annotation_source USING(source,accession)
        WHERE prior_id=? AND source='BiGG' AND accession=?""", (parent, rid)).fetchone()
    model = json.loads(bigg[0]) if bigg else {}
    if (code not in _seq(refs.get("bigg.metabolite")) or obj["name"] != rec["fullName"]
            or obj["formulae"] != [rec["chargedFormula"]] or obj["charges"] != [int(rec["charge"])]
            or not model.get("xml_confirmed") or model["id"] != rid or model["source"] != "BiGG"
            or not any(c == code and s in sites for c, s, q in terms)
            or sorted(model["terms"]) != sorted([f"{c}_{s}", s, str(q)] for c, s, q in terms)):
        return "unconfirmed_bigg_model_correspondence", None
    alignment = _column(terms, compounds, code, slot, info["ledger"]["slots"])
    if not alignment or info["protons"]["transport_coupling_changed"]:
        return "unconfirmed_charged_column", None
    return "verified_acid", dict(
        source="VMH", accession=code, form="acid", shared_mnx_origin=True,
        graph=slot["graph"], inchikey=rec["inchiKey"], inchi=rec["inchiString"],
        formula=slot["formula"], charge=slot["charge"], names=[rec["fullName"]],
        provenance="COBRA.papers/Recon3D_star", equation=text, reaction_accession=rid,
        model_form=dict(chargedFormula=rec["chargedFormula"], charge=int(rec["charge"]),
                        ion_record_verified=False, **alignment),
        originals={k: manifest[k] for k in (_MET, _RXN, code + ".json")}, manifest_sha256=_PIN)


def collect(root, db):
    """Verify the author tables per equation; never promote a shared accession alone."""
    items, bigg, ids, reactions, parents = {}, set(), set(), set(), {}
    for p, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent"""):
        info = json.loads(raw)
        for t in info["ledger"]["slots"]:
            m = t["mid"]
            ns, _, code = t["preferred"].partition(":")
            if m not in info["missing"] or ns not in {"biggM", "vmhM"}:
                continue
            if (p, m) in items or not code:
                raise ValueError("Ambiguous VMH slot: " + p)
            if ns == "biggM":
                bigg.add(code)
            ids.add(code)
            reactions.add(info["ledger"]["preferred"].split(":")[1])
            items[p, m] = t, info
            parents[p] = set(info["missing"])
    stock = _load(root, ids, reactions, bigg)
    refs = _refs(db, {m for _, m in items})
    hits, decisions, failures = {}, Counter(), []
    with rdBase.BlockLogs():
        for (p, m), (slot, row) in sorted(items.items()):
            _check_acid(slot, row["proofs"][m])
            status, proof = _compare(db, p, row, slot, refs[m], stock)
            decisions[status] += 1
            if proof:
                hits[p, m] = [proof]
            else:
                failures.append(dict(parent=p, mid=m, source="VMH", accession=slot["preferred"].split(":")[1],
                                     reason=status))
    pins = {str(_FOLDER / "manifest.json"): _PIN,
            **{str(_FOLDER / k): rec["sha256"] for k, rec in stock[0].items()}}
    return hits, dict(reviewed=len(items), compounds=len(ids), parents=len(parents),
                      confirmed_compounds=len({m for _, m in hits}), confirmed_slots=len(hits),
                      covered_parents=len({p for p, _ in hits}),
                      complete_parents=sum(all((p, m) in hits for m in ms) for p, ms in parents.items()),
                      decisions=dict(decisions), failures=failures, inputs=pins, sha256=pins)
