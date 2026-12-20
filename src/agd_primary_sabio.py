"""R23 SABIO-RK source graphs for the remaining MNX phosphate receipts.

A standard InChI can normalize tautomers. Its regenerated drawing is not a
second published structure. Never fill in a missing fixed-H drawing by key.
"""
from collections import Counter
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.parse import quote

from rdkit import Chem, rdBase

from .agd_acid_originals import _refs, _seq, _source_molecule
from .agd_formula_trace import _check
from .agd_primary_kegg import _check_acid


_FOLDER = Path("outputs/agd-primary-sabio-20261221")
_PIN = "bd59e9daa3210833fab776740a3e8c6148a01e6ab69b7ff5f294b2a4538626d3"
_URL = "https://sabiork.h-its.org/api/sabio/compound/{}/entity-website"
_PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
_PUB = _FOLDER / "pubchem"
_PUB_PIN = "46d7bf49cf87d9fa9c3875e7d167e805f5c573bbed43101ccde8fe12d892c9c6"


def _load(root, ids):
    manifest = json.loads(_check(root / _FOLDER / "manifest.json", _PIN).read_bytes())
    if manifest.keys() != ids:
        raise ValueError("Changed SABIO-RK primary population")
    entries = {}
    for code, receipt in manifest.items():
        url = _URL.format(code)
        if (not re.fullmatch("[1-9][0-9]*", code)
                or receipt.get("url") != url or receipt.get("final") != url
                or receipt.get("status") != 200 or not receipt.get("date") or not receipt.get("utc")
                or receipt.get("content_type", "").split(";")[0] != "application/json"):
            raise ValueError("Invalid SABIO-RK receipt: " + code)
        file = _FOLDER / (code + ".json")
        data = json.loads(_check(root / file, receipt["sha256"]).read_bytes())["data"]
        if str(data["id"]) != code or data["redirect_id"] is not None:
            raise ValueError("Changed SABIO-RK identity: " + code)
        entries[code] = data, dict(receipt, file=str(file))
    return entries


def _pubchem(root, code, data, slot, manifest):
    """Exact dual lookup, then compare the deposited 2-D graph and stereo SMILES."""
    files = {}

    def read(name, query, mime):
        ref = manifest[name]
        url = _PUG + query
        if (ref.get("url") != url or ref.get("final") != url or ref.get("status") != 200
                or not ref.get("date") or not ref.get("utc") or ref.get("content_type") != mime):
            raise ValueError("Invalid PubChem receipt: " + name)
        path = _PUB / name
        files[name] = dict(ref, file=str(path))
        return _check(root / path, ref["sha256"]).read_bytes()

    key = Chem.InchiToInchiKey(data["inchi"][0])
    hits = []
    for mode, value in (("name", data["name"]), ("inchikey", key)):
        query = mode + "/" + quote(value, safe="") + "/property/InChIKey,MolecularFormula,SMILES,Title/JSON"
        content = read(code + "-" + mode + ".json", query, "application/json")
        records = json.loads(content)["PropertyTable"]["Properties"]
        if len(records) != 1:
            return "nonunique_pubchem_lookup", None
        hits.append(records[0])
    hit = hits[0]
    cid = str(hit["CID"])
    links = {x["ext_id"] for x in data["external_links"] if x["ext_name"] == "pubchem_compound"}
    if (hit != hits[1] or not re.fullmatch("[1-9][0-9]*", cid) or links and links != {cid}
            or hit["Title"].casefold() != data["name"].casefold() or hit["InChIKey"] != key
            or hit["MolecularFormula"] != slot["formula"]):
        return "inconsistent_pubchem_lookup", None
    raw = read(code + "-original.sdf", "cid/" + cid + "/record/SDF?record_type=2d", "chemical/x-mdl-sdfile")
    records = list(Chem.ForwardSDMolSupplier(BytesIO(raw), strictParsing=True))
    if len(records) != 1 or not records[0] or raw.rstrip().splitlines().count(b"$$$$") != 1:
        return "unreadable_pubchem_drawing", None
    mol, = records
    fields = dict(COMPOUND_CID=cid, IUPAC_INCHIKEY=key, IUPAC_INCHI=data["inchi"][0],
                  MOLECULAR_FORMULA=slot["formula"], TOTAL_CHARGE=str(slot["charge"]), SMILES=hit["SMILES"],
                  COMPONENT_COUNT="1", ATOM_UDEF_STEREO_COUNT="0", BOND_UDEF_STEREO_COUNT="0")
    if (mol.GetProp("_Name") != cid or Chem.MolToSmiles(mol) != slot["graph"]
            or Chem.GetFormalCharge(mol) != slot["charge"] or Chem.MolToInchi(mol) != data["inchi"][0]
            or any(not mol.HasProp("PUBCHEM_" + k) or mol.GetProp("PUBCHEM_" + k) != v
                   for k, v in fields.items())):
        return "conflicting_pubchem_drawing", None
    return "pubchem_graph", dict(cid=cid, match="name_and_inchikey", title=hit["Title"],
                                  smiles=hit["SMILES"], originals=files, manifest_sha256=_PUB_PIN)


def _compare(code, entry, slot, refs, supplemental=None):
    data, receipt = entry
    if (slot["preferred"] != "sabiorkM:" + code or code not in _seq(refs.get("sabiork.compound"))
            or slot["source_id"] not in _seq(refs.get("metanetx.chemical"))):
        return "missing_direct_link", None
    links = {x["ext_id"] for x in data["external_links"] if x["ext_name"] == "metanetx_compound"}
    if links and links != {slot["source_id"]}:
        return "conflicting_mnx_backlink", None
    if not data["name"] or not data["date_modified"] or len(data["inchi"]) != 1:
        return "no_unique_structure", None
    inchi, = data["inchi"]
    key, graph, f, z = (slot[k] for k in ("inchikey", "graph", "formula", "charge"))
    if (not inchi.startswith("InChI=1S/") or Chem.InchiToInchiKey(inchi) != key
            or data["inchi_key"] not in ([], [key])):
        return "conflicting_full_key", None
    decoded = Chem.MolFromInchi(inchi)
    if (not decoded or Chem.MolToInchi(decoded) != inchi or Chem.GetFormalCharge(decoded) != z
            or not _source_molecule(Chem.MolToSmiles(decoded), f, z, graph, key)):
        return "different_inchi_drawing", None
    external = None
    if not data["smiles"]:
        if not supplemental:
            return "standard_inchi_without_source_drawing", None
        root, files = supplemental
        state, external = _pubchem(root, code, data, slot, files)
        if not external:
            return state, None
        smiles = external["smiles"]
    elif len(data["smiles"]) != 1:
        return "ambiguous_source_drawing", None
    else:
        smiles, = data["smiles"]
    drawing = _source_molecule(smiles, f, z, graph, key)
    if not drawing or Chem.MolToInchi(drawing) != inchi:
        return "different_published_drawing", None
    fixed = Chem.MolToInchi(drawing, options="/FixedH")
    if not fixed or fixed != Chem.MolToInchi(decoded, options="/FixedH"):
        return "different_fixed_hydrogens", None
    evidence = dict(source="SABIO-RK", accession=code, form="acid", shared_mnx_origin=True,
                    names=[data["name"], *data["synonyms"]], graph=graph, formula=f, charge=z,
                    inchi=inchi, inchikey=key, published_smiles=None if external else smiles, fixed_h_inchi=fixed,
                    published_inchikey=key if data["inchi_key"] else None,
                    mnx_backlink=slot["source_id"] if links else None, date_modified=data["date_modified"],
                    originals=receipt, manifest_sha256=_PIN)
    if external:
        evidence["pubchem"] = external
        return "exact_acid_pubchem", evidence
    return "exact_acid", evidence


def collect(root, db):
    """Verify each original SABIO-RK acid on its addressed R22 column only."""
    slots, missing = {}, {}
    for parent, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent"""):
        row = json.loads(raw)
        for slot in row["ledger"]["slots"]:
            mid = slot["mid"]
            if mid not in row["missing"] or not slot["preferred"].startswith("sabiorkM:"):
                continue
            if (parent, mid) in slots:
                raise ValueError("Duplicate SABIO-RK slot: " + parent)
            slots[parent, mid] = slot["preferred"].split(":")[1], slot, row["proofs"][mid]
            missing[parent] = set(row["missing"])
    ids = {v[0] for v in slots.values()}
    entries = _load(Path(root), ids)
    extra = json.loads(_check(Path(root) / _PUB / "manifest.json", _PUB_PIN).read_bytes())
    wanted = {cid + suffix for cid, (data, _) in entries.items() if not data["smiles"]
              for suffix in ("-name.json", "-inchikey.json", "-original.sdf")}
    if extra.keys() != wanted:
        raise ValueError("Changed PubChem supplemental archive")
    refs = _refs(db, {mid for _, mid in slots})
    hits, failures, decisions = {}, [], Counter()
    with rdBase.BlockLogs():
        for (parent, mid), (code, slot, proof) in sorted(slots.items()):
            _check_acid(slot, proof)
            verdict, evidence = _compare(code, entries[code], slot, refs[mid], (Path(root), extra))
            decisions[verdict] += 1
            if evidence:
                hits[parent, mid] = [evidence]
            else:
                failures.append(dict(parent=parent, mid=mid, source="SABIO-RK", accession=code,
                                     reason=verdict, originals=entries[code][1]))
    pins = {str(_FOLDER / "manifest.json"): _PIN, str(_PUB / "manifest.json"): _PUB_PIN}
    return hits, dict(reviewed=len(slots), compounds=len(ids), parents=len(missing),
                      confirmed_compounds=len({v[0]["accession"] for v in hits.values()}),
                      confirmed_slots=len(hits), covered_parents=len({p for p, _ in hits}),
                      complete_parents=sum(all((p, m) in hits for m in mids) for p, mids in missing.items()),
                      decisions=dict(decisions), failures=failures, inputs=pins, sha256=pins)
