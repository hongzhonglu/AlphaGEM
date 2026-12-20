"""R25: establish a display name for each ChEBI class member independently.

A ChEBI alias or a shared InChIKey does not certify a structure. Require one
PubChem graph, drawn exactly as in ChEBI, that can be reconstructed from its
systematic name. Reject nonidentical and uninterpretable aliases separately.
"""
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import quote

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_direct_scope as direct

_DIR = "outputs/agd-paired-instances-20261221/member-check/"
_MANIFEST = _DIR + "manifest.json"
_PIN = "c59339a1a1c1f4c8b559dad1e50fb787fda215ab4525ebca8c11a8ede2d5645c"
PINS_MEMBER = {_MANIFEST: _PIN, direct._CHEBI: direct._CHEBI_SHA}
_PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
_FIELDS = "/property/IUPACName,InChI,InChIKey,SMILES,MolecularFormula,Charge/JSON"


def _raw(root, receipt):
    name = receipt["file"]
    if Path(name).name != name:
        raise ValueError("Unexpected source file: " + name)
    return direct._check(root / _DIR / name, receipt["sha256"]).read_bytes()


def _parse(root, opsin, replay):
    names, parsed = (_raw(root, opsin[k]) for k in ("names", "parsed"))
    _raw(root, opsin["log"])
    if replay:
        jar = direct._check(root / opsin["jar"], opsin["sha256"])
        proc = subprocess.run(["java", "-jar", str(jar)], input=names, capture_output=True,
                              check=True, timeout=90)
        if proc.stdout != parsed:
            raise ValueError("OPSIN name replay changed")
    result = {}
    for name, raw in zip(names.decode().splitlines(), parsed.decode().splitlines(), strict=True):
        if not name or name in result:
            raise ValueError("Duplicate or missing name")
        mol = Chem.MolFromSmiles(raw) if raw else None
        result[name] = Chem.MolToSmiles(mol) if mol else None
    return result


def _properties(root, rec, mode, query):
    url = _PUG + mode + "/" + quote(query, safe="") + _FIELDS
    if rec["query"] != query or rec["mode"] != mode or rec["url"] != url or not rec["date_utc"]:
        raise ValueError("Wrong PubChem request: " + query)
    rows = json.loads(_raw(root, rec))["PropertyTable"]["Properties"]
    if not rows or len({r["CID"] for r in rows}) != len(rows):
        raise ValueError("Missing or repeated compound: " + query)
    return rows


def _pubchem(record):
    mol = Chem.MolFromSmiles(record["SMILES"])
    if (not mol or Chem.MolToInchi(mol) != record["InChI"]
            or Chem.MolToInchiKey(mol) != record["InChIKey"]
            or CalcMolFormula(mol) != record["MolecularFormula"]
            or Chem.GetFormalCharge(mol) != record["Charge"]):
        raise ValueError("Inconsistent PubChem structure: " + str(record["CID"]))
    return Chem.MolToSmiles(mol)


def _match(term, records, parsed):
    exact, rejected = [], []
    for record in records:
        graph = _pubchem(record)
        if (record["InChIKey"] != term["inchikey"] or record["Charge"] != term["charge"]
                or re.sub(r"[+-]\d*$", "", record["MolecularFormula"]) != term["formula"]
                or graph != term["graph"]):
            rejected.append(dict(cid=record["CID"], graph=graph, reason="different_graph_or_form"))
        elif parsed[record["IUPACName"]] != graph:
            rejected.append(dict(cid=record["CID"], graph=graph, reason="name_not_reconstructed"))
        else:
            exact.append(record)
    if len(exact) != 1:
        raise ValueError("Need one exact structure and parsed name: " + term["mid"])
    return exact[0], rejected


def _audit(root, manifest, term, parsed):
    mid = term["mid"]
    receipt = manifest["archive"][mid]
    records = _properties(root, receipt, "inchikey", term["inchikey"])
    chosen, rejected = _match(term, records, parsed)
    aliases = []
    for name in manifest["labels"][mid]:
        g = parsed[name]
        reason = "exact" if g == term["graph"] else "different_graph_or_form" if g else "not_parsed"
        aliases.append(dict(name=name, graph=g, decision=reason))
    first = aliases[0]
    alternatives = []
    if first["decision"] == "different_graph_or_form":
        other = manifest["conflicts"][mid]
        for rec in _properties(root, other, "name", first["name"]):
            alternatives.append(dict(cid=rec["CID"], graph=_pubchem(rec), url=other["url"]))
    return dict(cid=chosen["CID"], name=chosen["IUPACName"], source="PubChem", url=receipt["url"],
                sha256=receipt["sha256"], manifest_sha256=_PIN, opsin=manifest["opsin"]["sha256"],
                graph=term["graph"], inchikey=term["inchikey"], aliases=aliases,
                rejected_cids=rejected, original_label_queries=alternatives)


def apply(root, instances, *, replay=False):
    """Audit every unique class child before updating any display names."""
    root = Path(root)
    manifest = json.loads(direct._check(root / _MANIFEST, _PIN).read_bytes())
    indexed = manifest["archive"].keys()
    terms = [t for row in instances for t in row["terms"] if t["source"] == "ChEBI"]
    if (manifest["owl_sha256"] != direct._CHEBI_SHA or indexed != manifest["labels"].keys()
            or indexed != {t["mid"] for t in terms}):
        raise ValueError("ChEBI cohort does not match the source receipts")
    if replay:
        owl, _ = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), indexed)
        if any(owl[mid]["names"] != set(names) for mid, names in manifest["labels"].items()):
            raise ValueError("ChEBI alias list differs from the pinned OWL")
    verified, identities = {}, {}
    with rdBase.BlockLogs():
        parsed = _parse(root, manifest["opsin"], replay)
        for term in terms:
            mid = term["mid"]
            if (term["evidence"]["member"] != mid or term["evidence"]["owl_sha256"] != manifest["owl_sha256"]
                    or term["evidence"]["parent"] != term["parent_mid"]):
                raise ValueError("Member provenance mismatch: " + mid)
            identity = tuple(term[k] for k in ("graph", "inchikey", "formula", "charge"))
            if mid not in verified:
                verified[mid] = _audit(root, manifest, term, parsed)
                identities[mid] = identity
            if (identities[mid] != identity
                    or term["name"] not in [verified[mid]["name"], *manifest["labels"][mid]]):
                raise ValueError("Conflicting member: " + mid)
    for term in terms:
        row = verified[term["mid"]]
        term["name"] = row["name"]
        term["evidence"]["name_audit"] = row
    return verified
