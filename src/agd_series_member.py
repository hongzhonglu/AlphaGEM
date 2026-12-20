"""Fixed polymer members: exact ChEBI drawings and reconstructed PubChem names.

A database name is not the identity of a molecule. A shared standard InChIKey
can cover distinct charge sites. Keep the exact drawing including attached H.
"""
import gzip
import json
from pathlib import Path
import re
import subprocess

from rdkit import Chem, rdBase

from . import agd_direct_scope as direct
from . import agd_paired_member as paired

_DIR = "outputs/agd-structural-series-20261221/member-check/"
_MANIFEST = _DIR + "manifest.json"
_PIN = "53ecfd28b4838c5d6fda40d524fe2fcb2c065bbae5feb85209dcc23049696b46"
PINS_MEMBER = {_MANIFEST: _PIN, direct._CHEBI: direct._CHEBI_SHA, direct._RDF_FILE: direct._RDF_SHA}
_IDENTITY = ("mid", "graph", "inchikey", "formula", "charge", "parent_mid")


def _raw(root, rec):
    name = rec["file"]
    if Path(name).name != name:
        raise ValueError("Unexpected series source file: " + name)
    return direct._check(root / _DIR / name, rec["sha256"]).read_bytes()


def _names(root, opsin, replay):
    names = _raw(root, opsin["names"])
    output = _raw(root, opsin["parsed"])
    _raw(root, opsin["log"])
    if replay:
        jar = direct._check(root / opsin["jar"], opsin["sha256"])
        cmd = subprocess.run(["java", "-jar", str(jar)], input=names, capture_output=True,
                             timeout=90, check=True)
        if output != cmd.stdout:
            raise ValueError("OPSIN name replay changed")
    parsed = {}
    for name, raw in zip(names.decode().splitlines(), output.decode().splitlines(), strict=True):
        if not name or name in parsed:
            raise ValueError("Invalid or duplicated name")
        mol = Chem.MolFromSmiles(raw) if raw else None
        parsed[name] = Chem.MolToSmiles(mol) if mol else None
    return parsed


def _origins(root, manifest):
    """Recheck original Rhea slot → ChEBI class → child, including sugar classes."""
    members = manifest["members"]
    classes = {m["parent"] for m in members.values()}
    owl, children = direct._ontology(direct._check(root / direct._CHEBI, direct._CHEBI_SHA), classes)
    wanted = {m["parent_mid"] for m in members.values() if m["parent_mid"].startswith("POLYMER:")}
    slots = {}
    tag = re.compile(r"<rh:accession>(POLYMER:\d+)</rh:accession>")
    with gzip.open(direct._check(root / direct._RDF_FILE, direct._RDF_SHA), "rt") as stream:
        for line in stream:
            found = tag.search(line)
            if not found or found[1] not in wanted:
                continue
            text = []
            for line in stream:
                if line.startswith("</rdf:Description>"):
                    break
                text.append(line)
            code, = re.findall(r'<rh:underlyingChebi rdf:resource="[^"]+/CHEBI_(\d+)"/>', "".join(text))
            if found[1] in slots:
                raise ValueError("Nonunique polymer accession: " + found[1])
            slots[found[1]] = "CHEBI:" + code
    for mid, m in members.items():
        parent, original = m["parent"], m["parent_mid"]
        if (slots.get(original, original) != parent or mid not in children.get(parent, ())
                or owl[mid]["names"] != set(manifest["labels"][mid])
                or not direct._same_owl(owl[mid], m["graph"], m["formula"], m["charge"], m["inchikey"])):
            raise ValueError("Member does not match original ontology: " + mid)


def _name(root, manifest, member, parsed):
    mid = member["mid"]
    receipt = manifest["archive"][mid]
    key = member["inchikey"]
    if (receipt["query"] != key or receipt["mode"] != "inchikey" or not receipt["date_utc"]
            or receipt["url"] != paired._PUG + "inchikey/" + key + paired._FIELDS):
        raise ValueError("Wrong PubChem query: " + mid)
    records = json.loads(_raw(root, receipt))["PropertyTable"]["Properties"]
    if len({r["CID"] for r in records}) != len(records):
        raise ValueError("Repeated PubChem record: " + mid)
    chosen, rejected = paired._match(member, records, parsed)
    aliases = []
    for name in manifest["labels"][mid]:
        g = parsed[name]
        decision = "exact" if g == member["graph"] else "different_graph_or_form" if g else "not_parsed"
        aliases.append(dict(name=name, graph=g, decision=decision))
    return dict(cid=chosen["CID"], name=chosen["IUPACName"], source="PubChem", url=receipt["url"],
                sha256=receipt["sha256"], manifest_sha256=_PIN, opsin=manifest["opsin"]["sha256"],
                graph=member["graph"], inchikey=key, aliases=aliases, rejected_cids=rejected)


def _verify(term, member, name):
    link = term["evidence"]
    if (any(term[k] != member[k] for k in _IDENTITY) or term["name"] not in
            {name["name"], *(a["name"] for a in name["aliases"])}
            or link["member"] != member["mid"] or link["parent"] != member["parent"]
            or link["relation"] != "rdfs:subClassOf" or link["owl_sha256"] != direct._CHEBI_SHA):
        raise ValueError("Conflicting series member: " + term["mid"])


def apply(root, instances, *, replay=False):
    """Return all verified names, changing only requested ChEBI terms after all pass."""
    root = Path(root)
    manifest = json.loads(direct._check(root / _MANIFEST, _PIN).read_bytes())
    members = manifest["members"]
    if (manifest["owl_sha256"] != direct._CHEBI_SHA or members.keys() != manifest["archive"].keys()
            or members.keys() != manifest["labels"].keys()):
        raise ValueError("Incomplete series member evidence")
    with rdBase.BlockLogs():
        if replay:
            _origins(root, manifest)
        parsed = _names(root, manifest["opsin"], replay)
        verified = {mid: _name(root, manifest, m, parsed) for mid, m in sorted(members.items())}
    terms = [t for row in instances for t in row["terms"] if t["source"] == "ChEBI"]
    for t in terms:
        mid = t["mid"]
        if mid not in verified:
            raise ValueError("Unreviewed series member: " + mid)
        _verify(t, members[mid], verified[mid])
    for t in terms:
        row = verified[t["mid"]]
        t["name"] = row["name"]
        t["evidence"]["name_audit"] = row
    return verified
