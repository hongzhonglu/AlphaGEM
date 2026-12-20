"""R25: independent, fixed gamma-F420 chains and an alpha-label conflict.

Use BioCyc depositions (PubChem *substance* IDs), not standardized CIDs or
polymer illustrations, as individual witnesses. Chemical records prove neither
a measured catalytic specificity nor occurrence of a particular chain length.
"""
from io import BytesIO
import json
from pathlib import Path
import re
from urllib.parse import quote

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize.rdMolStandardize import Uncharger
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from . import agd_clause_repeat as repeat
from .agd_expand_witness import _strict
from .agd_formula_trace import _check
from .agd_primary_chebi import _owl_hydrogens


_DIR = "outputs/agd-paired-instances-20261221/authority/"
_MANIFEST = _DIR + "manifest.json"
_PIN = "812aabdb7cf3cfc9587c09ab111e8173b55d656f882e9a76ea6f3997312509e7"
PINS_AUTHORITY = {**repeat.PINS_REPEAT, _MANIFEST: _PIN}
_PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/substance/"
_GLU = Chem.MolFromSmarts("[NH]-[C@@H]([CH2][CH2]C(=O)[N,O])C(=O)[N,O]")


def _archive(root):
    receipts = json.loads(_check(root / _MANIFEST, _PIN).read_bytes())
    raw = {}
    for name, rec in receipts.items():
        if (rec["status"] != 200 or not rec["date"] or not rec["utc"] or rec["final"] != rec["url"]
                or Path(name).name != name):
            raise ValueError("Incomplete primary source: " + name)
        raw[name] = _check(root / _DIR / name, rec["sha256"]).read_bytes()
    return raw, receipts


def linkages(graph):
    """Trace one linear L-Glu tail from its first nitrogen to its free carboxyls."""
    mol = Chem.MolFromSmiles(graph)
    matches = mol.GetSubstructMatches(_GLU, useChirality=True)
    residues = {m[0]: m for m in matches}
    attached = {j for m in matches for j in (m[6], m[9]) if j in residues}
    starts = residues.keys() - attached
    if len(residues) != len(matches) or len(starts) != 1:
        raise ValueError("No unique glutamyl chain")
    site, = starts
    links = []
    while site in residues:
        m = residues.pop(site)
        outgoing = [(label, carbon, atom) for label, carbon, atom in (
            ("alpha", m[7], m[9]), ("gamma", m[4], m[6])) if mol.GetAtomWithIdx(atom).GetAtomicNum() == 7]
        if not outgoing and not residues:
            return links
        if len(outgoing) != 1 or outgoing[0][2] not in residues:
            break
        label, carbon, site = outgoing[0]
        links.append(dict(position=label, alpha_carbon=m[1], carbonyl=carbon, next_n=site))
    raise ValueError("Branched, disconnected or incomplete glutamyl chain")


def _deposit(raw, receipts, state):
    tag = {"oxidized": "ox", "reduced": "red"}[state]
    requests = {int(m[1]): name for name in raw if (m := re.fullmatch(tag + r"-([1-9]\d*)\.json", name))}
    expected = {}
    for n, file in sorted(requests.items()):
        title = f"{state} coenzyme F420-{n}"
        if receipts[file]["url"] != _PUBCHEM + "name/" + quote(title) + "/sids/JSON":
            raise ValueError("Wrong fixed-length search: " + file)
        for sid in json.loads(raw[file])["IdentifierList"]["SID"]:
            if str(sid) in expected:
                raise ValueError("Multiple chain assignments for a substance")
            expected[str(sid)] = n, title, file
    file = tag + ".sdf"
    record = receipts[file]
    if not expected or record["url"] != _PUBCHEM + "sid/" + ",".join(expected) + "/SDF":
        raise ValueError("Wrong PubChem substance request")
    forms = {}
    supplier = Chem.ForwardSDMolSupplier(BytesIO(raw[file]), strictParsing=True)
    for sid, mol in zip(expected, supplier, strict=True):
        n, title, query = expected[sid]
        if not mol or mol.GetProp("_Name") != sid:
            raise ValueError("Wrong material or SID: " + sid)
        if mol.GetProp("PUBCHEM_EXT_DATASOURCE_NAME") != "BioCyc":
            continue
        accession = mol.GetProp("PUBCHEM_EXT_DATASOURCE_REGID")
        labels = mol.GetProp("PUBCHEM_SUBSTANCE_SYNONYM").splitlines()
        if (not accession or title not in labels or n in forms or len(Chem.GetMolFrags(mol)) != 1
                or Chem.GetMolSubstanceGroups(mol)):
            raise ValueError("Ambiguous or nonfinite deposition: " + sid)
        graph = Chem.MolToSmiles(mol)
        key = Chem.MolToInchiKey(mol)
        charge = Chem.GetFormalCharge(mol)
        formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
        if (not key or _strict(graph, formula, charge, key) != graph
                or Chem.MolToInchi(mol) != Chem.MolToInchi(Chem.MolFromSmiles(graph))):
            raise ValueError("Unconfirmed substance stereochemistry: " + sid)
        evidence = dict(source="BioCyc", accession=accession, sid=sid, name=title, n=n, state=state,
                        linkage=linkages(graph), manifest_sha256=_PIN, file=_DIR + file,
                        sha256=record["sha256"], url=record["url"], query=receipts[query]["url"])
        forms[n] = dict(graph=graph, formula=formula, charge=charge, inchikey=key, evidence=evidence)
    if forms.keys() != {n for n, _, _ in expected.values()}:
        raise ValueError("Missing fixed BioCyc deposition")
    return forms


def _paired(root, raw, receipts):
    rows = repeat.load(root)
    lengths = set()
    for row in rows.values():
        deposits = _deposit(raw, receipts, row["state"])
        ns = sorted(deposits)
        if ns != list(range(1, len(ns) + 1)) or not row["forms"].keys() <= deposits.keys():
            raise ValueError("Incomplete finite series")
        previous = None
        for n in ns:
            item = deposits[n]
            if n in row["forms"] and any(item[k] != value for k, value in row["forms"][n].items()):
                raise ValueError("Conflict with R24 phosphate form")
            if previous and repeat._extend(previous["graph"]) != item["graph"]:
                raise ValueError("Deposited molecule is not a single gamma extension")
            if [p["position"] for p in item["evidence"]["linkage"]] != ["gamma"] * (n - 1):
                raise ValueError("Wrong chain length or linkage")
            previous = item
        lengths.add(tuple(ns))
        row["forms"] = deposits
    if len(lengths) != 1:
        raise ValueError("Different oxidized and reduced chain ranges")
    return rows


def load(root):
    """Return R24-shaped repeats with independently registered molecules on both sides."""
    root = Path(root)
    with rdBase.BlockLogs():
        return _paired(root, *_archive(root))


def _chebi(raw, rows):
    """Compare independent ChEBI identities, including neutral acid drawings."""
    by_key = {}
    for row in rows.values():
        for n, form in row["forms"].items():
            ion = Chem.MolFromSmiles(form["graph"])
            for mol in (ion, Uncharger().uncharge(ion)):
                key = Chem.MolToInchiKey(mol)
                if key in by_key:
                    raise ValueError("Ambiguous finite ion key")
                by_key[key] = mol, row["state"], n
    matches = {}
    for name, value in raw.items():
        if not name.startswith("chebi-"):
            continue
        entry = json.loads(value)
        cid = entry["chebi_accession"]
        ref, chem = entry["default_structure"], entry["chemical_data"]
        key = ref["standard_inchi_key"]
        mol, state, n = by_key[key]
        fixed = _owl_hydrogens(ref["smiles"], mol)
        if (not entry["is_released"] or name != f"chebi-{entry['id']}.json"
                or cid != f"CHEBI:{entry['id']}" or cid in matches
                or Chem.MolToInchi(mol) != ref["standard_inchi"] or fixed is None
                or chem["formula"] != re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
                or chem["charge"] != Chem.GetFormalCharge(mol)):
            raise ValueError("ChEBI structure contradicted: " + cid)
        matches[cid] = dict(n=n, state=state, name=entry["ascii_name"], graph=Chem.MolToSmiles(mol),
                            inchikey=key, aromatic_nh_positions=fixed)
    return matches


def _conflict(raw, receipts, rows, matches):
    """Reject the alpha annotation, not the independently drawn gamma molecule."""
    papers = []
    for pmid, sentence in (("12867481", "terminal alpha-linked l-glutamate"),
                           ("12909715", "caps the chain with a single alpha-linked l-glutamate")):
        name = f"pmid{pmid}.json"
        study, = json.loads(raw[name])["resultList"]["result"]
        if study["id"] != pmid or sentence not in study["abstractText"].casefold():
            raise ValueError("Unconfirmed terminal glutamyl linkage: " + pmid)
        papers.append(dict(pmid=pmid, doi=study["doi"], statement=sentence, url=receipts[name]["url"]))
    claim = "coenzyme alpha-F420-3"
    enzyme = re.sub(r"<[^>]+>", "", raw["enzyme.html"].decode())
    iubmb = re.sub(r"<[^>]+>", "", raw["iubmb.html"].decode())
    if ("oxidized " + claim not in enzyme or "coenzyme &alpha;-F420-3" not in iubmb
            or claim + " [RN:R09401]" not in raw["ec63232.txt"].decode()
            or "C19151" not in raw["R09401.txt"].decode() or "6.3.2.32" not in raw["R09401.txt"].decode()
            or claim.casefold() not in raw["C19151.txt"].decode().casefold()
            or "R09401" not in raw["C19151.txt"].decode()):
        raise ValueError("Missing alpha-F420-3 authority")
    ion = next(row["forms"][3] for row in rows.values() if row["state"] == "oxidized")
    mol, = Chem.ForwardSDMolSupplier(BytesIO(raw["C19151.mol"]), strictParsing=True)
    if (not mol or mol.GetProp("ENTRY") != "cpd:C19151" or Chem.MolToSmiles(mol) != matches["CHEBI:59537"]["graph"]
            or ion["graph"] != matches["CHEBI:59923"]["graph"]
            or any("alpha-F420-3" not in matches[cid]["name"] for cid in ("CHEBI:59537", "CHEBI:59923"))):
        raise ValueError("Inconsistent registered product graph")
    actual = [p["position"] for p in linkages(Chem.MolToSmiles(mol))]
    if actual != ["gamma", "gamma"]:
        raise ValueError("The product linkage conflict no longer holds")
    return dict(ec="6.3.2.32", product=claim, expected=["gamma", "alpha"], observed=actual,
                decision="terminal_alpha_linkage_conflict", references=papers,
                source="BioCyc", accession=ion["evidence"]["accession"], manifest_sha256=_PIN,
                sites=ion["evidence"]["linkage"], **{k: v for k, v in ion.items() if k != "evidence"})


def _audit(root):
    raw, receipts = _archive(root)
    with rdBase.BlockLogs():
        rows = _paired(root, raw, receipts)
        matches = _chebi(raw, rows)
        conflict = _conflict(raw, receipts, rows, matches)
    return rows, matches, conflict


def alpha_conflict(root):
    """Return the gamma-linked product and evidence contradicting an alpha cap."""
    return _audit(Path(root))[2]


def audit(root):
    """Review structural support only; no assertion of observed activity."""
    rows, matches, conflict = _audit(Path(root))
    ids = {row["state"]: {str(n): f["evidence"] for n, f in row["forms"].items()} for row in rows.values()}
    return dict(lengths=sorted(next(iter(rows.values()))["forms"]), deposits=ids,
                chebi=matches, alpha_conflict=conflict, sha256=PINS_AUTHORITY)
