"""R23: verify KEGG primary drawings of unresolved MNX phosphate acids.

An exact MOL can still be a variable-length polymer illustration. Require a
fixed published composition, explicit multiplicity and a reversible R22 edit.
No equation, EC or model permission follows from this compound evidence alone.
"""
from collections import Counter
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_acid_originals import _phosphate, _refs, _seq, _source_molecule, _strict
from .agd_domain_authority import _fields
from .agd_ez_index import _composition
from .agd_formula_trace import _check
from .agd_union_external import _MOL, _RAW


_FOLDER = Path("outputs/agd-primary-kegg-20261221")
_PIN = "55cd7dd5eecd63f96d76db53d17f086db3fa8bba47391e2114064077f78b15f7"
_BASE = "https://rest.kegg.jp/get/"


def _file(root, manifest, name, query):
    """Bind each entry and drawing to its exact public URL and response digest."""
    receipt = manifest[name]
    expected = _BASE + query
    if "archive" in receipt:
        archived = Path(receipt["archive"])
        pin = _MOL.get(str(archived.relative_to(_RAW)))
        if not pin or pin != receipt["archive_sha256"] or not name.endswith(".mol"):
            raise ValueError("Unknown KEGG archive: " + name)
        hashes = json.loads(_check(root / archived, pin).read_bytes())["output_sha256"]
        if hashes["mol/" + name] != receipt["sha256"]:
            raise ValueError("Changed KEGG archive: " + name)
        expected = _BASE + name[:-4] + "/mol"
    elif (receipt.get("status") != 200 or receipt.get("final") != expected
          or not receipt.get("date") or not receipt.get("utc")
          or not receipt.get("content_type", "").startswith("text/plain")):
        raise ValueError("Incomplete KEGG receipt: " + name)
    if receipt["url"] != expected:
        raise ValueError("Wrong KEGG identifier: " + name)
    file = _FOLDER / name
    return _check(root / file, receipt["sha256"]).read_text(), dict(receipt, file=str(file))


def _load(root, ids):
    manifest = json.loads(_check(root / _FOLDER / "manifest.json", _PIN).read_bytes())
    entries, used = {}, set()
    codes = sorted(ids)
    for index in range(0, len(codes), 10):
        batch = codes[index:index + 10]
        name = f"entries-{index // 10}.txt"
        query = "+".join("cpd:" + cid for cid in batch)
        raw, receipt = _file(root, manifest, name, query)
        used.add(name)
        for item in _fields(raw):
            cid, kind = item["ENTRY"].split()
            if cid not in batch or kind != "Compound" or cid in entries:
                raise ValueError("Mismatched KEGG compound entry: " + cid)
            filename = cid + ".mol"
            text, mol = _file(root, manifest, filename, "cpd:" + cid + "/mol")
            used.add(filename)
            entries[cid] = item, text, dict(entry=receipt, mol=mol)
    if used != manifest.keys() or entries.keys() != ids:
        raise ValueError("Incomplete KEGG phosphate archive")
    return entries


def _copy_graphs(mol, copies):
    """Separate intact copies; keep their attachment sites as identical dummy atoms."""
    owner = {i: pos for pos, copy in enumerate(copies) for i in copy}
    crossing = [b for b in mol.GetBonds() if owner.get(b.GetBeginAtomIdx()) != owner.get(b.GetEndAtomIdx())]
    if not crossing or any(b.GetBondType() != Chem.BondType.SINGLE for b in crossing):
        return False
    # Chiral substituents must survive isolation; loss of a stereocentre when
    # capping two distinct neighbours with the same dummy is ambiguous.
    def stereo(graph, ids):
        return (sum(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in graph.GetAtoms()
                    if a.GetIdx() in ids),
                sum(b.GetStereo() != Chem.BondStereo.STEREONONE for b in graph.GetBonds()
                    if b.GetBeginAtomIdx() in ids and b.GetEndAtomIdx() in ids))

    cuts = [b.GetIdx() for b in crossing]
    isolated = Chem.FragmentOnBonds(mol, cuts, dummyLabels=[(0, 0)] * len(cuts))
    groups, graphs = [], {}
    fragments = Chem.GetMolFrags(isolated, asMols=True, fragsMolAtomMapping=groups)
    for fragment, indices in zip(fragments, groups, strict=True):
        ids = {i for i in indices if i < mol.GetNumAtoms()}
        if not ids.intersection(owner):
            continue
        pos = owner[next(iter(ids))]
        if ids != copies[pos]:
            return False
        text = Chem.MolToSmiles(fragment, isomericSmiles=True)
        replay = Chem.MolFromSmiles(text)
        if not replay or stereo(mol, ids) != stereo(replay, range(replay.GetNumAtoms())):
            return False
        graphs[pos] = text
    return len(graphs) == len(copies) and len(set(graphs.values())) == 1


def _multipliers(mol):
    """Require explicit, nonoverlapping copies with identical stereo and connectivity."""
    multiples, used = [], set()
    for group in Chem.GetMolSubstanceGroups(mol):
        props = group.GetPropsAsDict()
        n = props.get("MULT")
        parents, atoms = list(group.GetParentAtoms()), list(group.GetAtoms())
        width = len(parents)
        if (props.get("TYPE") != "MUL" or type(n) is not int or n < 2 or not width
                or len(set(parents)) != width or len(atoms) != width * n
                or len(set(atoms)) != len(atoms) or used.intersection(atoms)):
            return None
        # Read the explicit SAL order. Do not search for a favourable
        # partition if the archived groups cannot be replayed as drawn.
        copies = [set(atoms[i:i + width]) for i in range(0, len(atoms), width)]
        if set(parents) not in copies or not _copy_graphs(mol, copies):
            return None
        used.update(atoms)
        multiples.append(n)
    return multiples


def _check_acid(slot, record):
    """Only the R22 acid and its already selected strict ion are eligible."""
    if (record["source_id"] != slot["source_id"] or record["evidence"] or
            any(slot[k] != record["original"][k] for k in ("graph", "formula", "charge", "inchikey"))):
        raise ValueError("Changed R22 source identity: " + slot["mid"])
    ion = _phosphate((slot["formula"], slot["charge"], slot["graph"]))
    if (not ion or ion["intermediate"] != record["graph"] or ion["original_atom_sites"] != record["sites"]
            or ion["inchikeys"] != [slot["inchikey"], record["inchikey"]]
            or any(ion[key] != record[key] for key in ("id", "formula", "charge", "forward", "reverse"))
            or _strict(record["graph"], record["formula"], record["charge"], record["inchikey"]) != record["graph"]):
        raise ValueError("Unconfirmed R22 phosphate edit: " + slot["mid"])



def _compare(cid, entry, slot, refs, origin):
    item, raw, files = entry
    if (slot["preferred"] != "keggC:" + cid or cid not in _seq(refs.get("kegg.compound"))
            or slot["source_id"] not in _seq(refs.get("metanetx.chemical"))):
        return "missing_direct_link", None
    if origin.startswith("keggR:") and origin.split(":")[1] not in item.get("REACTION", "").split():
        return "missing_reaction_link", None
    formula = item.get("FORMULA")
    if not _composition(formula):
        return "variable_or_missing_formula", None
    if _composition(formula) != _composition(slot["formula"]):
        return "different_composition", None
    names = [x.strip() for x in item.get("NAME", "").split(";") if x.strip()]
    tail = raw.split("M  END")
    if (not names or len(tail) != 2
            or tail[1].strip().splitlines() != ["> <ENTRY>", "cpd:" + cid, "", "$$$$"]):
        return "missing_identity", None
    mol = Chem.MolFromMolBlock(raw, strictParsing=True)
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        return "invalid_mol", None
    multipliers = _multipliers(mol)
    if multipliers is None:
        return "unsupported_repeat", None
    graph = Chem.MolToSmiles(mol)
    checked = _source_molecule(graph, formula, slot["charge"], slot["graph"], slot["inchikey"])
    if (not checked or Chem.GetFormalCharge(mol) != slot["charge"]
            or Chem.MolToInchiKey(mol) != slot["inchikey"] or Chem.MolToInchi(mol) != Chem.MolToInchi(checked)):
        return "different_primary_graph", None
    return "exact_acid", dict(source="KEGG", accession=cid, form="acid", shared_mnx_origin=True,
                              graph=graph, inchikey=slot["inchikey"], inchi=Chem.MolToInchi(mol),
                              formula=formula, charge=slot["charge"], names=names,
                              multiplicities=multipliers, originals=files, manifest_sha256=_PIN)


def collect(root, db):
    """Read-only. Report one decision per missing KEGG slot, not per EC."""
    slots, missing = {}, {}
    for parent, raw in db.execute("""SELECT parent,detail FROM acid_original
            WHERE decision='missing_primary_graph' ORDER BY parent"""):
        detail = json.loads(raw)
        ledger = detail["ledger"]
        observed = set()
        for slot in ledger["slots"]:
            mid = slot["mid"]
            if mid not in detail["missing"]:
                continue
            observed.add(mid)
            if not slot["preferred"].startswith("keggC:"):
                continue
            cid = slot["preferred"].split(":")[1]
            if not re.fullmatch(r"C\d{5}", cid) or (parent, mid) in slots:
                raise ValueError("Ambiguous KEGG reference: " + parent)
            slots[parent, mid] = cid, slot, detail["proofs"][mid], ledger["preferred"]
            missing[parent] = set(detail["missing"])
        if observed != set(detail["missing"]):
            raise ValueError("Unknown missing phosphate slot: " + parent)
    ids = {v[0] for v in slots.values()}
    entries = _load(Path(root), ids)
    refs = _refs(db, {mid for _, mid in slots})
    hits, failures, decisions = {}, [], Counter()
    with rdBase.BlockLogs():
        for (parent, mid), (cid, slot, record, origin) in sorted(slots.items()):
            _check_acid(slot, record)
            verdict, evidence = _compare(cid, entries[cid], slot, refs[mid], origin)
            decisions[verdict] += 1
            if evidence:
                hits[parent, mid] = [evidence]
            else:
                data = entries[cid][0]
                failures.append(dict(parent=parent, mid=mid, accession=cid, reason=verdict, source="KEGG",
                                     formula=data.get("FORMULA"), note=data.get("COMMENT", "")))
    pins = {str(_FOLDER / "manifest.json"): _PIN,
            **{str(_RAW / path): sha for path, sha in _MOL.items()}}
    return hits, dict(reviewed=len(slots), compounds=len(ids), parents=len(missing),
                      confirmed_compounds=len({v[0]["accession"] for v in hits.values()}),
                      confirmed_slots=len(hits), covered_parents=len({p for p, m in hits}),
                      complete_parents=sum(all((p, m) in hits for m in mids) for p, mids in missing.items()),
                      decisions=dict(decisions), failures=failures, inputs=pins, sha256=pins)
