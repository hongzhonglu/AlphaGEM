"""R11 offline review of external stereochemistry against the public wwPDB CCD.

Download once via fetch(root, db, ccd_dir), then audit offline. Data source:
https://files.rcsb.org/ligands/download/<id>.cif (wwPDB Chemical Component
Dictionary, CC0). A matched molecule is a *possible* member only. Source
names and coordinates do not assign stereo. No parent reaction is changed.
"""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re
from urllib.request import urlopen

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem, rdBase

from .agd_expand_stereo import refines
from .agd_expand_witness import _CHEBI, _FROZEN, _check, _compatible, _strict, _targets, stereo_conflict
from .agd_ez_index import _composition
from .agd_ionic_sites import name_graph_conflict
from .agd_reconcile_registry import _routes
from .agd_union_prepare import digest, dump
from .agd_variant_sources import _equal, _ontology, _table


_BASE = "https://files.rcsb.org/ligands/download/"
_MANIFEST = "manifest.json"


def _links(root, db):
    """Use only unresolved R10 parents and checked MANUAL_X_REF records."""
    missing = set()
    for raw, in db.execute("""SELECT d.detail FROM reconcile_decision d
        JOIN ionic_decision i ON i.parent=d.equation_id
        WHERE d.decision='missing_member' AND i.decision!='linked'"""):
        missing.update(json.loads(raw)["missing"])
    targets = {m: t for m, t in _targets(root, db) if m in missing}
    if not targets:
        raise ValueError("Missing unresolved R10 molecule inventory")
    routes, _ = _routes(root, targets)
    chebi = {c for links in routes.values() for c in links}
    owners = {r["id"] for r in _table(root, "source") if r["name"] == "PDBeChem"}
    checked = {r["id"] for r in _table(root, "status") if r["name"] == "CHECKED"}
    if len(owners) != 1 or checked != {"1"}:
        raise ValueError("Unexpected ChEBI lookup tables")
    codes = defaultdict(dict)
    for r in _table(root, "database_accession"):
        cid = "CHEBI:" + r["compound_id"]
        if (cid in chebi and r["source_id"] in owners and r["status_id"] in checked
                and r["type"] == "MANUAL_X_REF"):
            code = r["accession_number"]
            if not re.fullmatch(r"[A-Z0-9]{1,6}", code) or code in codes[cid]:
                raise ValueError("Invalid or repeated CCD accession: " + code)
            codes[cid][code] = r["id"]
    wanted = sorted({code for group in codes.values() for code in group})
    if not wanted:
        raise ValueError("No checked CCD cross-references")
    return targets, routes, codes, wanted


def _download(directory, code):
    path = directory / (code + ".cif")
    if not path.exists():
        url = _BASE + path.name
        for attempt in range(3):
            try:
                with urlopen(url, timeout=20) as response:
                    data = response.read()
                break
            except OSError:
                if attempt == 2:
                    raise
        if not data.startswith(("data_" + code).encode()) or not data.strip().endswith(b"#"):
            raise ValueError("Incomplete CCD response: " + code)
        with path.open("xb") as stream:
            stream.write(data)
    return sha256(path.read_bytes()).hexdigest()


def fetch(root, db, ccd_dir):
    """Populate a new resumable cache of public CIFs; never overwrite a receipt."""
    directory = Path(ccd_dir)
    directory.mkdir(parents=True, exist_ok=True)
    with rdBase.BlockLogs():
        _, _, _, wanted = _links(Path(root), db)
    with ThreadPoolExecutor(max_workers=4) as pool:
        hashes = dict(zip(wanted, pool.map(lambda code: _download(directory, code), wanted), strict=True))
    receipt = dict(base=_BASE, sha256=hashes)
    path = directory / _MANIFEST
    if path.exists() and json.loads(path.read_text()) != receipt:
        raise ValueError("Changed CCD cache")
    if not path.exists():
        with path.open("x") as stream:
            stream.write(dump(receipt) + "\n")
    return digest(receipt)


# The canonical receipt covers file digests, accessions and the public URL.
RECEIPT = "85d93a738864c318d9fb9d5eb27748e5c2d19d2dcf4bec624fd89e6d0239dfc2"


def _table_graph(data, code, f, z, mol):
    """Replay explicit atom/bond tables; require a common atom-by-atom CIP map."""
    atoms, bonds = "_chem_comp_atom.", "_chem_comp_bond."
    fields = ("comp_id", "atom_id", "type_symbol", "charge", "pdbx_stereo_config")
    raw, elements, idx, cip = Chem.RWMol(), Counter(), {}, {}
    for owner, aid, element, charge, label in zip(*(data[atoms + k] for k in fields), strict=True):
        if owner != code or aid in idx or label not in {"N", "R", "S"}:
            return None
        atom = Chem.Atom(element.capitalize())
        atom.SetFormalCharge(int(charge))
        atom.SetNoImplicit(True)
        elements[atom.GetSymbol()] += 1
        idx[aid] = raw.AddAtom(atom)
        if label != "N":
            cip[aid] = label
    if _composition(f) != elements or Chem.GetFormalCharge(raw) != z:
        return None
    kinds = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE, "TRIP": Chem.BondType.TRIPLE}
    fields = ("comp_id", "atom_id_1", "atom_id_2", "value_order", "pdbx_stereo_config")
    geometry = {}
    for owner, a, b, kind, label in zip(*(data[bonds + k] for k in fields), strict=True):
        if owner != code or kind not in kinds or label not in {"N", "E", "Z"}:
            return None
        if a == b or a not in idx or b not in idx or raw.GetBondBetweenAtoms(idx[a], idx[b]):
            return None
        raw.AddBond(idx[a], idx[b], kinds[kind])
        if label != "N":
            geometry[a, b] = label
    if Chem.SanitizeMol(raw, catchErrors=True):
        return None
    heavy = Chem.RemoveHs(raw)
    positions = {a: i for i, a in enumerate(k for k in idx if raw.GetAtomWithIdx(idx[k]).GetAtomicNum() != 1)}
    if (Chem.MolToSmiles(heavy, isomericSmiles=False) != Chem.MolToSmiles(mol, isomericSmiles=False)
            or not cip.keys() <= positions.keys()):
        return None
    assigned = dict(Chem.FindMolChiralCenters(Chem.Mol(mol), useLegacyImplementation=False))
    ez = {b.GetIdx(): "E" if b.GetStereo() == Chem.BondStereo.STEREOE else "Z"
          for b in mol.GetBonds() if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
    if len(assigned) != len(cip) or len(ez) != len(geometry):
        return None
    for match in mol.GetSubstructMatches(heavy, uniquify=False, maxMatches=1024):
        mapping = {a: match[i] for a, i in positions.items()}
        if any(assigned.get(mapping[a]) != label for a, label in cip.items()):
            continue
        if any(a not in mapping or b not in mapping or
               ez.get(mol.GetBondBetweenAtoms(mapping[a], mapping[b]).GetIdx()) != label
               for (a, b), label in geometry.items()):
            continue
        return dict(heavy_atoms=mapping, cip=cip, geometry=[[a, b, label] for (a, b), label in geometry.items()])
    return None


def _check_descriptors(data, code, formula, charge):
    fields = ("comp_id", "type", "program", "descriptor")
    records = defaultdict(dict)
    for owner, kind, program, text in zip(*(data["_pdbx_chem_comp_descriptor." + field]
                                           for field in fields), strict=True):
        if owner != code or program in records[kind]:
            return "descriptor_owner_or_duplicate", None
        records[kind][program] = text
    canonical = records["SMILES_CANONICAL"]
    if len(canonical) < 2 or len(records["InChIKey"]) != 1 or len(records["InChI"]) != 1:
        return "missing_independent_descriptors", None
    key, = records["InChIKey"].values()
    inchi, = records["InChI"].values()
    if not re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", key) or not inchi.startswith("InChI=1S/"):
        return "invalid_identifier", None
    # Agreement of SMILES alone cannot justify an arbitrary phosphate tag.
    # No phosphorus assignment is admitted through this optional channel.
    graphs = set()
    for value in canonical.values():
        mol = Chem.MolFromSmiles(value)
        if not mol:
            return "invalid_publisher_smiles", None
        if any(a.GetAtomicNum() == 15 and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
               for a in mol.GetAtoms()):
            return "phosphorus_stereotag_not_admissible", None
        graphs.add(_strict(value, formula, charge, key))
    if None in graphs or len(graphs) != 1:
        return "canonical_graph_or_key_conflict", None
    graph, = graphs
    if not records["SMILES"] or not all(_compatible(v, graph) for v in records["SMILES"].values()):
        return "alternate_smiles_conflict", None
    mol, reverse = Chem.MolFromSmiles(graph), Chem.MolFromInchi(inchi)
    if (not reverse or Chem.MolToInchi(mol) != inchi
            or _strict(Chem.MolToSmiles(reverse), formula, charge, key) != graph):
        return "inchi_roundtrip_conflict", None
    mapping = _table_graph(data, code, formula, charge, mol)
    if mapping is None:
        return "atom_bond_table_conflict", None
    return "", dict(graph=graph, key=key, inchi=inchi, programs=sorted(canonical), mapping=mapping)


def _read(directory, code, checksum):
    path = _check(directory / (code + ".cif"), checksum)
    data = MMCIF2Dict(StringIO(path.read_text()))
    if data["data_"] != code or data["_chem_comp.id"] != [code]:
        raise ValueError("CCD identifier mismatch: " + code)
    if (data["_chem_comp.pdbx_release_status"] != ["REL"]
            or data["_chem_comp.pdbx_replaced_by"] not in (["?"], ["."])):
        return "obsolete_or_replaced", None
    f = data["_chem_comp.formula"][0].replace(" ", "")
    charge = data["_chem_comp.pdbx_formal_charge"][0]
    if not re.fullmatch(r"[+-]?\d+", charge):
        return "missing_formal_charge", None
    z = int(charge)
    if not _composition(f):
        return "nonmolecular_formula", None
    reason, record = _check_descriptors(data, code, f, z)
    if record:
        record.update(code=code, formula=f, charge=z, sha256=checksum, url=_BASE + path.name)
    return reason, record


def _reducing_end(old, graph, chain):
    """A checked open-chain reference can corroborate a cyclic *member*.

    Never substitute the open chain for the AGD term. The input must already
    be cyclic and define every site except its free hemiacetal carbon. Only
    that center may disappear in the bookkeeping comparison to ChEBI.
    """
    original = Chem.MolFromSmiles(old)
    target = Chem.MolFromSmiles(graph)
    missing = [s for s in Chem.FindPotentialStereo(original)
               if s.specified != Chem.StereoSpecified.Specified]
    if len(missing) != 1 or missing[0].type != Chem.StereoType.Atom_Tetrahedral:
        return None
    center = missing[0].centeredOn
    matches = target.GetSubstructMatches(original, useChirality=True, uniquify=False, maxMatches=1025)
    if not matches or len(matches) > 1024 or len({x[center] for x in matches}) != 1:
        return None
    index = matches[0][center]
    atom = target.GetAtomWithIdx(index)
    if (atom.GetAtomicNum() != 6 or atom.GetTotalNumHs() != 1 or atom.GetFormalCharge()
            or not (atom.IsInRingSize(5) or atom.IsInRingSize(6))):
        return None
    oxygens = [a for a in atom.GetNeighbors() if a.GetAtomicNum() == 8 and not a.GetFormalCharge()]
    ring = [a.GetIdx() for a in oxygens if a.GetDegree() == 2
            and target.GetBondBetweenAtoms(a.GetIdx(), index).IsInRing()]
    free = [a.GetIdx() for a in oxygens if a.GetDegree() == 1 and a.GetTotalNumHs() == 1]
    if len(oxygens) != 2 or len(ring) != 1 or len(free) != 1:
        return None
    opened = Chem.RWMol(target)
    opened.GetAtomWithIdx(index).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    opened.RemoveBond(index, ring[0])
    opened.GetBondBetweenAtoms(index, free[0]).SetBondType(Chem.BondType.DOUBLE)
    if Chem.SanitizeMol(opened, catchErrors=True):
        return None
    Chem.AssignStereochemistry(opened, cleanIt=True, force=True)
    if Chem.MolToSmiles(opened) != Chem.MolToSmiles(Chem.MolFromSmiles(chain)):
        return None
    return dict(hemiacetal=index, ring_oxygen=ring[0], hydroxyl=free[0])


def _match(target, name, parent, record):
    f, z, old, representative, _, keys = target
    graph = record["graph"]
    if not _equal(f, z, record["formula"], record["charge"]):
        return "composition_conflict", None
    if not old:
        return "no_agd_skeleton", None
    if keys and set(keys) != {Chem.MolToInchiKey(Chem.MolFromSmiles(old))}:
        return "original_key_conflict", None
    if not _compatible(old, graph) or not refines(old, graph):
        return "agd_connectivity_or_stereo_conflict", None
    label = name_graph_conflict(name, graph) or stereo_conflict(name, graph, old)
    if label and label != "optical_rotation_unverified":
        return label, None
    if label and name.casefold() not in {n.casefold() for n in parent.get("names", ())}:
        return "unconfirmed_optical_label", None
    if not _equal(f, z, parent.get("generalized_empirical_formula"), parent.get("charge")):
        return "chebi_composition_conflict", None
    before = parent.get("smiles_string", "")
    mol = Chem.MolFromSmiles(before) if before else None
    if (not mol or not parent.get("inchi_key_string") or not parent.get("inchi_string")
            or Chem.MolToInchiKey(mol) != parent["inchi_key_string"]
            or Chem.MolToInchi(mol) != parent["inchi_string"]):
        return "inconsistent_chebi_identifier", None
    bridge = None
    if not _compatible(before, graph):
        bridge = _reducing_end(old, graph, before)
        if not bridge:
            return "chebi_connectivity_or_stereo_conflict", None
    return "", dict(original=old, representative=representative, chebi_smiles=before,
                    chebi_key=parent["inchi_key_string"], label=label or "compatible",
                    reducing_end_comparison=bridge, member_only=True, ccd=record)


def audit(root, db, ccd_dir):
    """Check the pinned receipt, and persist only off-model member evidence."""
    root, directory = Path(root), Path(ccd_dir)
    receipt = json.loads((directory / _MANIFEST).read_text())
    if digest(receipt) != RECEIPT:
        raise ValueError("Changed public CCD receipt")
    with rdBase.BlockLogs():
        targets, routes, codes, wanted = _links(root, db)
        if sorted(receipt["sha256"]) != wanted:
            raise ValueError("Incomplete public CCD inventory")
        entries = {c: _read(directory, c, receipt["sha256"][c]) for c in wanted}
        path = _check(root / "var/reaction-integration" / _CHEBI, _FROZEN[_CHEBI])
        ontology, _ = _ontology(path, set(codes))
        names = dict(db.execute("SELECT id,name FROM annotation_compound"))
        audit_rows, accepted, counts = [], [], Counter()
        for mid, target in sorted(targets.items()):
            events, grouped = [], defaultdict(list)
            for cid, links in sorted(routes[mid].items()):
                for code, edge in sorted(codes.get(cid, {}).items()):
                    reason, record = entries[code]
                    if record:
                        reason, evidence = _match(target, names[mid], ontology.get(cid, {}), record)
                        if evidence:
                            grouped[record["graph"]].append(dict(evidence, links=links, chebi=cid, xref=edge))
                    events.append(dict(ccd=code, chebi=cid, xref=edge, links=links, status=reason or "member"))
            for graph, proof in sorted(grouped.items()):
                accepted.append((mid, graph, dump(dict(member_only=True, evidence=proof))))
            decision = "member_only" if grouped else "no_verified_member" if events else "no_checked_link"
            counts[decision] += 1
            audit_rows.append((mid, decision, dump(dict(events=events, members=len(grouped)))))
    db.execute("""CREATE TABLE replay_ccd(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound(id), decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.execute("""CREATE TABLE replay_ccd_member(
        mid TEXT REFERENCES replay_ccd(mid), graph TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(mid,graph)) WITHOUT ROWID""")
    db.executemany("INSERT INTO replay_ccd VALUES(?,?,?)", audit_rows)
    db.executemany("INSERT INTO replay_ccd_member VALUES(?,?,?)", accepted)
    return dict(receipt=RECEIPT, rows=len(audit_rows), decisions=dict(counts), graphs=len(accepted),
                distinct_graphs=len({g for m, g, proof in accepted}), files=len(entries),
                file_checks=dict(Counter(reason or "verified" for reason, record in entries.values())))
