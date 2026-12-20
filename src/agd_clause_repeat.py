"""R24: paired, finite gamma-L-glutamyl F420 witnesses for Rhea repeat slots.

Validate only existing finite molecules. Neither a polymer accession nor its
drawing alone identifies a fixed-length compound. No EC or flux transfer.
ChEBI (EMBL-EBI, CC BY 4.0): release 258 registry and pinned public records.
"""
from collections import Counter
import gzip
import html
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_ec_evidence import _RDF_FILE, _RDF_SHA
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_witness import _strict
from .agd_ez_index import _composition
from .agd_formula_residual import _replay
from .agd_formula_trace import _check
from .agd_primary_chebi import _owl_hydrogens
from .agd_variant_sources import _ontology, _registry, _PATH, PINS


_DIR = "outputs/agd-primary-clauses-20261221/repeat/"
_RECEIPT = "0e36115cd360c8c146c2eff573c28880f64b51dd12b05e82f46940c7480aa988"
PINS_REPEAT = {_RDF_FILE: _RDF_SHA, _CHEBI: _CHEBI_SHA, _DIR + "receipt.json": _RECEIPT,
               **{_PATH + name + ".tsv.gz": PINS[_PATH + name + ".tsv.gz"]
                  for name in ("chemical_data", "structure_registry", "status")}}
_UNIT = "C5H6NO3"
_FAMILY = "coenzyme F420-(gamma-L-Glu)"
_N = "<i><sub>n</sub></i>"
# Independently catalogued finite ions; these are NOT ChEBI is-a assertions.
_DI = {"oxidized": "CHEBI:57922", "reduced": "CHEBI:57530"}


def _polymers(path, wanted):
    rows = {}
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if not (match := re.search(r"<rh:accession>(POLYMER:\d+)</rh:accession>", line)):
                continue
            block = []
            for line in stream:
                if line.startswith("</rdf:Description>"):
                    break
                block.append(line)
            raw = "".join(block)
            cid = re.findall(r'<rh:underlyingChebi rdf:resource="[^"]+/CHEBI_(\d+)"/>', raw)
            if len(cid) != 1 or "CHEBI:" + cid[0] not in wanted:
                continue
            if re.findall(r"<rh:polymerizationIndex>(.+?)</rh:polymerizationIndex>", raw) != ["n"]:
                continue  # n+1 is a different slot even when underlyingChebi is the same
            name, formula, charge = [html.unescape(re.search(f"<rh:{k}>(.+?)</rh:{k}>", raw)[1])
                                     for k in ("name", "formula", "charge")]
            state, _, label = name.partition(" ")
            if state not in _DI or label != _FAMILY + "(n)" or match[1] in rows:
                raise ValueError("Changed Rhea repeat definition")
            rows[match[1]] = dict(cid="CHEBI:" + cid[0], state=state, formula=formula, charge=charge)
    if (len(rows) != 2 or {v["state"] for v in rows.values()} != _DI.keys()
            or {v["cid"] for v in rows.values()} != wanted):
        raise ValueError("Incomplete pairing of Rhea and ChEBI repeat classes")
    return rows


def _extend(graph):
    """Attach through the sole terminal gamma-carboxyl, never the alpha site."""
    mol = Chem.MolFromSmiles(graph)
    tail = "N[C@@H](CCC(=O)[O-])C(=O)[O-]"
    sites = mol.GetSubstructMatches(
        Chem.MolFromSmarts("[NH][C@@H]([CH2][CH2]C(=O)[O-])C(=O)[O-]"), useChirality=True)
    if len(sites) != 1:
        return None
    joined = Chem.RWMol(Chem.CombineMols(mol, Chem.MolFromSmiles(tail)))
    joined.AddBond(sites[0][4], mol.GetNumAtoms(), Chem.BondType.SINGLE)
    joined.RemoveAtom(sites[0][6])
    Chem.SanitizeMol(joined)
    return Chem.MolToSmiles(joined)


def _finite(row, record, owl, registry):
    cid = row["cid"]
    profile = re.fullmatch(r"([A-Za-z0-9]+)\(C5H6NO3\)" + _N, row["formula"])
    charges = re.fullmatch(r"\((-?\d+)\)\(-1\)" + _N, row["charge"])
    if not profile or not charges or len(registry[cid]) != 1:
        raise ValueError("Invalid repeat unit or ambiguous registry: " + cid)
    raw, formula, charge, sid, status = registry[cid][0]
    base, z = profile[1], int(charges[1])
    ref, data = record["default_structure"], record["chemical_data"]
    entry = owl[cid]
    if (formula != f"({_UNIT})n.{base}" or formula != data["formula"]
            or formula != entry["generalized_empirical_formula"]
            or int(charge) != z - 1 or data["charge"] != z - 1
            or int(entry.get("charge", charge)) != z - 1 or str(ref["id"]) != sid
            or status not in {"CHECKED", "OK"} or record["ascii_name"] not in entry["names"]):
        raise ValueError("Conflicting repeat metadata: " + cid)
    forms = {}
    for n in (1, 2):
        counts = _composition(base) + Counter({k: n * v for k, v in _composition(_UNIT).items()})
        f = "".join(k + (str(v) if v > 1 else "") for k, v in sorted(counts.items()))
        if n == 1:
            key, inchi = ref["standard_inchi_key"], ref["standard_inchi"]
            graph = _strict(raw, f, z - n, key)
            fixed = _owl_hydrogens(ref["smiles"], Chem.MolFromSmiles(graph)) if graph else None
            if fixed is None:
                raise ValueError("Unresolved polymer drawing: " + cid)
        else:
            other = owl[_DI[row["state"]]]
            key, inchi = other["inchi_key_string"], other["inchi_string"]
            graph = _strict(other["smiles_string"], f, z - n, key)
            if (not graph or graph != _extend(forms[1]["graph"])
                    or other["generalized_empirical_formula"] != f or int(other["charge"]) != z - n):
                raise ValueError("Independent di-glutamyl ion conflict: " + cid)
        if not key or not graph or Chem.MolToInchi(Chem.MolFromSmiles(graph)) != inchi:
            raise ValueError("Conflicting full molecular identity: " + cid)
        forms[n] = dict(graph=graph, formula=f, charge=z - n, inchikey=key)
    return dict(forms=forms, structure_id=sid, aromatic_nh_positions=fixed,
                independent_di_ion=_DI[row["state"]])


def load(root):
    """Validate frozen source materials before accepting any repeat slot."""
    root = Path(root)
    records = {}
    for receipt in json.loads(_check(root / _DIR / "receipt.json", _RECEIPT).read_bytes()):
        code = receipt["id"]
        cid = f"CHEBI:{code}"
        item = json.loads(_check(root / _DIR / f"{code}.json", receipt["sha256"]).read_bytes())
        if (item["id"] != code or item["chebi_accession"] != cid or not item["is_released"]
                or item["modified_on"] != receipt["version"] or cid in records
                or receipt["url"] != f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/{code}/"):
            raise ValueError("Changed public ChEBI record: " + cid)
        records[cid] = item
    rows = _polymers(_check(root / _RDF_FILE, _RDF_SHA), set(records))
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), set(records) | set(_DI.values()))
    registry = _registry(root, records)
    with rdBase.BlockLogs():
        for row in rows.values():
            row.update(_finite(row, records[row["cid"]], owl, registry))
    return rows


def match(inputs, polymer_slot, compound):
    """One existing molecule, under its own charge, against one verified slot.

    The returned graph is the Rhea ionic form. A caller must also apply
    paired(), check stoichiometry, and verify its full equation independently.
    """
    mid = polymer_slot.get("mid")
    row = inputs.get(mid)
    if not row or polymer_slot.get("formula") != row["formula"]:
        return None
    charges = {polymer_slot[k] for k in ("charge", "raw_charge") if polymer_slot.get(k) is not None}
    counts = _composition(compound.get("formula"))
    if charges != {row["charge"]} or not counts:
        return None
    for n, form in row["forms"].items():
        if counts["C"] != _composition(form["formula"])["C"]:
            continue
        g = _strict(compound.get("graph"), compound["formula"], compound.get("charge"))
        if not g:
            return None
        # Deprotonation at a heterocyclic N may change the standardized InChI.
        # Replay the exact H/Q edits and demand graph equality in BOTH directions.
        proof = _replay(Chem.MolFromSmiles(g), Chem.MolFromSmiles(form["graph"]))
        delta = form["charge"] - int(compound["charge"])
        if (not proof or any(step[-1] * delta <= 0 for step in proof["forward"])
                or sum(v[-1] for v in proof["forward"]) != delta
                or sum(v[-1] for v in proof["reverse"]) != -delta):
            return None
        evidence = dict(polymer=mid, chebi=row["cid"], structure_id=row["structure_id"],
                        aromatic_nh_positions=row["aromatic_nh_positions"],
                        verified_di_ion=row["independent_di_ion"], inchikey=form["inchikey"],
                        source_graph=g, form=proof, receipt_sha256=_RECEIPT)
        return dict(n=n, state=row["state"], family=_FAMILY, unit=_UNIT, graph=form["graph"],
                    formula=form["formula"], charge=form["charge"], evidence=evidence)
    return None


def paired(a, b):
    """Require complementary states with identical repeat lengths."""
    return bool(a and b and a["family"] == b["family"] == _FAMILY
                and a["unit"] == b["unit"] == _UNIT and a["n"] == b["n"]
                and {a["state"], b["state"]} == _DI.keys())
