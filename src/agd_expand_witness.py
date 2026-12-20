"""Find independently recorded molecular graphs for non-strict R6 participants.

Start from the *representative's* original accessions, never a display name
or a formula search. A missing SMILES is not the same as a rejected SMILES.
A ChEBI subclass is evidence for a specific member, not exact equivalence.
"""
from collections import defaultdict
import csv
from functools import lru_cache
import gzip
import html
import json
from pathlib import Path
import re
import sqlite3

from rdkit import Chem, rdBase

from .agd_ez_index import _composition, _molecule
from .agd_formula_graph import _concrete
from .agd_formula_sources import _FROZEN
from .agd_formula_trace import _check, _rows, _SEED_MANIFEST, _snapshot
from .agd_formula_verify import _graph


_R3 = "outputs/agd-formula-recovery-20261217/AGD-v2.7-R3/molecules.tsv"
_R3_SHA = "33d4112e017259fbfdca953a3aad79903e62c50c3150ab74200898761add0804"
_CHEBI = "rhea-143/raw/chebi.owl.gz"
_MNX = "rhea-143/raw/mnx45-chem_prop.tsv"
_XREF = "full/reference-snapshots/mnx45-chem_xref.tsv"
_SEED_ALIASES = "Biochemistry/Aliases/Unique_ModelSEED_Compound_Aliases.txt"
_KEYS = {"seed.compound": "ModelSEED", "chebi": "ChEBI", "metanetx.chemical": "MNX",
         "kegg.compound": "KEGG", "metacyc": "MetaCyc"}
_OWL = "http://purl.obolibrary.org/obo/CHEBI_"
_SPECIAL = {"MNXM01", "MNXM02", "MNXM03", "BIOMASS", "EMPTY"}


def _seq(value):
    return [value] if isinstance(value, str) else value or ()


def _targets(root, db):
    path = _check(root / _R3, _R3_SHA)
    inventory = {r["metabolite_id"]: (r["status"], r["smiles"]) for r in _rows(path)}
    for mid, f, z, graph, payload in db.execute("""
            SELECT c.id,c.formula,c.charge,c.smiles,m.annotations
            FROM annotation_compound c JOIN metabolite m ON m.id=c.id ORDER BY c.id"""):
        status, original = inventory[mid]
        if status not in ("missing_smiles", "unspecified_stereo"):
            continue  # never turn an invalid graph, isotope, salt or wildcard into a blank
        if graph != original or bool(graph) != (status == "unspecified_stereo"):
            raise ValueError("Changed R3 molecular graph: " + mid)
        data = json.loads(payload)
        representative = data["representative_legacy_id"]
        refs = data["source_members"][representative]["cross_references"]
        if set(_seq(refs.get("metanetx.chemical"))) & _SPECIAL:
            continue
        links = {(ns, value.removeprefix("metacyc.compound:"))
                 for key, ns in _KEYS.items() for value in _seq(refs.get(key))}
        yield mid, (f, z, graph, representative, links, _seq(refs.get("inchikey")))


@lru_cache(60000)
def _strict(graph, formula, charge, key=""):
    if not graph or not formula or not re.fullmatch(r"[+-]?\d+", str(charge)):
        return None
    raw = json.dumps({"representative_legacy_id": "w",
                      "source_members": {"w": {"cross_references": {"smiles": graph}}}})
    checked = _graph(formula, int(charge), raw)
    if checked and _concrete(checked[0]) == "ok":
        if key and Chem.MolToInchiKey(Chem.MolFromSmiles(checked[0])) != key:
            return None
        return checked[0]
    return None


@lru_cache(60000)
def _compatible(base, concrete):
    """Require identical connectivity, known tetrahedral and E/Z assignments."""
    if not base:
        return True
    a, status = _molecule(base)
    if not a or status != "ok":
        return False
    b = Chem.MolFromSmiles(concrete)
    if any(at.GetIsotope() or at.GetAtomMapNum() or at.GetNumRadicalElectrons() for at in a.GetAtoms()):
        return False
    return (Chem.MolToSmiles(a, isomericSmiles=False) == Chem.MolToSmiles(b, isomericSmiles=False)
            and b.HasSubstructMatch(a, useChirality=True))


def _chebi(path, ids):
    """Only a direct named is-a edge counts; never infer one from an OWL restriction."""
    if not ids:
        return
    wanted = {v.partition(":")[2] for v in ids}
    cls = re.compile(f'<rdf:Description rdf:about="{re.escape(_OWL)}(\\d+)">')
    isa = re.compile(f'<rdfs:subClassOf rdf:resource="{re.escape(_OWL)}(\\d+)"/>')
    code, fields, parents = None, {}, set()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                match = cls.match(line)
                code = match[1] if match else None
                fields, parents = {}, set()
            elif code and line.startswith("</rdf:Description>"):
                if (code in wanted or parents) and fields.get("deprecated") != "true":
                    yield ("CHEBI:" + code, fields.get("smiles_string", ""),
                           fields.get("generalized_empirical_formula", ""), fields.get("charge", ""),
                           fields.get("inchi_key_string", ""), parents)
                code = None
            elif code and line.startswith("<rdfs:subClassOf "):
                if (match := isa.match(line)) and match[1] in wanted:
                    parents.add("CHEBI:" + match[1])
            elif code and line.startswith(("<chemrof:smiles_string", "<chemrof:charge",
                                           "<chemrof:generalized_empirical_formula",
                                           "<chemrof:inchi_key_string", "<owl:deprecated")):
                start, _, text = line.partition(">")
                fields[start.split(":")[1].split()[0]] = html.unescape(text.partition("<")[0])


def _seed(raw, ids):
    directory = raw / "modelseed-2026/raw"
    receipt = json.loads(_check(directory / "snapshot.json", _SEED_MANIFEST).read_bytes())
    data = _snapshot(directory, receipt, "compound", ("smiles", "formula", "charge", "inchikey", "is_obsolete"))
    sha, = (item["sha256"] for item in receipt["files"] if item["path"] == _SEED_ALIASES)
    refs = defaultdict(set)
    for r in _rows(_check(directory / _SEED_ALIASES, sha), csv.QUOTE_NONE):
        cid, source, code = r["ModelSEED ID"], r["Source"], r["External ID"]
        if cid in ids and source in ("ChEBI", "MetaCyc", "KEGG", "metanetx.chemical"):
            if source == "ChEBI":
                code = "CHEBI:" + code.removeprefix("CHEBI:")
            refs[cid].add(("MNX" if source == "metanetx.chemical" else source, code))
    backwards = defaultdict(set)
    with _check(raw / _XREF, _FROZEN[_XREF]).open() as stream:
        for line in stream:
            if not line.startswith("seed.compound:"):
                continue
            tag, mid, note = line.rstrip("\n").split("\t", 2)
            cid = tag.partition(":")[2]
            if cid in ids and "secondary/obsolete/fantasy" not in note:
                backwards[cid].add(mid)
    for cid in sorted(ids):
        if cid not in data or data[cid][4] != "0":
            continue
        g, f, z, key, _ = data[cid]
        token = ("ModelSEED", cid)
        yield token, g, f, z, key, None
        if g or key or len(backwards[cid]) != 1:
            continue
        mid, = backwards[cid]
        if mid not in _SPECIAL and ("MNX", mid) in refs[cid]:
            yield token, "", f, z, "", (mid, refs[cid])


def _properties(raw, mnx):
    with _check(raw / _MNX, _FROZEN[_MNX]).open() as stream:
        for line in stream:
            cid, _, rest = line.partition("\t")
            if cid not in mnx or cid in _SPECIAL:
                continue
            name, tag, f, z, _, _, key, g = rest.rstrip("\n").split("\t")
            prefix, _, code = tag.partition(":")
            origin = {"chebi": ("ChEBI", "CHEBI:" + code), "keggC": ("KEGG", code),
                      "metacycM": ("MetaCyc", code), "seedM": ("ModelSEED", code)}.get(prefix)
            yield cid, g, f, z, key, origin


def _bank(raw, db, targets):
    """Index recorded graphs by explicit external identifiers and relation type."""
    wanted = defaultdict(set)
    for f, z, base, representative, refs, keys in targets.values():
        for ns, accession in refs:
            wanted[ns].add(accession)
    bank, known, seed_paths = defaultdict(list), {}, defaultdict(list)
    for token, g, f, z, key, path in _seed(raw, wanted["ModelSEED"]):
        if path:
            mid, refs = path
            wanted["MNX"].add(mid)
            seed_paths[mid].append((token, f, z, refs))
        else:
            known[token] = g
            if g:
                bank[token].append((token, g, f, z, key, "publisher", {}))

    for mid, g, f, z, key, origin in _properties(raw, wanted["MNX"]):
        location = "MNX", mid
        if g:
            bank[location].append((location, g, f, z, key, "publisher", {}))
        for token, seed_f, seed_z, refs in seed_paths[mid]:
            # Both directions must agree; require the actual owner of the MNX
            # graph to be named in the same ModelSEED accession history.
            if (not g or not key or origin not in (refs | {token})
                    or _composition(seed_f) != _composition(f) or seed_z != z):
                continue
            bank[token].append((location, g, f, z, key, "reciprocal_seed_mnx",
                                dict(preferred=list(origin), backlink=token[1])))

    for cid, g, f, z, key, parents in _chebi(_check(raw / _CHEBI, _FROZEN[_CHEBI]), wanted["ChEBI"]):
        token = "ChEBI", cid
        known[token] = g
        if not g or not key:
            continue
        if cid in wanted["ChEBI"]:
            bank[token].append((token, g, f, z, key, "publisher", {}))
        for ref in sorted(parents):
            bank["ChEBI", ref].append((token, g, f, z, key, "chebi_subclass",
                                      dict(child=cid, parent=ref, predicate="rdfs:subClassOf")))

    for ns, cid, g, raw_record in db.execute("""
            SELECT source,accession,graph,packet FROM annotation_molecule
            WHERE graph!='' AND source IN ('KEGG','MetaCyc','ModelSEED','MNX','Rhea') ORDER BY 1,2"""):
        ns = "ChEBI" if ns == "Rhea" else ns
        if cid not in wanted[ns] or cid in _SPECIAL:
            continue
        packet = json.loads(raw_record)
        if packet.get("obsolete"):
            continue
        key = packet.get("graph_inchikey") or packet.get("inchikey") or ""
        if not isinstance(key, str):
            continue
        token = ns, cid
        bank[token].append((token, g, packet["formula"], packet["charge"], key,
                            "r6_accession", dict(archive=packet.get("origin", ns))))
    return bank, known


def _protected_carbon(original, smiles, anomer_label):
    """Keep a source-defined D/L scaffold. Only a free hemiacetal can vary at C."""
    if not original or not _compatible(original, smiles):
        return False
    parent, _ = _molecule(original)
    if not any(a.GetAtomicNum() == 6 and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED
               for a in parent.GetAtoms()):
        return False
    unknown = []
    for site in Chem.FindPotentialStereo(parent):
        if site.specified == Chem.StereoSpecified.Specified:
            continue
        if site.type != Chem.StereoType.Atom_Tetrahedral:
            return False
        atom = parent.GetAtomWithIdx(site.centeredOn)
        if atom.GetAtomicNum() == 6:
            unknown.append(atom)
    if not unknown:
        return True
    if len(unknown) != 1 or anomer_label:
        return False
    center, = unknown
    if not (center.IsInRingSize(5) or center.IsInRingSize(6)):
        return False
    # Ring oxygen attached to the candidate carbon on a cyclic bond, plus
    # one free hydroxyl. An ordinary ring alcohol is not an anomeric site.
    oxygens = [a for a in center.GetNeighbors() if a.GetAtomicNum() == 8 and not a.GetFormalCharge()]
    return (len(oxygens) == 2
            and any(a.GetDegree() == 1 and a.GetTotalNumHs() == 1 for a in oxygens)
            and any(a.GetDegree() == 2 and parent.GetBondBetweenAtoms(
                center.GetIdx(), a.GetIdx()).IsInRing() for a in oxygens))


@lru_cache(32768)
def stereo_conflict(name: str, smiles: str, original: str = "") -> str:
    """A negative control only. Never construct or pick a graph from a name.

    A positional descriptor can be checked without numbering the entire
    structure only when every relevant stereocentre has the same descriptor.
    Unresolved positional assignments and mixtures are not positive evidence.
    """
    text = re.sub(r"<[^<>]*>", "", html.unescape(name or "")).replace("−", "-")
    if re.search(r"(?i)\b(?:rac|racemate|racemic|mixture|DL|meso)\b|±|\+/-|[rs]\*|\b[RS]{2}\b", text):
        return "mixed_or_relative_stereochemistry"
    if re.search(r"(?i)(?:\b[Dd]\d+\b|\b(?:13C|14C|15N|18O)\b|deuterated|tritiated)", text):
        return "labelled_isotope"
    if re.search(r"\([+-]\)", text):
        return "optical_rotation_unverified"
    anomer = bool(re.search(r"(?i)(?:\b(?:alpha|beta)\b|[αβ])", text))
    relative_carbon = re.search(r"(?i)(?:alpha|beta|[αβ])[- ]*[dl]\b|\([dl]\)-isomer", text)
    if relative_carbon or re.search(r"(?:^|[- (])(?:D|L)-[a-zA-Z]", text):
        if not _protected_carbon(original, smiles, anomer):
            return "relative_stereochemistry_unverified"
    elif anomer and original and _protected_carbon(original, smiles, False):
        if not _protected_carbon(original, smiles, True):
            return "anomeric_configuration_unverified"
    # A bare S in S-adenosyl or methionine S-oxide denotes the atom.
    labels = re.findall(r"(?:\d+['′]?|[(,]\s*)([RSEZ])(?=[,)\-])", text)
    alkene = [s for s in labels if s in "EZ"]
    absolute = [s for s in labels if s in "RS"]
    relative = re.findall(r"(?i)\b(cis|trans)\b", text)
    if not (absolute or alkene or relative):
        return ""
    mol, _ = _molecule(smiles)
    if not mol:
        return "no_graph"
    if absolute:
        centers = [v for _, v in Chem.FindMolChiralCenters(mol, includeUnassigned=False,
                                                           useLegacyImplementation=False)]
        if len(absolute) > len(centers) or any(v not in centers for v in absolute):
            return "absolute_configuration_conflict"
        if len(set(centers)) != 1:
            return "stereocenter_positions_unverified"
    if alkene or relative:
        labels = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z"}
        bonds = [labels[b.GetStereo()] for b in mol.GetBonds() if b.GetStereo() in labels]
        expected = alkene + ["E" if v.lower() == "trans" else "Z" for v in relative]
        if len(expected) > len(bonds) or any(v not in bonds for v in expected):
            return "double_bond_configuration_conflict"
        if len(set(bonds)) != 1:
            return "double_bond_positions_unverified"
    return ""


def _select(target, bank, known, name=""):
    f, z, base, representative, refs, keys = target
    hits = defaultdict(list)
    for token in sorted(refs):
        for origin, g, formula, charge, key, relation, detail in bank[token]:
            if str(z) != str(charge) or _composition(f) != _composition(formula):
                continue
            graph = _strict(g, formula, charge, key)
            if not graph or not _compatible(base, graph):
                continue
            source = known.get(token)
            if source and not _compatible(source, graph):
                continue
            if stereo_conflict(name, graph, base or source or ""):
                continue
            if keys and {Chem.MolToInchiKey(Chem.MolFromSmiles(graph))} != set(keys):
                continue
            proof = dict(relation=relation, representative=representative, original=list(token),
                         formula=f, charge=z, original_smiles=base, source_smiles=g,
                         source_key=key, **detail)
            hits[graph].append(dict(smiles=graph, source=origin[0], accession=origin[1], proof=proof))
    # Competing direct identities are not license to select an isomer. Named
    # ChEBI children are distinct specific members and remain separate.
    if len(hits) > 1 and not all(
            any(r["proof"]["relation"] == "chebi_subclass" for r in rows) for rows in hits.values()):
        return []
    result = []
    for graph, rows in sorted(hits.items()):
        first = rows[0]
        first["proof"]["other_support"] = [
            [r["source"], r["accession"], r["proof"]["relation"]] for r in rows[1:]]
        result.append(first)
    return result


def witnesses(root: Path, db: sqlite3.Connection) -> dict[str, list[dict]]:
    """Return proof-bearing concrete members, leaving all R6 molecules untouched."""
    root = Path(root)
    with rdBase.BlockLogs():
        targets = dict(_targets(root, db))
        bank, known = _bank(root / "var/reaction-integration", db, targets)
        names = dict(db.execute("SELECT id,name FROM annotation_compound"))
        return {mid: rows for mid, target in targets.items()
                if (rows := _select(target, bank, known, names[mid]))}
