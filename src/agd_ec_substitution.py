"""Structural EC lookup evidence, restricted to verified one-R substitutions.

A Rhea subclass provides a positive example, not an EC transfer to a protein.
Both variable ChEBI molecules must have the corresponding generic classes as
ancestors and reproduce both generic graphs by removing the *same* fragment.
The fixed terms, signs, counts, sites, atomic charges and stereochemistry are
checked. Unknown structural scope, symbolic carriers and multiple R groups
are not inferred. Only existing, verified AGD catalogue equations are linked.
"""

from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import io
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_ec_evidence import _compatible
from .agd_ez_index import canonical_smiles
from .agd_source_resolution import _AUDIT_FILE, _audit_index, resolve_rhea


_CHEBI = "var/reaction-integration/rhea-143/raw/chebi.owl.gz"
_CHEBI_SHA = "4a20804e538c14c6df944ca7103212539c6dcae09ed755b8496cdda0d8452c19"


def _ontology(path, wanted):
    """Read only named ChEBI subclass edges and SMILES from the pinned OWL."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != _CHEBI_SHA:
        raise ValueError("ChEBI OWL SHA-256 mismatch")
    # Frozen serialization: anonymous OWL restrictions are not is-a edges.
    named = re.compile(rb'<rdf:Description rdf:about="http://purl.obolibrary.org/obo/CHEBI_(\d+)">')
    parent = re.compile(rb'<rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/CHEBI_(\d+)"/>')
    tag = b"<chemrof:smiles_string>"
    parents, smiles = defaultdict(set), {}
    current = None
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as stream:
        for line in stream:
            if line.startswith(b"<rdf:Description "):
                match = named.match(line)
                current = "CHEBI:" + match[1].decode() if match else None
            elif line.startswith(b"</rdf:Description>"):
                current = None
            elif current and line.startswith(b"<rdfs:subClassOf "):
                if match := parent.match(line):
                    parents[current].add("CHEBI:" + match[1].decode())
            elif current in wanted and line.startswith(tag):
                smiles[current] = line[len(tag):].partition(b"<")[0].decode()
    return parents, smiles


def _descends(child, parent, parents):
    if child == parent:
        return False
    seen, todo = set(), {child}
    while todo:
        key = todo.pop()
        seen.add(key)
        direct = parents.get(key, set())
        if parent in direct:
            return True
        todo.update(direct - seen)
    return False


def _pattern(smiles):
    """Require a connected graph with exactly one terminal, singly bound wildcard."""
    if not smiles:
        return None
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
    if not mol or len(Chem.GetMolFrags(mol)) != 1:
        return None
    wild = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if (len(wild) != 1 or wild[0].GetDegree() != 1
            or wild[0].GetBonds()[0].GetBondType() != Chem.BondType.SINGLE):
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def _fragment(smiles, pattern):
    """Cut a single bond. One side must be exactly the parent with its '*'.

    Return the unique other side with its attachment point, not an elemental
    formula. Ambiguous cuts, positional isomers and missing stereo do not pass.
    """
    mol = Chem.MolFromSmiles(smiles)
    if not mol or not pattern or len(Chem.GetMolFrags(mol)) != 1:
        return None
    matches = set()
    for bond in mol.GetBonds():
        if bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
            continue
        cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], dummyLabels=[(0, 0)])
        pieces = Chem.MolToSmiles(cut, isomericSmiles=True).split(".")
        if len(pieces) == 2 and pieces.count(pattern) == 1:
            pieces.remove(pattern)
            matches.add(pieces[0])
    return matches.pop() if len(matches) == 1 else None


def _family(row, smiles):
    terms = row["participants"]
    varying = [p for p in terms if not p["inchikey"]]
    if len(varying) != 2 or {p["signed_coefficient"] for p in varying} != {"-1", "1"}:
        return None
    patterns = {}
    for term in varying:
        accession = term["accession"]
        graph = _pattern(smiles.get(accession))
        if not graph or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)*R", term["formula"] or ""):
            return None
        patterns[int(term["signed_coefficient"])] = (accession, graph)
    fixed = {t["accession"] for t in terms if t["inchikey"]}
    if not fixed or len(fixed) != len(terms) - 2:
        return None
    return fixed, patterns


def _substitution(parent, child, family, parents, smiles, ec):
    fixed, patterns = family
    changes = [p for p in child["participants"] if p["accession"] not in fixed]
    if len(changes) != 2:
        return None
    for sign in (1, -1):
        if _compatible(parent, child, sign, ec) != "ok":
            continue
        substitutions = {}
        fragments = set()
        for term in changes:
            base, pattern = patterns[Fraction(term["signed_coefficient"]) * sign]
            specific = term["accession"]
            if not _descends(specific, base, parents) or specific not in smiles:
                break
            fragment = _fragment(smiles[specific], pattern)
            if not fragment:
                break
            fragments.add(fragment)
            substitutions[base] = specific
        if len(substitutions) == 2 and len(fragments) == 1:
            return dict(orientation=sign, replacement=substitutions, fragment=fragments.pop())
    return None


def _verified_id(root, database, index, child, smiles):
    result = resolve_rhea(database, child["master_id"], resource_root=root)
    if result["equation_check"] != "verified" or result["status"] != "resolved":
        return None
    rid = result["reaction_id"]
    rows = index.execute("""
        SELECT t.metabolite_id, t.coefficient, t.role, c.smiles
        FROM term t JOIN compound c USING(metabolite_id)
        JOIN catalogue r USING(reaction_id)
        WHERE reaction_id=? AND c.status='ok' AND r.status='metabolic'
    """, (rid,)).fetchall()
    scale = Fraction(result["scale_agd_vs_source"])
    observed = {(mid, Fraction(q), role, graph) for mid, q, role, graph in rows}
    terms = result["source_terms"]
    expected = {(t["metabolite_id"], Fraction(t["coefficient"]) * scale, 0,
                 canonical_smiles(smiles.get("CHEBI:" + t["chebi"]))) for t in terms}
    if (len(terms) == len(rows) == len(expected) and observed == expected
            and all(graph for _, _, _, graph in expected)):
        return rid
    return None


def evidence(root, database, index, *, seeded):
    """Yield inferred lookup links, never replacing direct subclass decisions.

    seeded contains ALL direct Rhea edges including rejects, after conflicting
    EC claims have been marked by the caller. Each parent needs a validated
    direct child that passes this same two-sided graph test. This is one hop:
    inferred rows cannot serve as seeds.
    """
    root = Path(root)
    direct = defaultdict(set)
    allowed = defaultdict(list)
    for row in seeded:
        if row["basis"] != "rhea_subclass":
            continue
        direct[row["parent"]].add(row["child"])
        if row["reason"] == "ok":
            allowed[row["parent"]].append(row)
    if not allowed:
        return
    ledger = root / _AUDIT_FILE
    info = ledger.stat()
    records = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    wanted = set()
    postings = defaultdict(set)
    for key, row in records.items():
        if key != row["master_id"]:
            continue
        for term in row["participants"]:
            wanted.add(term["accession"])
            if row["complete_structure"] and row["rhea_status"] == "Approved":
                postings[term["accession"]].add(key)
    parents, smiles = _ontology(root / _CHEBI, wanted)
    for pid, seeds in sorted(allowed.items()):
        parent = records[pid]
        family = _family(parent, smiles)
        if not family or len(set(parent["ec"])) != 1:
            continue
        ec = parent["ec"][0]
        for seed in seeds:
            example = records[seed["child"]]
            if (seed["ec"] == ec and _substitution(parent, example, family, parents, smiles, ec)
                    and _verified_id(root, database, index, example, smiles) == seed["reaction_id"]):
                break
        else:
            continue
        fixed, _ = family
        matches = set.intersection(*(postings[key] for key in fixed))
        for cid in sorted(matches - direct[pid]):
            child = records[cid]
            proof = _substitution(parent, child, family, parents, smiles, ec)
            if proof:
                rid = _verified_id(root, database, index, child, smiles)
                if rid:
                    yield dict(parent=pid, child=cid, ec=ec, basis="structure_substitution",
                               reason="ok", reaction_id=rid, seed_child=seed["child"],
                               chebi_sha256=_CHEBI_SHA, **proof)
