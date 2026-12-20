"""Distinguish the carbonyl of an alpha peptide from a gamma isopeptide.

An N-alpha acyl group does not describe the carboxyl used in the next
peptide. Bond orders can differ in a carboxylate or amidate resonance form.
Only a positive conflict with the exact EC clause can withdraw a label.
"""
from collections import Counter
import json
import re

from rdkit import Chem, rdBase

from .agd_union_prepare import dump

# N, C-alpha, alpha carbonyl, O, beta, gamma, side-chain carbonyl, O.
_GLU = Chem.MolFromSmarts("[#7]-[CH](-[C;D3]~[#8;D1])-[CH2]-[CH2]-[C;D3]~[#8;D1]")
_CAP = re.compile(r"\b(alpha|gamma)-f?420-(\d+)\b")
_PEPTIDE = re.compile(r"\b(alpha|gamma)-(?:[dl]-)?glu(?:tamyl|-(?!\())")
_SCHEMA = (
    """CREATE TABLE paired_linkage(mid TEXT PRIMARY KEY,name TEXT NOT NULL,
         decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE paired_withheld(equation_id TEXT,ec TEXT,mid TEXT REFERENCES paired_linkage,
         was_ready INTEGER NOT NULL CHECK(was_ready IN (0,1)),
         detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
)


def _normalize(name):
    return name.casefold().replace("α", "alpha").replace("γ", "gamma").replace("‑", "-")


def _chain(mol):
    # Carboxylate oxygens and resonance alternatives can give the same residue.
    residues = sorted({(n, ca, a, g) for n, ca, a, _, _, _, g, _ in mol.GetSubstructMatches(_GLU)})
    links, incoming, positions = {}, set(), []
    for n, ca, a, g in residues:
        for tag, idx in (("alpha", a), ("gamma", g)):
            carbonyl = mol.GetAtomWithIdx(idx)
            for atom in carbonyl.GetNeighbors():
                if atom.GetAtomicNum() != 7:
                    continue
                target = atom.GetIdx()
                positions.append(dict(alpha_carbon=ca, carbonyl=idx, nitrogen=target, linkage=tag))
                if not any(m == target for m, *_ in residues):
                    continue
                if n in links or target in incoming:
                    return None, positions
                links[n] = tag, target
                incoming.add(target)
    roots = [n for n, *_ in residues if n not in incoming]
    if len(roots) != 1 or len(links) != len(residues) - 1:
        return None, positions
    order, current = [], roots[0]
    while current in links and len(order) < len(residues):
        link, current = links[current]
        order.append(link)
    return (order if len(order) == len(links) else None), positions


def check(name, smiles):
    text = _normalize(name)
    cap, peptide = _CAP.search(text), _PEPTIDE.findall(text)
    if not cap and not peptide:
        return None
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles) if smiles else None
    if not mol or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        return "variable_or_missing_graph", {}
    order, sites = _chain(mol)
    detail = dict(chain=order, sites=sites, smiles=smiles)
    if not cap:
        if len(peptide) != 1 or len(sites) != 1:
            return "non_unique_peptide_context", detail
        detail["named"] = peptide[0]
        return ("consistent_peptide" if peptide[0] == sites[0]["linkage"] else "peptide_name_conflict"), detail
    tag, n = cap[1], int(cap[2])
    detail.update(named=tag, length=n)
    if n < 2:
        return "no_interresidue_bond", detail
    if order is None or len(order) != n - 1:
        return "unresolved_length", detail
    expected = ["gamma"] * (n - 2) + [tag]
    detail["expected"] = expected
    return ("consistent_chain" if order == expected else "terminal_bond_conflict"), detail


def audit(db, clauses, reference):
    from .agd_clause_graph import transfer
    from .agd_ionic_phosphate import _phosphate

    for sql in _SCHEMA:
        db.execute(sql)
    counts = Counter()
    for mid, name, g in db.execute("SELECT id,name,smiles FROM acid_active_compound ORDER BY id"):
        result = check(name or "", g)
        if result:
            decision, detail = result
            db.execute("INSERT INTO paired_linkage VALUES(?,?,?,?)", (mid, name, decision, dump(detail)))
            counts[decision] += 1
    # A terminal linkage named in every main clause is a positive constraint.
    # Other labels (including gamma-extension enzymes) are not revoked by name.
    for rid, mid, ec, ready, raw in db.execute("""
        SELECT t.equation_id,t.mid,a.ec,a.ez_ready,l.detail
        FROM paired_linkage l JOIN acid_active_term t ON t.mid=l.mid
        JOIN annotation_lookup a USING(equation_id)
        WHERE l.decision='terminal_bond_conflict' AND NOT a.scope_conflict AND NOT a.unverified_only
        ORDER BY 1,2,3"""):
        evidence = json.loads(raw)
        constraint = evidence["named"], str(evidence["length"])
        definitions = sorted(clauses.get(ec, ()))
        if definitions and all(constraint in _CAP.findall(_normalize(s)) for s in definitions):
            proof = transfer(evidence["smiles"], reference["graph"])
            if not proof:
                spec = db.execute("SELECT formula,charge,smiles FROM acid_active_compound WHERE id=?",
                                  (mid,)).fetchone()
                ion = _phosphate(spec)
                if ion and (tail := transfer(ion["intermediate"], reference["graph"])):
                    proof = dict(phosphate=ion, remaining=tail)
            if (reference["ec"] != ec or evidence["chain"] != reference["observed"]
                    or evidence["expected"] != reference["expected"]
                    or not proof):
                raise ValueError("Terminal conflict needs independent structural confirmation: " + mid)
            db.execute("INSERT INTO paired_withheld VALUES(?,?,?,?,?)", (
                rid, ec, mid, ready, dump(dict(clauses=definitions, required=list(constraint),
                                               observed=evidence["chain"], confirmation=proof,
                                               reason="terminal_bond_conflict"))))
    return dict(counts)
