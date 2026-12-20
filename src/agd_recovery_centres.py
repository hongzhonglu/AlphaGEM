"""R13: replay already registered terminal imine drawings against complete originals.

No geometry is generated. Proton edits must reproduce both recorded drawings;
an explicit stereochemical hydrogen is accepted only from the target original.
Metal coordination and missing non-terminal configurations remain unassigned.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import re

from rdkit import Chem, rdBase

from .agd_expand_witness import stereo_conflict
from .agd_formula_join import balance, signature
from .agd_formula_residual import _edit
from .agd_ionic_columns import coarse, match
from .agd_ionic_sites import _validated, name_graph_conflict, prove
from .agd_position_rules import assess
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_replay_descriptors import conflict
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump


_SCHEMA = """
CREATE TABLE recovery_centre(parent TEXT PRIMARY KEY REFERENCES replay_space,decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE recovery_centre_trial(parent TEXT REFERENCES recovery_centre,child TEXT REFERENCES annotation_equation,
    decision TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
    detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,child)) WITHOUT ROWID;
CREATE TABLE recovery_centre_site(mid TEXT PRIMARY KEY REFERENCES annotation_compound,decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
"""


def _sites(mol):
    """Keep the actual terminal atom, not RDKit's missing-neighbour sentinel."""
    sites, terminal = [], []
    for item in Chem.FindPotentialStereo(mol):
        if item.specified == Chem.StereoSpecified.Specified:
            continue
        if item.type == Chem.StereoType.Bond_Double:
            if max(item.controllingAtoms[0], item.controllingAtoms[2]) < mol.GetNumAtoms():
                continue
            bond = mol.GetBondWithIdx(item.centeredOn)
            a, b = bond.GetBeginAtom(), bond.GetEndAtom()
            if a.GetDegree() != 1:
                a, b = b, a
            if (a.GetDegree() == 1 and a.GetSymbol() == "N" and a.GetTotalNumHs() == 1
                    and b.GetSymbol() == "C" and not a.GetFormalCharge() and not b.GetFormalCharge()):
                terminal.append(a.GetIdx())
            sites.append(dict(type="terminal_bond", atom=a.GetIdx(), other=b.GetIdx(), element=a.GetSymbol(),
                              partner=b.GetSymbol(), charge=a.GetFormalCharge(), hydrogens=a.GetTotalNumHs()))
        else:
            atom = mol.GetAtomWithIdx(item.centeredOn)
            if item.type == Chem.StereoType.Atom_Tetrahedral and atom.GetAtomicNum() in (6, 7, 14, 15, 16, 33, 34):
                continue
            sites.append(dict(type=str(item.type), atom=atom.GetIdx(), element=atom.GetSymbol(),
                              charge=atom.GetFormalCharge(), valence=atom.GetTotalValence(), degree=atom.GetDegree(),
                              neighbors=sorted(n.GetSymbol() for n in atom.GetNeighbors())))
    return sites, terminal


def _ion(old, new, terminal):
    """No loss of a known double-bond orientation; only an unassigned terminal N may collapse."""
    key = Chem.MolToInchiKey(old)
    if (not terminal or old.GetNumAtoms() != new.GetNumAtoms() or old.GetNumBonds() != new.GetNumBonds()
            or not key or key[:-2] != Chem.MolToInchiKey(new)[:-2]):
        return None
    query = Chem.RWMol(old)
    for atom in old.GetAtoms():
        loose = Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]")
        loose.SetChiralTag(atom.GetChiralTag())
        query.ReplaceAtom(atom.GetIdx(), loose)
    for mapping in new.GetSubstructMatches(query, useChirality=True, uniquify=False, maxMatches=0):
        atoms = [new.GetAtomWithIdx(mapping[i]) for i in terminal]
        if any(a.GetDegree() != 1 or a.GetTotalNumHs() != 2 or a.GetFormalCharge() != 1 for a in atoms):
            continue
        forward = _edit(old, new, mapping)
        if not forward or any(abs(n) != 1 for i, j, e, n in forward):
            continue
        reverse = _edit(new, old, [mapping.index(i) for i in range(len(mapping))])
        if reverse == sorted([j, i, e, -n] for i, j, e, n in forward):
            return dict(method="terminal_ion", forward=forward, reverse=reverse,
                        mapping=list(mapping), centres=terminal, delta=sum(n for i, j, e, n in forward))
    return None


def _explicit(old, new, terminal):
    """Erase only archived N-H geometry. Every other bond and configuration must replay exactly."""
    hs = [a for a in new.GetAtoms() if a.GetAtomicNum() == 1]
    if not terminal or len(hs) != len(terminal) or new.GetNumAtoms() != old.GetNumAtoms() + len(hs):
        return None
    clean = Chem.RWMol(new)
    sites = []
    for h in hs:
        if h.GetDegree() != 1 or h.GetIsotope() or h.GetFormalCharge():
            return None
        n = h.GetNeighbors()[0]
        if n.GetAtomicNum() != 7 or n.GetDegree() != 2 or n.GetFormalCharge():
            return None
        bonds = [b for b in n.GetBonds() if b.GetBondTypeAsDouble() == 2]
        if (len(bonds) != 1 or bonds[0].GetOtherAtom(n).GetSymbol() != "C"
                or bonds[0].GetStereo() in (Chem.BondStereo.STEREONONE, Chem.BondStereo.STEREOANY)):
            return None
        bond = bonds[0]
        sites.append(dict(h=h.GetIdx(), n=n.GetIdx(), bond=bond.GetIdx(), stereo=str(bond.GetStereo())))
        clean.GetBondWithIdx(bond.GetIdx()).SetStereo(Chem.BondStereo.STEREONONE)
    for idx in sorted((h.GetIdx() for h in hs), reverse=True):
        clean.RemoveAtom(idx)
    for bond in clean.GetBonds():
        bond.SetBondDir(Chem.BondDir.NONE)
    Chem.SetDoubleBondNeighborDirections(clean)
    if Chem.SanitizeMol(clean, catchErrors=True) or Chem.MolToSmiles(clean) != Chem.MolToSmiles(old):
        return None
    return dict(method="explicit_original_h", archived=sites, delta=0)


def _terminal(name, original, target):
    left, right = _validated(original, False), _validated(target, True)
    if not left or not right:
        return None
    sites, terminal = _sites(left)
    if not terminal or len(terminal) != len(sites):
        return None
    result = _ion(left, right, terminal) or _explicit(left, right, terminal)
    if not result or result["delta"] != target[2] - original[2]:
        return None
    # A relative name may already have been undecidable. No new warning or
    # explicit contradiction can be introduced by locating the archived form.
    a, b = original[0], target[0]
    warning = stereo_conflict(name, b, a)
    if (name_graph_conflict(name, b) or conflict(name, b, b) or assess(name, a, b)[0] == "conflict"
            or warning and (warning != "relative_stereochemistry_unverified"
                            or stereo_conflict(name, a, a) != warning)):
        return None
    return dict(result, source=a, target=b, prior_warning=warning)


def _seed_missing(db, code, read, graphs):
    """An empty source drawing needs a direct, unique ChEBI code and two exact graph records."""
    row = db.execute("""SELECT m.packet,i.decision,i.metabolite_id FROM annotation_molecule m
        JOIN modelseed_compound_intake i ON i.source_id=m.accession
        WHERE m.source='ModelSEED' AND m.accession=? AND m.issue='missing_or_generic_structure'""",
                     (code,)).fetchone()
    if not row:
        return None
    item, link, mid = json.loads(row[0]), json.loads(row[1]), row[2]
    if (item.get("id") != code or item.get("source") != "ModelSEED" or item.get("obsolete")
            or item.get("smiles") or item.get("inchikey") or link.get("source_smiles")
            or link.get("source_inchikey") or link.get("known_conflicts") or link.get("source_warnings")
            or link.get("accession") != code or link.get("target") != mid or mid not in graphs):
        return None
    labels = [s.strip() for s in link.get("upstream_aliases", "").split("|") if s.strip().startswith("ChEBI:")]
    if len(labels) != 1 or not (tag := re.fullmatch(r"ChEBI:\s*(\d+)", labels[0])):
        return None
    cid = "CHEBI:" + tag[1]
    graph = read("Rhea", cid)
    if (not graph or graph != graphs[mid] or graph[1:] != (item.get("formula"), item.get("charge"))
            or link.get("original_formula") != graph[1] or link.get("original_charge") != graph[2]):
        return None
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(graph[0]))
    raw = db.execute("SELECT packet FROM annotation_molecule WHERE source='Rhea' AND accession=?",
                     (cid,)).fetchone()
    if not key or not raw or json.loads(raw[0]).get("inchikey") != key:
        return None
    refs = []
    for acc, packet in db.execute("""SELECT accession,packet FROM annotation_molecule WHERE source='MNX'
            AND issue='' AND lower(json_extract(packet,'$.preferred'))=? ORDER BY accession""", (cid.lower(),)):
        if read("MNX", acc) != graph or json.loads(packet).get("inchikey") != key:
            return None
        refs.append(acc)
    if not refs:
        return None
    return dict(seed=code, chebi=cid, mnx=refs, key=key, mid=mid, graph=graph)


def _receipts(db, child, key, graphs, read):
    evidence, rejected = [], {}
    for source, acc, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
            WHERE equation_id=? OR (source,accession) IN (
                SELECT source,accession FROM annotation_origin WHERE prior_id=?) ORDER BY 1,2""", (child, child)):
        record = json.loads(raw)
        if record.get("id") != acc or record.get("source") != source:
            raise ValueError("Original record identity changed: " + child)
        bridges = {}

        def lookup(namespace, code):
            graph = read(namespace, code)
            if graph or namespace != "ModelSEED":
                return graph
            proof = _seed_missing(db, code, read, graphs)
            if proof:
                bridges[code] = proof
                return proof["graph"]
            return None

        reason = _original(record, key, lookup)
        if reason == "exact_column":
            evidence.append(dict(source=source, accession=acc, terms=record["terms"], bridges=bridges))
        else:
            rejected[source + ":" + acc] = reason
    return dict(originals=evidence, rejected=rejected)


def _index(db, graphs, parents):
    relevant, targets, equations = set(), defaultdict(list), {}
    for rid, part, strict, raw, registered in db.execute("""SELECT id,partition,strict_structure,terms,chemical_key
            FROM annotation_equation WHERE strict_structure OR id IN
            (SELECT parent FROM replay_space WHERE mode='blocked' AND EXISTS(
                SELECT 1 FROM json_each(detail,'$.blockers') WHERE value='unsupported_centres'))
            ORDER BY strict_structure,id"""):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        key = coarse(terms, graphs)
        if strict and key not in relevant:
            continue
        if balance([(*graphs[m][1:], q) for m, k, q in terms]):
            raise ValueError("Unbalanced archived equation: " + rid)
        if strict:
            targets[key].append(rid)
        elif key:
            relevant.add(key)
        equations[rid] = part, terms, registered, key
    if not parents.keys() <= equations.keys():
        raise ValueError("Missing unsupported-centre parent")
    return equations, targets


def _compare(parent, child, blockers, equations, graphs, witness, receipt):
    part, source, _, _ = equations[parent]
    other, target, key, _ = equations[child]
    if part != other:
        return "partition_mismatch", {}, {}
    status, proof = match(source, target, graphs, witness)
    if status != "verified_column":
        return status, {}, proof
    moves = {s["mid"]: s["target"] for s in proof["slots"]}
    if not blockers.keys() <= moves.keys():
        raise ValueError("Missing original slot: " + parent)
    if any(s["evidence"]["method"] not in {"terminal_ion", "explicit_original_h"}
           for s in proof["slots"] if s["mid"] in blockers):
        return "unverified_centre", {}, proof
    column = signature([(graphs[m][0], k, q) for m, k, q in target])
    if not column or _encode_key(column) != key:
        raise ValueError("Changed target key: " + child)
    proof.update(receipt(child, column))
    if not proof["originals"]:
        return "no_exact_original", {}, proof
    replacements = {m: graphs[t][0] for m, t in moves.items() if graphs[m] != graphs[t]}
    return "registered", replacements, proof


def audit(root, db):
    """Use the frozen R12 original packets only; no model, flux or EC updates."""
    for statement in _SCHEMA.split(";"):
        if statement.strip():
            db.execute(statement)
    names, graphs = {}, {}
    for mid, name, formula, charge, graph in db.execute("SELECT * FROM annotation_compound"):
        names[mid], graphs[mid] = name, (graph, formula, charge)
    parents = {r: json.loads(raw)["blockers"] for r, raw in db.execute("""SELECT parent,detail
        FROM replay_space WHERE mode='blocked' AND EXISTS(
            SELECT 1 FROM json_each(detail,'$.blockers') WHERE value='unsupported_centres') ORDER BY parent""")}
    mids = {m for block in parents.values() for m, issue in block.items() if issue == "unsupported_centres"}
    axes = {m: json.loads(raw)["blockers"] for m, raw in db.execute(
        "SELECT mid,detail FROM variant_axis WHERE mode='unsupported_centres'") if m in mids}
    if len(parents) != 645 or mids != axes.keys():
        raise ValueError("Incomplete R12 unsupported-centre cohort")
    read = _source_reader(db, {})

    @lru_cache(None)
    def receipt(child, column):
        return _receipts(db, child, column, graphs, read)

    @lru_cache(None)
    def witness(m, t):
        a, b = graphs[m], graphs[t]
        if (name_graph_conflict(names[t], b[0]) or conflict(names[t], b[0], b[0])
                or name_graph_conflict(names[m], a[0]) or conflict(names[m], a[0], a[0])):
            return None
        if m in mids:
            return _terminal(names[m], a, b)
        proof = prove(names[m], a, b)
        if (not proof or proof["stereo"] or conflict(names[m], a[0], proof["projected"])
                or assess(names[m], a[0], b[0])[0] == "conflict"):
            return None
        return dict(proof, method="ionic")

    decisions, comparisons, methods, issues = Counter(), Counter(), Counter(), Counter()
    source_types, children = Counter(), set()
    with rdBase.BlockLogs():
        equations, targets = _index(db, graphs, parents)
        for m in sorted(mids):
            mol = _validated(graphs[m], False)
            sites, terminal = _sites(mol) if mol else ([], [])
            reason = ("invalid_drawing" if not mol else "metal_geometry" if "unsupported_double_bond" not in axes[m]
                      else "terminal_imine" if terminal and len(terminal) == len(sites) else "other_terminal")
            detail = dict(axes=axes[m], sites=sites)
            db.execute("INSERT INTO recovery_centre_site VALUES(?,?,?)", (m, reason, dump(detail)))
            issues[reason] += 1
        for parent, blockers in parents.items():
            others = {m: v for m, v in blockers.items() if m not in mids}
            trials, matches = [], []
            for child in targets.get(equations[parent][3], ()):
                if others:
                    decision, changed, proof = "other_blockers", {}, dict(others=others)
                else:
                    decision, changed, proof = _compare(parent, child, blockers, equations, graphs, witness, receipt)
                if decision == "registered":
                    matches.append(child)
                    paths = {s["evidence"]["method"] for s in proof["slots"] if s["mid"] in blockers}
                    methods["+".join(sorted(paths))] += 1
                    source_types["via_checked_alias" if all(x["bridges"] for x in proof["originals"]) else "native"] += 1
                    children.add(child)
                trials.append((parent, child, decision, dump(changed), dump(proof)))
                comparisons[decision] += 1
            outcome = ("registered" if matches else "other_blockers" if others else
                       "comparisons_rejected" if trials else "no_registered_skeleton")
            detail = dict(centres={m: axes[m] for m in blockers if m in mids}, others=others,
                          trials=len(trials), children=matches)
            db.execute("INSERT INTO recovery_centre VALUES(?,?,?)", (parent, outcome, dump(detail)))
            db.executemany("INSERT INTO recovery_centre_trial VALUES(?,?,?,?,?)", trials)
            decisions[outcome] += 1
    return dict(reviewed=len(parents), sites=dict(issues), parents=dict(decisions), trials=dict(comparisons),
                methods=dict(methods), sources=dict(source_types), distinct_children=len(children))
