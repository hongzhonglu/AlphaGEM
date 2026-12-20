"""R16: identify false stereo axes, without choosing a new drawing.

A terminal =O, =S or =[N-] in these linear cumulenes has no distinguishable
pair at its end. This says nothing about a disubstituted allene or a bent
sulfine. Tetrahedral exceptions instead require an explicit automorphism of
the entire chiral graph fixing the centre and transposing exactly two arms.
Only identical, balanced, independently transcribed source columns pass.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from pathlib import Path

from rdkit import Chem, rdBase

from .agd_ez_index import _compound
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_ionic_sites import _resonant, _validated, name_graph_conflict
from .agd_position_rules import assess
from .agd_reconcile_inorganic import _original
from .agd_replay_descriptors import conflict
from .agd_replay_forms import evaluate
from .agd_rescue_equations import _MNX, _MOLS, _PINS, _column
from .agd_union_catalogue import _encode_key
from .agd_union_mnx import _mnx_record
from .agd_union_prepare import dump
from .agd_variant_sources import _equal
from .agd_witness_matches import _mnx_graph, _raw


_REASON = "invalid_or_incomplete_graph"
_TERMINALS = {
    "terminal_chalcogen": Chem.MolFromSmarts(
        "[#6]-[N;D2;H0;+0]=[C;D2;H0;+0]=[O,S;D1;H0;+0]"),
    "diazo": Chem.MolFromSmarts("[#6;+0]=[N+;D2;H0]=[N-;D1;H0]"),
    "azide": Chem.MolFromSmarts("[#6]-[N;+0;D2;H0]=[N+;D2;H0]=[N-;D1;H0]"),
}
_ALLENE = Chem.MolFromSmarts("[#6]=[#6]=[#6]")
_SULFINE = Chem.MolFromSmarts("[#6]=[#16]=[#8]")
_SCHEMA = (
    """CREATE TABLE domain_terminal_molecule(
        mid TEXT PRIMARY KEY REFERENCES annotation_compound,graph TEXT NOT NULL,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE domain_terminal(parent TEXT,ordinal INTEGER,child TEXT REFERENCES annotation_equation,
        decision TEXT NOT NULL,substitutions TEXT NOT NULL CHECK(json_valid(substitutions)),
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(parent,ordinal),
        FOREIGN KEY(parent,ordinal) REFERENCES replay_trial) WITHOUT ROWID""",
)


def _transpose(mol, idx):
    atom = mol.GetAtomWithIdx(idx)
    arms = [a.GetIdx() for a in atom.GetNeighbors()]
    if (atom.GetAtomicNum(), atom.GetFormalCharge(), len(arms), atom.GetTotalNumHs()) not in {
            (6, 0, 3, 1), (7, 1, 4, 0)}:
        return None
    # A rank tie alone is insufficient. A bounded search can only miss a
    # proof, never create one. All fixed stereocentres must map under it.
    for image in mol.GetSubstructMatches(mol, uniquify=False, useChirality=True, maxMatches=4096):
        if image[idx] != idx:
            continue
        moved = [a for a in arms if image[a] != a]
        if len(moved) == 2 and image[moved[0]] == moved[1] and image[moved[1]] == moved[0]:
            return dict(kind="identical_arms", center=idx, swapped=moved, image=list(image))


def _classify(graph, formula, charge):
    mol = _validated((graph, formula, charge), False)
    if not mol or Chem.MolToSmiles(mol) != graph:
        return "invalid_drawing_or_composition", []
    if mol.HasSubstructMatch(_ALLENE):
        return "allene_axis_not_excluded", []
    if mol.HasSubstructMatch(_SULFINE):
        return "sulfine_geometry_not_excluded", []
    terminal = {}
    for kind, pattern in _TERMINALS.items():
        for slot in mol.GetSubstructMatches(pattern):
            a, b, c = slot[-3:]
            terminal[mol.GetBondBetweenAtoms(a, b).GetIdx()] = dict(kind=kind, atoms=[a, b, c])
    proof = []
    for site in Chem.FindPotentialStereo(Chem.Mol(mol)):
        if site.specified == Chem.StereoSpecified.Specified:
            continue
        idx = site.centeredOn
        if site.type == Chem.StereoType.Bond_Double:
            if idx not in terminal:
                return "unresolved_double_bond", proof
            proof.append(terminal[idx])
        elif site.type == Chem.StereoType.Atom_Tetrahedral:
            if _resonant(mol, idx):
                continue
            if not (swap := _transpose(mol, idx)):
                return "unresolved_tetrahedral_site", proof
            proof.append(swap)
        else:
            return "unsupported_stereo_site", proof
    return ("verified" if proof else "no_exception"), proof


def _sources(root, db, parents, mids, specs):
    links = defaultdict(list)
    for pid, code in db.execute("SELECT prior_id,accession FROM annotation_origin WHERE source='MNX'"):
        if pid in parents:
            links[pid].append(code)
    refs = {}
    for mid in sorted(mids):
        raw, = db.execute("SELECT annotations FROM metabolite WHERE id=?", (mid,)).fetchone()
        name, f, z, graph = specs[mid]
        _, rep, _, checked, status, _, _ = _compound(mid, f, z, raw)
        record = json.loads(raw)["source_members"][rep]
        if checked != graph or status != "ok" or record["original_name"] != name:
            raise ValueError("Representative changed: " + mid)
        refs[mid] = record["cross_references"].get("metanetx.chemical", [])
    directory = Path(root) / "var/reaction-integration"
    equations = _raw(_check(directory / _MNX, _PINS[_MNX]), {c for v in links.values() for c in v})
    ids = {m for text, *_ in equations.values() for m, k, q in _column(text)}
    ids.update(code for codes in refs.values() for code in codes)
    molecules = _raw(_check(directory / _MOLS, _PINS[_MOLS]), ids)
    bank = {}
    for code, row in molecules.items():
        if code in {"MNXM01", "MNXM02", "MNXM03"} or not (graph := _mnx_graph(row)):
            continue
        n, preferred, f, z, _, inchi, key, smiles = row
        if not _validated((graph, f, int(z)), False):
            continue
        rec = dict(source="MNX", id=code, name=n, preferred=preferred, formula=f, charge=int(z),
                   inchikey=key, smiles=smiles)
        result = db.execute("SELECT packet FROM annotation_molecule WHERE source='MNX' AND accession=?",
                            (code,)).fetchone()
        if result and rec == json.loads(result[0]):
            bank[code] = (graph, f, int(z)), rec, inchi
    packets = {}
    for code, row in equations.items():
        result = db.execute("SELECT packet FROM annotation_source WHERE source='MNX' AND accession=?",
                            (code,)).fetchone()
        if result:
            packet = json.loads(result[0])
            if packet == _mnx_record(code, *row, set(packet["raw_refs"])):
                packets[code] = packet
    return refs, bank, links, packets


def _molecule(spec, refs, bank):
    name, f, z, graph = spec
    status, proof = _classify(graph, f, z)
    detail = dict(sites=proof, name=name, formula=f, charge=z, references=refs)
    if status != "verified":
        return status, detail
    if len(refs) != 1 or refs[0] not in bank:
        return "missing_unique_source", detail
    (source, ff, zz), record, inchi = bank[refs[0]]
    if source != graph or not _equal(f, z, ff, zz):
        return "different_source_graph", detail
    detail.update(source="MNX", accession=refs[0], packet=record, inchi=inchi)
    for title in {name, record["name"]}:
        if problem := name_graph_conflict(title, graph) or conflict(title, graph, graph):
            return problem, detail
        if assess(title, graph, graph)[0] == "conflict":
            return "positional_conflict", detail
    return "verified", detail


def _originals(key, part, codes, bank, packets, needed):
    originals, rejected = [], {}

    def read(source, code):
        return bank[code][0] if source == "MNX" and code in bank else None

    for code in sorted(codes):
        packet = packets.get(code)
        if not packet or packet["transport"] != (part == "transport"):
            rejected[code] = "unconfirmed_source_or_partition"
            continue
        why = _original(packet, key, read)
        if why != "exact_column":
            rejected[code] = why
            continue
        members = {m: bank[m][1] for m, _, _ in packet["terms"]}
        if not needed <= members.keys():
            rejected[code] = "different_molecule_accession"
            continue
        originals.append(dict(packet=packet, molecules=members))
    return originals, rejected


def _trial(parent, index, desc, old_issues, specs, forms, sites, row, sources, strict, seen):
    _, bank, links, packets = sources
    part, baseline, stored = row
    rendered, _, issues, _ = evaluate(desc, specs, forms, index)
    if issues != old_issues or sorted(t[:3] for t in rendered) != sorted(baseline):
        raise ValueError(f"Changed address: {parent}@{index}")
    draws = {(m, k): g for m, k, q, g in rendered}
    terms = [[m, k, q, draws[m, k]] for m, k, q in baseline]
    key = signature([(g, k, Fraction(q)) for m, k, q, g in terms])
    digest = _encode_key(key) if key else None
    codes = links[parent]
    detail = dict(source="MNX" if codes else None, accession=codes[0] if len(codes) == 1 else None,
                  terms=terms, stored_id_key=stored, chemical_key=digest, issues=issues)
    active = {mid for mid, problem in issues.items() if problem == _REASON}
    substitutions = {m: g for m, k, q, g in terms if m in active or specs[m][3] != g}
    rejected = {m: sites[m][0] for m in active if sites[m][0] != "verified"}
    detail["blocked"] = rejected
    if not active or active != issues.keys():
        decision = "other_unresolved_checks"
    elif rejected:
        decision = "unresolved_molecule"
    elif desc["edits"] or desc["coupling"] or any(specs[m][3] != g for m, k, q, g in terms):
        decision = "not_original_drawing"
    elif not key or balance([(*specs[m][1:3], Fraction(q)) for m, k, q, _ in terms]):
        decision = "unbalanced_or_collapsed"
    elif digest in seen:
        decision = "duplicate_address"
        detail["first_ordinal"] = seen[digest]
    else:
        seen[digest] = index
        needed = {sites[m][1]["accession"] for m in active}
        originals, reasons = _originals(key, part, codes, bank, packets, needed)
        detail.update(originals=originals, rejected_sources=reasons)
        if not originals:
            decision = "no_exact_original"
        else:
            detail["accession"] = originals[0]["packet"]["id"]
            decision = "registered" if digest in strict else "verified"
    child = strict[digest] if decision == "registered" else None
    return parent, index, child, decision, dump(substitutions), dump(detail)


def audit(root, db):
    """Record per-address results. Only revalidate a parent in its exact original form."""
    trials = defaultdict(dict)
    mids, parents = set(), set()
    for p, n, raw in db.execute("""SELECT parent,ordinal,issues FROM witness_trial t
            JOIN witness_outcome o ON t.parent=o.id
            WHERE o.structure='all_explicit_rejected' AND t.decision='rejected'"""):
        trial = json.loads(raw)
        trials[p][n] = trial
        if _REASON in trial.values():
            parents.add(p)
            mids.update(m for m, issue in trial.items() if issue == _REASON)
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    forms = {m: json.loads(raw) for m, raw in db.execute("SELECT * FROM replay_form")}
    strict = {key: rid for key, rid in db.execute("SELECT chemical_key,id FROM replay_equation WHERE strict_structure")}
    entries = []
    with rdBase.BlockLogs():
        sources = _sources(root, db, parents, mids, specs)
        refs, bank, _, _ = sources
        sites = {m: _molecule(specs[m], refs[m], bank) for m in sorted(mids)}
        for p in sorted(parents):
            desc = json.loads(db.execute("SELECT detail FROM replay_space WHERE parent=?", (p,)).fetchone()[0])
            part, raw, stored = db.execute("""SELECT partition,terms,chemical_key FROM annotation_equation
                WHERE id=? AND NOT strict_structure""", (p,)).fetchone()
            baseline = json.loads(raw)
            old = signature([("id:" + m, k, Fraction(q)) for m, k, q in baseline])
            if not old or _encode_key(old) != stored or len(trials[p]) != int(desc["size"]):
                raise ValueError("Incomplete original or replay: " + p)
            seen = {}
            for i in range(int(desc["size"])):
                entries.append(_trial(p, i, desc, trials[p][i], specs, forms, sites, (part, baseline, stored),
                                      sources, strict, seen))
    accepted = [r for r in entries if r[3] in {"verified", "registered"}]
    if (len({r[0] for r in accepted}) != len(accepted)
            or len({json.loads(r[5])["chemical_key"] for r in accepted}) != len(accepted)):
        raise ValueError("Nonunique verified column")
    for statement in _SCHEMA:
        db.execute(statement)
    db.executemany("INSERT INTO domain_terminal_molecule VALUES(?,?,?,?)",
                   ((m, specs[m][3], d, dump(info)) for m, (d, info) in sites.items()))
    db.executemany("INSERT INTO domain_terminal VALUES(?,?,?,?,?,?)", entries)
    return dict(parents=len(parents), addresses=len(entries), accepted=len(accepted),
                decisions=dict(Counter(r[3] for r in entries)),
                molecules=dict(Counter(v[0] for v in sites.values())),
                verified_mids=[m for m, v in sites.items() if v[0] == "verified"],
                snapshots={k: _PINS[k] for k in (_MNX, _MOLS)})
