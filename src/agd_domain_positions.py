"""Verify member positions on previously aligned columns without transferring EC evidence."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem import rdCIPLabeler

from .agd_domain_glycans import glycan, pair_check
from .agd_formula_join import balance, signature
from .agd_ionic_columns import match
from .agd_ionic_sites import prove
from .agd_position_rules import Unclear, check, code, cycle, find, letter, projection, unique
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump


def _glucan(mol):
    """A linear alpha-1,4-D-glucose oligomer; the reducing hemiacetal may be either anomer."""
    rings = mol.GetRingInfo().AtomRings()
    if (len(rings) < 2 or any(a.GetAtomicNum() not in (6, 8) or a.GetFormalCharge()
                             or a.GetIsotope() for a in mol.GetAtoms())
            or any(b.GetBondTypeAsDouble() != 1 for b in mol.GetBonds())
            or len(Chem.GetMolFrags(mol)) != 1):
        raise Unclear("not a neutral linear glucan")
    carbons, links, units = set(), [], []
    for ring in rings:
        if len(ring) != 6:
            raise Unclear("not a pyranose")
        oxygen = unique(i for i in ring if mol.GetAtomWithIdx(i).GetAtomicNum() == 8)
        start = ring.index(oxygen)
        step = unique(s for s in (-1, 1) if any(a.GetAtomicNum() == 8 and a.GetIdx() not in ring
                      for a in mol.GetAtomWithIdx(ring[(start + s) % 6]).GetNeighbors()))
        path = [ring[(start + k * step) % 6] for k in range(1, 6)]
        path.append(unique(a.GetIdx() for a in mol.GetAtomWithIdx(path[-1]).GetNeighbors()
                           if a.GetIdx() not in ring and a.GetAtomicNum() == 6))
        if carbons.intersection(path):
            raise Unclear("fused sugar rings")
        carbons.update(path)
        arms = {}
        for loc in (1, 2, 3, 4, 6):
            c = mol.GetAtomWithIdx(path[loc - 1])
            arm = unique(a for a in c.GetNeighbors() if a.GetAtomicNum() == 8 and a.GetIdx() != oxygen)
            arms[loc] = arm.GetIdx()
            if arm.GetDegree() == 2:
                if loc not in (1, 4):
                    raise Unclear("linkage outside 1,4")
                links.append((arm.GetIdx(), loc))
        anomer = letter(mol, path[0], [oxygen, path[1], arms[1]])
        units.append((anomer if mol.GetAtomWithIdx(arms[1]).GetDegree() == 2 else "*")
                     + projection(mol, path, range(2, 6)))
    if (len(carbons) != sum(a.GetAtomicNum() == 6 for a in mol.GetAtoms())
            or len({i for i, _ in links}) != len(rings) - 1
            or any(sorted(k for j, k in links if j == i) != [1, 4] for i, _ in links)):
        raise Unclear("missing or ambiguous glycosidic bridge")
    return check("alpha_1_4_D_glucan", sorted(["rrlrr"] * (len(units) - 1) + ["*rlrr"]), sorted(units))


def _positions(name, graph, original=None):
    mol = Chem.MolFromSmiles(graph)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        raise Unclear("need one intact molecule")
    text = name.casefold().replace("α", "alpha").replace("β", "beta")
    if text in {"d-ribitol 5-phosphate", "d-mannitol, 1-(dihydrogenphosphate)",
                "alpha-d-hexose 6-phosphate", "d-glucopyranose 1-phosphate"}:
        unique(a for a in mol.GetAtoms() if a.GetAtomicNum() == 15)
        find(mol, "[C]OP(=O)([O;D1])[O;D1]")
    if text == "1,4-alpha-d-glucan":
        return _glucan(mol)
    if text in {"d-ribitol 5-phosphate", "d-mannitol, 1-(dihydrogenphosphate)"}:
        n = 5 if text.startswith("d-ribitol") else 6
        path = find(mol, "PO[CH2]" + "[CH]([OH])" * (n - 2) + "[CH2][OH]")
        chain = [path[2], *path[3:-2:2], path[-2]]
        if n == 5:
            chain = chain[::-1]  # ribitol numbered from the free alcohol, mannitol from phosphate
        return check("alditol_phosphate", "rrr" if n == 5 else "llrr", projection(mol, chain, range(2, n)))
    if text == "2-keto-l-gluconate":
        a, _, _, b, _, c, _, d, _, e, _, f, _ = find(mol, "C(=O)([O;D1])C(=O)C(O)C(O)C(O)CO")
        return check("2_keto_L_gluconate_C3_5", "rll", projection(mol, [a, b, c, d, e, f], [3, 4, 5]))
    if text in {"alpha-d-hexose 6-phosphate", "d-glucopyranose 1-phosphate"}:
        arm, path, _ = cycle(mol)
        if text.startswith("alpha"):
            find(mol, "[OH][CH]1O[CH]([CH2]OP)[CH]([OH])[CH]([OH])[CH]1[OH]")
            return check("alpha_D_hexose_6P_C1_5", "rr", arm + projection(mol, path, [5]))
        find(mol, "PO[CH]1O[CH]([CH2][OH])[CH]([OH])[CH]([OH])[CH]1[OH]")
        return check("D_glucose_1P_C2_5", "rlrr", projection(mol, path, range(2, 6)))
    acid = re.fullmatch(r"\(([rs])\)-3-hydroxy(hexadecanoyl|octadecanoyl|tetradecanoyl)-coa", text)
    if acid and original:
        length = {"hexadecanoyl": 16, "octadecanoyl": 18, "tetradecanoyl": 14}[acid[2]]
        pattern = "SC(=O)[CH2][CH]([OH])" + "[CH2]" * (length - 4) + "[CH3]"
        old = Chem.MolFromSmiles(original)
        centre = find(old, pattern)[4]
        for site in Chem.FindPotentialStereo(old):
            if site.specified == Chem.StereoSpecified.Specified:
                continue
            if site.type != Chem.StereoType.Atom_Tetrahedral:
                raise Unclear("unresolved geometry")
            if site.centeredOn != centre and old.GetAtomWithIdx(site.centeredOn).GetAtomicNum() != 15:
                raise Unclear("unresolved carrier site")
        rdCIPLabeler.AssignCIPLabels(mol)
        return check("hydroxyacyl_C3", acid[1].upper(), code(mol.GetAtomWithIdx(find(mol, pattern)[4])))
    return glycan(name, graph, original)


def _assess(info, specs, sources, graphs, parent, child, targets, reader, axes):
    positions = {}
    for m, reason in info["issues"].items():
        if reason != "unresolved_descriptor":
            return "other_veto", dict(issues=info["issues"])
        try:
            positions[m] = _positions(specs[m][0], specs[targets[m]][3], specs[m][3])
        except Unclear as exc:
            return "unresolved_descriptor", dict(mid=m, reason=str(exc))
    evidence = dict(positions=positions)
    if not positions or not all(a["state"] == "compatible" for a in positions.values()):
        return "position_conflict", evidence
    if joint := pair_check(info, specs, targets):
        evidence["joint"] = joint
        if joint["state"] != "compatible":
            return "carrier_conflict", evidence
    verified = []
    entry, expected = child
    key = signature([(graphs[m][0], k, q) for m, k, q in entry])
    if not key or _encode_key(key) != expected or balance([(*graphs[m][1:], q) for m, k, q in entry]):
        raise ValueError("Invalid registered column")
    for source, code, packet in sources:
        if packet["source"] != source or packet["id"] != code:
            raise ValueError("Changed source identity")
        if _original(packet, key, reader) == "exact_column":
            verified.append([source, code])
    if not verified:
        return "no_exact_original", evidence

    @lru_cache(None)
    def proof(m, t):
        if m not in axes and graphs[m] == graphs[t]:
            return dict(identical=True)
        return prove("", graphs[m], graphs[t])

    state, replay = match(parent, entry, graphs, proof)
    if (state != "verified_column" or {s["mid"]: s["target"] for s in replay["slots"]} != targets
            or any(dump(replay[k]) != dump(info[k]) for k in ("protons", "sites", "scale", "slots"))):
        return "inconsistent_replay", dict(evidence, state=state)
    return "registered", dict(evidence, originals=verified, replay=replay)


def audit(db):
    """Recheck all unresolved R13 alignments without reopening earlier membership vetoes."""
    db.execute("""CREATE TABLE domain_position(parent TEXT,child TEXT,decision TEXT NOT NULL,
        substitutions TEXT NOT NULL,detail TEXT NOT NULL,PRIMARY KEY(parent,child),
        FOREIGN KEY(parent,child) REFERENCES recovery_inverse) WITHOUT ROWID""")
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM witness_compound")}
    graphs = {m: (g, f, z) for m, (n, f, z, g) in specs.items()}
    rows = list(db.execute("""SELECT r.parent,r.child,r.detail FROM recovery_inverse r
            JOIN witness_outcome b ON b.id=r.parent WHERE NOT b.children AND NOT b.strict_structure
            AND r.decision='unverified_positions' ORDER BY 1,2"""))
    children = {c for _, c, _ in rows}
    originals = defaultdict(list)
    for target, src, acc, raw in db.execute("""SELECT equation_id,source,accession,packet
            FROM annotation_source WHERE equation_id IS NOT NULL ORDER BY 1,2,3"""):
        if target in children:
            originals[target].append((src, acc, json.loads(raw)))
    reader = _source_reader(db, {})
    axes = {m for m, in db.execute("SELECT mid FROM variant_axis")}

    def terms(rid):
        raw, key = db.execute("SELECT terms,chemical_key FROM replay_equation WHERE id=?", (rid,)).fetchone()
        return [(m, k, Fraction(q)) for m, k, q in json.loads(raw)], key

    counts = Counter()
    with rdBase.BlockLogs():
        for parent, child, raw in rows:
            info = json.loads(raw)
            targets = {s["mid"]: s["target"] for s in info["slots"]}
            decision, data = _assess(info, specs, originals[child], graphs, terms(parent)[0],
                                     terms(child), targets, reader, axes)
            changes = {m: graphs[t][0] for m, t in targets.items() if graphs[m] != graphs[t]}
            db.execute("INSERT INTO domain_position VALUES(?,?,?,?,?)",
                       (parent, child, decision, dump(changes), dump(data)))
            counts[decision] += 1
    return dict(reviewed=len(rows), decisions=dict(counts))
