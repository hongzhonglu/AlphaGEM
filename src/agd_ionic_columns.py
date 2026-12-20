"""Match incomplete ionic/stereo drawings against whole registered R9 columns."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json

from rdkit import Chem, rdBase

from .agd_formula_join import balance
from .agd_union_prepare import dump


@lru_cache(maxsize=65536)
def _skeleton(graph):
    """Connectivity is a locator only. No truncated key is used as proof."""
    if not graph or "." in graph or "*" in graph:
        return None
    mol = Chem.MolFromSmiles(graph)
    if mol:
        key = Chem.MolToInchiKey(mol)
        return key[:14] if key else None


def coarse(terms, compounds):
    """Preserve multiplicities when different isomers share a coarse key."""
    groups = sorted({k for m, k, q in terms})
    entries = [(_skeleton(compounds[m][0]), k, q) for m, k, q in terms if compounds[m][0] != "[H+]"]
    if not entries or not all(s and q for s, _, q in entries) or len(groups) > 5:
        return None
    unit = min(abs(q) for _, _, q in entries)
    return len(groups), min(tuple(sorted((s, order.index(k), sign * q / unit) for s, k, q in entries))
                            for order in permutations(groups) for sign in (-1, 1))


def _split(terms, compounds):
    roles, slots, h = set(), [], Counter()
    for mid, k, q in terms:
        roles.add(k)
        if compounds[mid][0] == "[H+]":
            h[k] += q
        else:
            slots.append((mid, k, q))
    return sorted(roles), slots, h

def match(source, target, compounds, proof):
    """Require a signed bijection, one structure per solute and a local H+ ledger."""
    roles, left, h = _split(source, compounds)
    other, right, ions = _split(target, compounds)
    if not left or len(left) != len(right) or len(roles) != len(other):
        return "slot_count", {}
    factor = min(abs(q) for m, k, q in right) / min(abs(q) for m, k, q in left)
    failures, hits = Counter(), {}
    for order in permutations(other):
        sites = dict(zip(roles, order, strict=True))
        for ratio in (factor, -factor):
            used, assigned, local, atoms = set(), {}, Counter(), []
            for mid, role, q in left:
                graph = compounds[mid][0]
                choices = []
                for new, k, amount in right:
                    if (new, k) in used or sites[role] != k or amount != q * ratio:
                        continue
                    target_graph = compounds[new][0]
                    if _skeleton(graph) != _skeleton(target_graph) or assigned.get(graph, target_graph) != target_graph:
                        continue
                    record = proof(mid, new)
                    if record is not None:
                        choices.append((new, record))
                if len(choices) != 1:
                    failures["ambiguous_slot" if choices else "structure_or_sign"] += 1
                    break
                new, record = choices[0]
                assigned[graph] = compounds[new][0]
                local[role] -= q * (compounds[new][2] - compounds[mid][2])
                used.add((new, sites[role]))
                atoms.append(dict(mid=mid, target=new, role=role, coefficient=str(q), evidence=record))
            else:
                if any((h[k] + local[k]) * ratio != ions[sites[k]] for k in roles):
                    failures["proton_mismatch"] += 1
                elif len(roles) > 1 and any(local.values()):
                    failures["transport_coupling"] += 1
                else:
                    hits.setdefault(dump(assigned), dict(sites=sites, scale=str(ratio), slots=atoms,
                        protons={k: str(local[k]) for k in roles}))
    if len(hits) == 1:
        return "verified_column", next(iter(hits.values()))
    if hits:
        return "ambiguous_assignment", dict(choices=len(hits))
    return next(k for k in ("transport_coupling", "proton_mismatch", "ambiguous_slot", "structure_or_sign")
                if failures[k]), dict(rejected=dict(failures))

def inventory(db):
    options = defaultdict(set)
    for mid, g in db.execute("""SELECT mid,smiles FROM expansion_molecule WHERE status='verified_member'
            UNION SELECT mid,smiles FROM variant_witness UNION SELECT mid,graph FROM reconcile_member"""):
        options[mid].add(g)
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    records, compounds, names = {}, {}, {}
    for mid, name, g, f, z in db.execute("SELECT id,name,smiles,formula,charge FROM annotation_compound"):
        compounds[mid] = (g, f, z)
        names[mid] = name
    registered, unresolved = defaultdict(list), {}
    for rid, strict, raw, state, notes, profile, priority, receipt in db.execute("""
            SELECT e.id,e.strict_structure,e.terms,d.decision,d.detail,d.profile,d.priority,d.prompt_sha256
            FROM annotation_equation e LEFT JOIN reconcile_decision d ON d.equation_id=e.id
            WHERE e.strict_structure OR d.decision IN ('missing_member','no_joint_identity')
            ORDER BY e.id"""):
        terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
        if strict:
            key = coarse(terms, compounds)
            if key:
                registered[key].append((rid, terms))
            continue
        missing = json.loads(notes)["missing"]
        flags = {modes[m] for m in missing}
        if not receipt or balance([(*compounds[m][1:], q) for m, k, q in terms]):
            raise ValueError("Invalid prior R9 record: " + rid)
        records[rid] = dict(profile=profile, priority=priority, prompt=receipt, missing=missing,
                            blockers=sorted(flags - {"stereo", "unsupported_centres"}))
        unresolved[rid] = terms
    if len(records) != 11218:
        raise ValueError("Missing R9 structural gaps")
    return records, compounds, names, registered, unresolved, options, modes


def build(db):
    from .agd_ionic_sites import name_graph_conflict, prove

    db.executescript("""
        CREATE TABLE ionic_decision(parent TEXT PRIMARY KEY REFERENCES annotation_equation,
            decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
        CREATE TABLE ionic_trial(parent TEXT REFERENCES annotation_equation, target TEXT REFERENCES annotation_equation,
            decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(parent,target))
            WITHOUT ROWID;
    """)
    with rdBase.BlockLogs():
        records, compounds, names, registered, unresolved, options, modes = inventory(db)

        @lru_cache(None)
        def proof(mid, new):
            g, f, z = compounds[mid]
            if mid not in modes and compounds[mid] == compounds[new]:
                return dict(identical=True)
            result = prove(names[mid], compounds[mid], compounds[new])
            if not result or mid not in modes and result["stereo"]:
                return None
            if options.get(mid) and result["projected"] not in options[mid]:
                return None
            return result

        counts, results = Counter(), Counter()
        for rid, terms in unresolved.items():
            record = records[rid]
            targets = [] if record["blockers"] else registered.get(coarse(terms, compounds), ())
            decisions, hits = Counter(), []
            for target, slots in targets:
                conflicts = {m: why for m, k, q in terms + slots if m not in modes
                             if (why := name_graph_conflict(names[m], compounds[m][0]))}
                if conflicts:
                    status, detail = "name_graph_conflict", dict(conflicts=conflicts)
                else:
                    status, detail = match(terms, slots, compounds, proof)
                    if status == "verified_column":
                        for atom in detail["slots"]:
                            mid = atom["mid"]
                            issue = name_graph_conflict(names[mid], compounds[atom["target"]][0])
                            if issue:
                                conflicts[mid] = issue
                        if conflicts:
                            status, detail = "name_graph_conflict", dict(conflicts=conflicts)
                decisions[status] += 1
                results[status] += 1
                db.execute("INSERT INTO ionic_trial VALUES(?,?,?,?)", (rid, target, status, dump(detail)))
                if status == "verified_column":
                    hits.append(target)
                    change = {row["mid"]: row["target"] for row in detail["slots"]}
                    db.execute("INSERT INTO expansion_instance VALUES(?,?,?,?,?)",
                               (rid, target, "r10_registered_ionic", dump(change), dump(detail)))
            label = ("linked" if hits else "other_blocker" if record["blockers"] else
                     "column_not_verified" if targets else "no_registered_skeleton")
            counts[label] += 1
            record.update(results=dict(decisions), targets=hits)
            db.execute("INSERT INTO ionic_decision VALUES(?,?,?)", (rid, label, dump(record)))
        return dict(parents=dict(counts), comparisons=dict(results))
