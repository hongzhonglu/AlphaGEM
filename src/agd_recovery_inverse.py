"""Recheck full registered targets in nonblocked spaces, including large products."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json

from rdkit import rdBase

from .agd_ionic_columns import match
from .agd_ionic_sites import name_graph_conflict, prove
from .agd_position_rules import assess
from .agd_reconcile_stereo import _label
from .agd_replay_descriptors import conflict
from .agd_union_prepare import dump


def _check(mid, target, evidence, names, compounds, modes, options):
    original = compounds[mid][0]
    projection = evidence.get("projected", original)
    goal = compounds[target][0]
    if mid not in modes and evidence.get("stereo"):
        return "fixed_stereo", {}
    if options.get(mid) and projection not in options[mid]:
        return "outside_members", {}
    for m, graph in ((mid, projection), (target, goal)):
        issue = name_graph_conflict(names[m], graph) or conflict(names[m], compounds[m][0], graph)
        if issue:
            return issue, {}
    if original == projection:
        # Identical atoms still need consistent, non-conflicting geometric labels.
        if _label(names[mid], original, projection, (), ()) is None and mid in modes:
            return "unverified_fixed_label", {}
        return "", {}
    state, detail = assess(names[mid], original, projection)
    if state == "conflict":
        return "position_conflict", detail
    if state == "compatible":
        return "", detail
    if _label(names[mid], original, projection, (), ()) is None:
        return "unresolved_descriptor", detail
    return "", {}


def audit(db):
    db.execute("""CREATE TABLE recovery_inverse(parent TEXT,child TEXT,decision TEXT NOT NULL,
        substitutions TEXT NOT NULL,detail TEXT NOT NULL,PRIMARY KEY(parent,child),
        FOREIGN KEY(parent,child) REFERENCES ionic_trial(parent,target)) WITHOUT ROWID""")
    names, compounds = {}, {}
    for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound"):
        names[m], compounds[m] = n, (g, f, z)
    modes = dict(db.execute("SELECT mid,mode FROM variant_axis"))
    options = defaultdict(set)
    for m, g in db.execute("""SELECT mid,smiles FROM expansion_molecule WHERE status='verified_member'
            UNION SELECT mid,smiles FROM variant_witness UNION SELECT mid,graph FROM reconcile_member"""):
        options[m].add(g)

    @lru_cache(None)
    def proof(m, target):
        if m not in modes and compounds[m] == compounds[target]:
            return dict(identical=True)
        # Check atom alignment before a positional label. An unresolved label
        # still cannot pass when the relevant name is checked below.
        return prove("", compounds[m], compounds[target])

    def column(raw):
        return [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
    stats = defaultdict(Counter)
    with rdBase.BlockLogs():
        for parent, child, raw, target, mode in db.execute("""
                SELECT i.parent,i.target,a.terms,b.terms,s.mode FROM ionic_trial i
                JOIN annotation_equation a ON a.id=i.parent
                JOIN annotation_equation b ON b.id=i.target JOIN replay_space s USING(parent)
                WHERE i.decision='structure_or_sign' AND s.mode!='blocked'
                AND NOT EXISTS (SELECT 1 FROM replay_match t WHERE t.parent=i.parent AND t.child=i.target)
                ORDER BY i.parent,i.target"""):
            outcome, info = match(column(raw), column(target), compounds, proof)
            changes = {}
            if outcome == "verified_column":
                rejected, verified = {}, {}
                for slot in info["slots"]:
                    m, t = slot["mid"], slot["target"]
                    changes[m] = t
                    issue, detail = _check(m, t, slot["evidence"], names, compounds, modes, options)
                    if issue:
                        rejected[m] = issue
                    if detail:
                        verified[m] = detail
                info.update(positions=verified, issues=rejected)
                outcome = "unverified_positions" if rejected else "registered"
            db.execute("INSERT INTO recovery_inverse VALUES(?,?,?,?,?)",
                       (parent, child, outcome, dump(changes), dump(info)))
            stats[mode][outcome] += 1
    return {k: dict(v) for k, v in stats.items()}
