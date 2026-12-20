"""Replay the R10 gap cohort. Model routing only sets evidence order."""
from collections import Counter
from .agd_union_prepare import digest
from .agd_union_route import route

_R10 = "outputs/agd-ion-stereo-20261220/AGD-v2.7-R10"
_PIN = "fcb6fb9f3cb5860f822bf8f7abe8ae257eef7f449d4af6c095e6eceb402153d6"


def priorities(root, work, db):
    profiles = {}
    for rid, status, kind, part, ec, mode, blocks in db.execute("""
            SELECT i.id, d.decision, i.kind, i.partition, i.verified_scope_ec, s.mode,
                   json_extract(d.detail,'$.blockers')
            FROM ionic_decision d JOIN variant_space s USING(parent)
            JOIN annotation_inventory i ON i.id=d.parent ORDER BY i.id"""):
        profiles[rid] = ", ".join(["R10 " + kind, status, mode, part,
                                   "EC" if ec else "unlabelled", blocks])
    if len(profiles) != 11218:
        raise ValueError("Incomplete R10 replay cohort")
    folder, routes, report = route(root, work / "qwen",
                                   dict(release=_PIN, inventory=digest(profiles)), Counter(profiles.values()))
    return folder, {rid: (profile, *routes[profile][:2]) for rid, profile in profiles.items()}, report
