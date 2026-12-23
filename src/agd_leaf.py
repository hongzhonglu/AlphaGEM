"""One R36 specificity rule for NC650 reaction readouts and evaluation labels."""
from collections import defaultdict
import json
from pathlib import Path

from .agd_union_interface import open_handoff_index
from .ec_specificity import content_digest, file_digest


_SOURCE = Path(__file__).with_name("agd_leaf_rhea.json")
_SHA = "07c944743237b116d5f9c4b0d6b1e855bc62719613b67a453e803086d9c5de90"


class LeafPolicy:
    """Exclude all nonterminal nodes, even if no child passed this run's EC gate."""

    def __init__(self, db, source):
        self.alias = dict(db.execute("SELECT old_id,equation_id FROM agd.annotation_alias"))
        self.live = {rid for rid, in db.execute("SELECT id FROM agd.replay_equation")}
        self.parents = set(source["parents"])
        self.generic = set(source["generic"])
        self.reasons = defaultdict(set)
        edges = db.execute("""
            SELECT parent, child FROM agd.replay_active_instance
            UNION ALL SELECT parent_id, equation_id FROM agd.fatty_instance
            UNION ALL SELECT parent_id, child_id FROM agd.generic_instance g
                WHERE NOT EXISTS (SELECT 1 FROM agd.generic_retraction r
                    WHERE r.parent_id=g.parent_id AND r.child_id=g.child_id)
        """)
        for parent, child in edges:
            parent = self.canonical(parent)
            if parent in self.live and parent != self.canonical(child):
                self.reasons[parent].add("agd_parent")
        # A declared generic with no successful instantiation is not a specific leaf.
        for rid, in db.execute("""SELECT id FROM agd.reaction
                                  WHERE json_extract(annotations,'$.generic_parent')=1"""):
            rid = self.canonical(rid)
            if rid in self.live and rid not in self.reasons:
                self.reasons[rid].add("agd_generic")
        for rid, masters in source["verified"].items():
            for master in masters:
                if self.canonical(rid) in self.live:
                    self.reasons[self.canonical(rid)].add(self._source_reason(master))
        mask = {rid: sorted(labels) for rid, labels in self.reasons.items()}
        self.metadata = dict(agd_sha256=source["master_sha256"], hierarchy_sha256=_SHA,
                             mask_sha256=content_digest(mask),
                             equations=len(self.live), excluded_equations=len(self.reasons))

    def canonical(self, rid):
        return self.alias.get(rid, rid)

    def _source_reason(self, master):
        if master in self.parents:
            return "rhea_parent"
        if master in self.generic:
            return "rhea_generic"
        return ""

    def reason(self, rid, master=""):
        """Empty only for a mapped leaf. Master is the Rhea master, not a direction ID."""
        rid = self.canonical(rid)
        if rid and rid not in self.live:
            raise ValueError(f"Unknown R36 equation: {rid}")
        reasons = self.reasons.get(rid, set())
        source = self._source_reason(master)
        if source:
            reasons = reasons | {source}
        return ";".join(sorted(reasons)) or ("" if rid else "unmapped")


def load_leaf_policy(db):
    if file_digest(_SOURCE) != _SHA:
        raise ValueError("Wrong Rhea leaf metadata")
    source = json.loads(_SOURCE.read_bytes())
    if dict(db.execute("SELECT key,value FROM meta"))["agd_sha256"] != source["master_sha256"]:
        raise ValueError("Leaf hierarchy and AGD master disagree")
    return LeafPolicy(db, source)


def read_leaf_policy(index):
    with open_handoff_index(index) as db:
        return load_leaf_policy(db)
