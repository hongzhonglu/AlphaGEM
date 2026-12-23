"""Regenerate the Rhea part of the R36 leaf policy from pinned sources."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

from src.agd_ec_evidence import _edges, _RDF_SHA
from src.agd_reaction_database import AGDReactionDatabase
from src.agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA, _audit_index, resolve_rhea
from src.ec_specificity import file_digest


def build(root, master):
    path = root / _AUDIT_FILE
    st = path.stat()
    ledger = _audit_index(path, (st.st_ino, st.st_size, st.st_ctime_ns))
    parents = {p["master_id"] for p, c, _ in _edges(root)
               if p["rhea_status"] == c["rhea_status"] == "Approved"
               and p["master_id"] != c["master_id"]}
    generic = set()
    for mid, record in ledger.items():
        if mid != record["master_id"] or record["rhea_status"] != "Approved":
            continue
        if any((t.get("accession") or "").startswith(("GENERIC:", "POLYMER:"))
               or re.search(r"R(?![a-z])", t.get("formula") or "")
               for t in record["participants"]):
            generic.add(mid)
    # A historical Rhea cross-reference alone cannot exclude an AGD equation.
    verified = defaultdict(set)
    with AGDReactionDatabase(master) as db:
        alias = dict(db.db.execute("SELECT old_id,equation_id FROM annotation_alias"))
        for code in sorted(parents | generic):
            row = resolve_rhea(db, code, resource_root=root)
            if row["status"] == "resolved" and row["equation_check"] == "verified":
                rid = row["reaction_id"]
                verified[alias.get(rid, rid)].add(code)
        for code, rid in db.db.execute("""SELECT accession,equation_id FROM annotation_source
                WHERE source='Rhea' AND decision IN ('exact','verified_form','new_closed')"""):
            if code in parents or code in generic:
                verified[alias.get(rid, rid)].add(code)
    return dict(master_sha256=file_digest(master), rdf_sha256=_RDF_SHA, audit_sha256=_AUDIT_SHA,
                parents=sorted(parents), generic=sorted(generic - parents),
                verified={rid: sorted(ids) for rid, ids in verified.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    master = args.resource_root / "data_available/agd/AGD-v2.7-R36/alphagem_master.sqlite"
    payload = build(args.resource_root, master)
    with args.out.open("x") as stream:
        json.dump(payload, stream, sort_keys=True, separators=(",", ":"))
        stream.write("\n")
    print({k: len(payload[k]) for k in ("parents", "generic", "verified")})
