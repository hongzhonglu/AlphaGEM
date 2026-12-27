"""Freeze exact R36 reference activities for evidence-based reaction decisions."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .agd_activity_build import _sources, _ACTIVITY_SHA
from .agd_ec_coverage import normalize_ec_reason
from .agd_ez_catalogue import _links
from .agd_leaf import load_leaf_policy
from .agd_reaction_database import AGDReactionDatabase
from .agd_source_resolution import _AUDIT_FILE, _audit_index, resolve_rhea
from .agd_union_interface import open_handoff_index
from .ec_refresh import _R36_SHA
from .ec_specificity import file_digest


R36 = Path("data_available/agd/AGD-v2.7-R36")
CATALOGUE = R36 / "specificity"
_FILES = ("activities.tsv", "kegg.tsv")


def _write(path, header, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(sorted(rows))


def _equations(root, db, catalogue, policy, masters):
    path = root / _AUDIT_FILE
    st = path.stat()
    ledger = _audit_index(path, (st.st_ino, st.st_size, st.st_ctime_ns))
    kegg, _ = _links(root, ledger)
    masters.update(next(iter(refs)) for refs in kegg.values() if len(refs) == 1)
    verified = defaultdict(set)
    for master, rid in db.execute("""SELECT accession,equation_id FROM agd.annotation_source
            WHERE source='Rhea' AND decision IN ('exact','verified_form','new_closed')"""):
        verified[master].add(policy.canonical(rid))
    mapping = {}
    for master in sorted(masters):
        row = ledger[master]
        if (row["rhea_status"] != "Approved" or not row["complete_structure"]
                or row["balance_state"] != "balanced" or row["source_transport"]
                or row["known_source_locations"] or row["source_parse_issues"] or row["chemistry_issues"]):
            continue
        match = resolve_rhea(catalogue, master, resource_root=root)
        ids = verified[master]
        if match["status"] != "resolved" or match["equation_check"] != "verified":
            continue
        ids.add(policy.canonical(match["reaction_id"]))
        if len(ids) == 1:
            rid, = ids
            if not policy.reason(rid, master):
                mapping[master] = rid

    direct = defaultdict(set)
    for code, rid in db.execute("""SELECT accession,reaction_id FROM agd.reaction_accession
            WHERE namespace='kegg'"""):
        direct[code].add(policy.canonical(rid))
    crosswalk = []
    for code, refs in kegg.items():
        if len(refs) == 1:
            master, = refs
            rid = mapping.get(master)
            if rid and (not direct[code] or direct[code] == {rid}):
                crosswalk.append((code, master, rid))
    return mapping, crosswalk


def build(root, cc, output):
    index = root / R36 / "ec.sqlite"
    if output.exists() or file_digest(index) != _R36_SHA:
        raise ValueError("Require frozen R36 and a fresh output directory")
    _, sequences, links = _sources(root, cc)
    with open_handoff_index(index) as db, AGDReactionDatabase(index.with_name("alphagem_master.sqlite")) as cat:
        leaf = load_leaf_policy(db)
        mapping, kegg = _equations(root, db, cat, leaf, {k[1] for k in links})
        records = []
        for (accession, master, ec, basis), pmids in links.items():
            rid = mapping.get(master)
            if not rid or not ec:
                continue
            current, reason = normalize_ec_reason(db, ec)
            if current and reason in ("current", "transferred") and not current.startswith("7."):
                records.append((accession, sequences[accession], current, rid, master,
                                ";".join(sorted(pmids)), basis))
    if not records or not kegg:
        raise ValueError("Empty reference catalogue")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "specificity"
        stage.mkdir()
        _write(stage / "activities.tsv", ("accession", "sequence_sha256", "ec", "reaction_id",
                                          "master", "pmids", "basis"), records)
        _write(stage / "kegg.tsv", ("kegg", "master", "reaction_id"), kegg)
        meta = dict(schema="reaction-evidence-v1", ec_sha256=_R36_SHA, source=_ACTIVITY_SHA,
                    leaf=leaf.metadata["mask_sha256"], records=len(records), kegg=len(kegg),
                    sha256={name: file_digest(stage / name) for name in _FILES})
        (stage / "manifest.json").write_text(json.dumps(meta, sort_keys=True, indent=2))
        stage.rename(output)
    return meta


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path("."))
    parser.add_argument("--activities", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path)
    args = parser.parse_args()
    print(json.dumps(build(args.resource_root, args.activities, args.output_dir or args.resource_root / CATALOGUE)))
