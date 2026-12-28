"""Historical target-specific activity supplements for offline audits, never inference."""
from collections import Counter, defaultdict
from contextlib import closing
import csv
from hashlib import sha256
from pathlib import Path
import sqlite3

from .agd_leaf import load_leaf_policy
from .ec_specificity import content_digest, file_digest
from .function_prescore import THRESHOLD

INDEX = Path("data_available/agd/AGD-v2.7-R36/activity.sqlite")
_DIGEST = "6f1557caac84704f9a3c3302fed3eefaff5d1c2e43cefa32dc9b8218fb59416b"


def verified_ec_aliases(db):
    """Translate only unambiguous, verified R36 labels for activity lookups."""
    return dict(db.execute("""SELECT ec,canonical_ec FROM ec_alias
                              WHERE reason IN ('current','transferred')
                                AND canonical_ec IS NOT NULL"""))


def _references(hits, allowed, exclude_self, *, aliases=None):
    refs = defaultdict(dict)
    with hits.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t", strict=True):
            ec = row["ec"] if aliases is None else aliases.get(row["ec"])
            key = row["gene_id"], ec
            if key not in allowed or float(row["score"]) <= 0.9:
                continue
            exact = row["identical"] == "1"
            same = row["same_accession"] == "1" or row["same_model_input"] == "1"
            if (same and not exact) or (exclude_self and (exact or same)):
                continue
            value = exact, float(row["score"])
            if refs[key].setdefault(row["reference_id"], value) != value:
                raise ValueError("Conflicting PLMSearch hits for the same reference and EC")
    return refs


def _select(con, passed, sequences, hits, exclude_self, *, aliases=None):
    allowed = {(p["gene_id"], p["ec"]) for p in passed if p["score"] >= THRESHOLD}
    refs = _references(hits, allowed, exclude_self, aliases=aliases)
    for (gene, ec), candidates in sorted(refs.items()):
        seq = sha256(sequences[gene].encode()).hexdigest()
        # Restrict to the closest reference(s), even if more distant proteins
        # happen to have better documented activities.
        best = max(candidates.values())
        for ref, rank in sorted(candidates.items()):
            if rank != best or (best[0] and gene in candidates and ref != gene):
                continue
            for rid, master, pmids, digest, basis, result in con.execute("""
                SELECT reaction_id,master,pmids,sequence_sha256,basis,result
                FROM activity WHERE lookup_ec=? AND accession=? ORDER BY master""", (ec, ref)):
                if (seq == digest) != best[0]:
                    raise ValueError("PLMSearch and activity sequence identities disagree")
                mode = "sequence_match" if best[0] else "reference_transfer"
                yield (gene, ec, rid, mode, ref, master, pmids, basis, result, best[1])


def supplement(db, path, index_sha256, reference, passed, sequences, directory, exclude_self):
    from .agd_activity_build import _ACTIVITY_SHA, _PROTEINS_SHA
    from .ec_reference import RELEASE

    if file_digest(reference.root / "protein_ec.tsv") != _PROTEINS_SHA:
        raise ValueError("Wrong activity index or EC protein reference")
    leaf = load_leaf_policy(db)
    meta = dict(schema="agd-activity-1", release=RELEASE, source=_ACTIVITY_SHA, proteins=_PROTEINS_SHA,
                index=index_sha256, leaf=leaf.metadata["mask_sha256"])
    table = directory / "activity_evidence.tsv"
    hits = directory / "plmsearch_ec_hits.tsv"
    additions, counts = defaultdict(dict), Counter()
    with closing(sqlite3.connect(path.resolve().as_uri()+"?mode=ro&immutable=1", uri=True)) as con:
        if (dict(con.execute("SELECT key,value FROM meta")) != meta or
                content_digest(con.execute("SELECT * FROM activity ORDER BY accession,master").fetchall()) != _DIGEST):
            raise ValueError("Activity index release mismatch")
        with table.open("x", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(("gene_id", "ec", "reaction_id", "mode", "reference_id", "rhea_master",
                             "pubmed", "lookup_basis", "result", "plm_score"))
            for row in _select(con, passed, sequences, hits, exclude_self,
                               aliases=verified_ec_aliases(db)):
                gene, ec, rid, mode, _, master, _, basis, result, _ = row
                if leaf.reason(rid, master):
                    raise ValueError("Unexpected generic activity")
                pair = additions[gene, ec]
                if rid not in pair:
                    pair[rid] = (rid, mode + ":" + basis, result)
                    counts[mode] += 1
                writer.writerow(row)
    return {k: sorted(v.values()) for k, v in additions.items()}, dict(
        index_sha256=file_digest(path), records_sha256=_DIGEST, evidence_sha256=file_digest(table), gene_ec_reactions=dict(counts))
