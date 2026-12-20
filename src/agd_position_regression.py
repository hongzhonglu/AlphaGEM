"""R12 retrieval replay on frozen calls. Broad membership is not EZ readiness."""
from collections import defaultdict
from contextlib import closing
from pathlib import Path
import sqlite3

from .agd_replay_regression import _compare_scope, _expected, _publish
from .agd_union_regression import _MODES


_R11 = "2884ed405e85d33632f3b8ae69ce90034cdfaf1e02631af669b78b8b7cf98dfd"


def _scopes(master, strict):
    """Cross-check strict retrieval, keeping historical and transport-inclusive scopes distinct."""
    scopes = {key: defaultdict(set) for key in ("strict", "metabolic", "broad", "effective")}
    partitions = {}
    with closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db:
        for ec, eq, part, ready, conflict, unverified in db.execute("""
                SELECT ec,equation_id,partition,ez_ready,scope_conflict,unverified_only
                FROM annotation_lookup"""):
            if (not ec or not eq or part not in {"metabolic", "transport"}
                    or partitions.setdefault(eq, part) != part or eq in scopes["broad"][ec]
                    or any(v not in (0, 1) for v in (ready, conflict, unverified))):
                raise ValueError("Invalid or duplicate annotation pair: " + repr((ec, eq)))
            scopes["broad"][ec].add(eq)
            if part == "metabolic":
                scopes["metabolic"][ec].add(eq)
            if not conflict and not unverified:
                scopes["effective"][ec].add(eq)
                if part == "metabolic" and ready:
                    scopes["strict"][ec].add(eq)
    if scopes["strict"] != strict:
        raise ValueError("Strict EC lookup differs from master")
    return scopes


def _inclusive_counts(archives, cases, index):
    # R5 comparisons exclude transport. Count independently of the EC support
    # maps used by _compare_scope, deduplicating within each archive only.
    pairs = sum(len({(gene, eq) for gene, ec in calls for eq in index.get(ec, ())})
                for _, calls in archives)
    return dict(archives=pairs, **{
        mode: sum(len(index.get(row["target_ec"], ())) for row in cases if row[mode + "_passed"] == "True")
        for mode in _MODES
    })


def _compare_all(stage, archives, cases, before, after, prior, current, previous="r11", version="r12"):
    result = {}
    for name in ("strict", "metabolic", "broad", "effective"):
        old, new = before[name], after[name]
        if name in {"strict", "metabolic"}:
            suffix = "_ez" if name == "strict" else ""
            a, b = _expected(prior, previous + suffix), _expected(current, version + suffix)
        else:
            a, b = (_inclusive_counts(archives, cases, idx) for idx in (old, new))
        prefix = previous if name == "strict" else previous + "_" + name
        key = "delta" if name == "strict" else name + "_delta"
        result[key] = _compare_scope(stage, prefix, archives, cases, old, new, a, b)
    return result


def regression(root, base, master, folder, *, pin=_R11, previous="r11", version="r12"):
    """Retain the R5 metabolic tables and compare R11/R12 pair sets in four scopes."""
    def compare(stage, archives, cases, old, new, prior, current):
        before = _scopes(Path(base).resolve() / "alphagem_master.sqlite", old)
        after = _scopes(Path(master).resolve(), new)
        return _compare_all(stage, archives, cases, before, after, prior, current, previous, version)

    return _publish(root, base, master, folder, pin, version, compare)
