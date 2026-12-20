"""R18. Recheck named and tractable binary axes independently of the EC inventory."""
from collections import Counter, defaultdict
import json
from multiprocessing import Pool
import re

from rdkit import rdBase

from .agd_finite_inverse import _inputs
from .agd_position_columns import positions
from .agd_replay_forms import _draw, _screen
from .agd_union_prepare import dump


def _jobs(inputs, factors):
    labels, specs, forms, spaces, _ = inputs
    work = defaultdict(set)
    for parent in factors:
        for mids, n, common in spaces[parent]["axes"]:
            if n <= 4096:
                continue
            for m in mids:
                name = specs[m][0]
                tagged = re.search(r"cis|trans|(?:^|[(,\s-])(?:\d+['′]?)?[ez](?=[,)-])|"
                                   r"sn-glycero|(?:\(|,)\s*(?:\d+[′']?)?[rs](?=[,)])", name, re.I)
                if n <= 16384 or tagged and n <= 1048576:
                    if common or labels.get(m, (None, None))[1] is not None:
                        raise ValueError("Unexpected constrained large digit: " + m)
                    work[dump([specs[m], forms[m], n])].add(m)
    for desc, mids in sorted(work.items(), key=lambda item: (-json.loads(item[0])[2], item[0])):
        original, form, n = json.loads(desc)
        for start in range(0, n, 512):
            yield sorted(mids), original, form, start, min(n, start + 512)


def _chunk(args):
    mids, original, form, start, end = args
    spec = tuple(form["spec"])
    axes = tuple(map(tuple, form["axes"]))
    issues, bits = Counter(), 0
    mid = mids[0]
    with rdBase.BlockLogs():
        for digit in range(start, end):
            graph = _draw(spec, axes, digit)
            reason = _screen(spec, graph, bool(form["records"].get(graph)))
            if not reason:
                chk = positions({mid: tuple(original)}, [(mid, None, None, graph)])
                if mid in chk and chk[mid][0] == "conflict":
                    reason = "position_conflict"
            if not reason:
                bits |= 1 << (digit - start)
            issues[reason or "passed"] += 1
    return dict(mids=mids, start=start, end=end, counts=dict(issues), mask=hex(bits))


def scan(db, output, workers=24):
    """Write ordered chunks. Each bit represents one complete molecular replay, never a pair."""
    inputs = _inputs(db)
    parents = [p for p, in db.execute("SELECT parent FROM domain_factor WHERE decision='axis_limit'")]
    jobs = list(_jobs(inputs, parents))
    print("Molecular replays:", sum(j[-1] - j[-2] for j in jobs), flush=True)
    with output.open("x") as dest, Pool(workers, maxtasksperchild=12) as pool:
        for i, result in enumerate(pool.imap(_chunk, jobs, chunksize=1), 1):
            dest.write(dump(result) + "\n")
            if not i % 100:
                dest.flush()
                print(i, "/", len(jobs), flush=True)

def read(inputs, parents, path):
    """Reject partial, overlapping or mismatched jobs, including silently truncated high bits."""
    masks, counts, decisions = defaultdict(int), Counter(), defaultdict(Counter)
    with path.open() as src:
        for job, line in zip(_jobs(inputs, parents), src, strict=True):
            mids, _, _, start, end = job
            item = json.loads(line)
            bits = int(item["mask"], 16)
            tally = item["counts"]
            if ((item["mids"], item["start"], item["end"]) != (mids, start, end)
                    or not 0 <= bits < 1 << (end - start)
                    or any(type(v) is not int or v <= 0 for v in tally.values())
                    or bits.bit_count() != tally.get("passed", 0) or sum(tally.values()) != end - start):
                raise ValueError("Inconsistent molecule replay: " + mids[0])
            for mid in mids:
                masks[mid] |= bits << start
                decisions[mid].update(tally)
            counts.update(tally)
    return masks, decisions, counts
