"""Compact, addressable choices for all indexed reactions, with explicit unscreened bounds."""
from bisect import bisect_left
from collections import Counter
import json
from math import prod

from rdkit import rdBase

from .agd_domain_address import ordinal
from .agd_expand_witness import _strict, stereo_conflict
from .agd_finite_digits import read
from .agd_finite_inverse import _inputs, _skeleton
from .agd_union_prepare import dump
from .agd_witness_retry import _retry


def _select(axis, rank):
    """Unrank an allowed digit without iterating the full alphabet."""
    if "include" in axis:
        return axis["include"][rank]
    for excluded in axis["exclude"]:
        if rank < excluded:
            break
        rank += 1
    return rank


def address(screen, rank):
    if type(rank) is not int or not 0 <= rank < int(screen["retained"]):
        raise IndexError(rank)
    offset, step = 0, 1
    for axis in screen["axes"]:
        rank, i = divmod(rank, int(axis["count"]))
        offset += _select(axis, i) * step
        step *= int(axis["radix"])
    if rank or step != int(screen["size"]) or offset >= step:
        raise ValueError("Incomplete address")
    return offset


def rank_of(screen, index):
    """Return None for known exclusions; raw R11 addresses remain accessible."""
    if type(index) is not int or not 0 <= index < int(screen["size"]):
        raise IndexError(index)
    if not int(screen["retained"]):
        return None
    rank, weight = 0, 1
    for axis in screen["axes"]:
        index, digit = divmod(index, int(axis["radix"]))
        digits = axis.get("include", axis.get("exclude"))
        i = bisect_left(digits, digit)
        if (i < len(digits) and digits[i] == digit) != ("include" in axis):
            return None
        rank += weight * (i if "include" in axis else digit - i)
        weight *= int(axis["count"])
    return rank


def _binary(axis, n, bits):
    """Compress by the smaller side of a finite screened set."""
    k = bits.bit_count()
    if bits < 0 or bits.bit_length() > n:
        raise ValueError("Digit out of bounds")
    if k > n // 2:
        bits ^= (1 << n) - 1
    # Byte traversal avoids a quadratic scan of a million-bit integer.
    values = [8 * i + j for i, byte in enumerate(bits.to_bytes((bits.bit_length()+7)//8, "little"))
              if byte for j in range(8) if byte & (1 << j)]
    axis["include" if k <= n // 2 else "exclude"] = values
    axis["count"] = str(k)


def _collisions(desc, forms, specs, terms, mids):
    """An inverse hit excludes that digit only, not other possible automorphisms."""
    excluded = set()
    for m, role, _ in terms:
        if m not in mids:
            continue
        base = forms[m]["spec"][3]
        for other, other_role, _ in terms:
            if other in mids:
                if m != other and role == other_role:
                    raise ValueError("Grouped slots collide")
                continue
            old = specs[other][3]
            if specs[m][3] and specs[m][3] == old:
                raise ValueError("Unfactored repeated molecule")
            if role != other_role:
                continue
            target = forms[other]["spec"][3] if other in forms else old
            if _skeleton(base) != _skeleton(target):
                continue
            if other in forms or len(desc["axes"]) != 1:
                raise ValueError("Unfactored shared skeleton")
            witness = ordinal(desc, forms, {mid: target for mid in mids})
            if witness is None:
                raise ValueError("Unclassified site collision")
            excluded.add(witness)
    return sorted(excluded)


def _axis(prior, definition, inputs, desc, masks):
    _, specs, forms, _, _ = inputs
    mids, n, common = definition
    if mids != prior["mids"] or str(n) != prior["radix"]:
        raise ValueError("Changed digit")
    out = dict(mids=mids, radix=str(n), screened=True)
    if prior["passing_digits"] is not None:
        keep = prior["passing_digits"]
        if keep != sorted(set(keep)) or keep and not 0 <= keep[0] <= keep[-1] < n:
            raise ValueError("Invalid historical digit")
        out.update(include=keep, count=str(len(keep)), basis="prior_screen")
        return out
    if common or len({dump([forms[m]["spec"][3], forms[m]["axes"]]) for m in mids}) != 1:
        raise ValueError("Nonidentical shared digit")
    exclude = _collisions(desc, forms, specs, desc["column"], mids)
    if all(m in masks for m in mids):
        if exclude:
            raise ValueError("Screened digit needs joint comparison")
        bits = masks[mids[0]]
        for m in mids[1:]:
            bits &= masks[m]
        _binary(out, n, bits)
        out["basis"] = "complete_digit_replay"
        return out
    for m in mids:
        spec = tuple(forms[m]["spec"])
        # These are unconditional historical vetoes on any changed drawing.
        # A meso residue is not itself proof of a mixture or enzyme rejection.
        reason = stereo_conflict(spec[0], spec[3], spec[3])
        if reason in {"mixed_or_relative_stereochemistry", "labelled_isotope"}:
            if not _strict(spec[3], *spec[1:3]):
                out.update(include=[], count="0", basis="historical_label_veto", mid=m, reason=reason)
                return out
    out.update(exclude=exclude, basis="on_demand", count=str(n-len(exclude)), screened=False)
    return out

def _factor(parent, state, prior, inputs, masks, exact):
    labels, specs, forms, spaces, _ = inputs
    desc = spaces[parent]
    size = int(desc["size"])
    if prior["joined"] or prior["size"] != str(size):
        raise ValueError("Unsupported dependent or changed axis")
    axes = []
    if state in {"exact", "axis_limit"}:
        axes = [_axis(old, definition, inputs, desc, masks)
                for old, definition in zip(prior["axes"], desc["axes"], strict=True)]
    kept = prod(int(a["count"]) for a in axes) if axes else 0
    partial = kept and any(not a["screened"] for a in axes)
    screen = dict(size=str(size), retained=str(kept), axes=axes, prior=state)
    if size - kept < int(prior["rejected"]):
        raise ValueError("A prior rejection reappeared")
    # Replays are lower bounds only. Count a registered address once even
    # when it is a boundary witness or has several source attestations.
    checks = {}
    ranks = {0, kept // 3, kept - 1} if kept else set()
    for index in exact:
        rank = rank_of(screen, index)
        if rank is None:
            raise ValueError("Verified source address lost: " + parent)
        ranks.add(rank)
    for rank in sorted(ranks):
        index = address(screen, rank)
        if rank_of(screen, index) != rank:
            raise ValueError("Non-invertible ordinal")
        record, trial = _retry(desc, specs, forms, index, labels)
        if not record:
            raise ValueError(f"Boundary replay failed {parent}@{index}: {trial[2]}")
        checks[str(index)] = dict(rank=str(rank), decision=trial[0], assignment_id=record[0])
    passed = len(checks) if partial else kept
    screen.update(passed=str(passed), rejected=str(size-kept), undetermined=str(kept-passed),
                  replay=checks, exact_witnesses=list(map(str, sorted(exact))))
    return ("on_demand" if kept > passed else "exact" if kept else "excluded"), screen


def audit(db, path):
    inputs = _inputs(db)
    rows = list(db.execute("SELECT * FROM domain_factor ORDER BY parent"))
    if set(inputs[3]) != {p for p, _, _ in rows}:
        raise ValueError("Missing indexed parent")
    masks, issues, counts = read(inputs, [p for p, s, _ in rows if s == "axis_limit"], path)
    db.execute("""CREATE TABLE finite_digit(mid TEXT PRIMARY KEY REFERENCES replay_form,
        detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    db.execute("""CREATE TABLE finite_domain(parent TEXT PRIMARY KEY REFERENCES domain_factor,
        decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""")
    for m, stats in sorted(issues.items()):
        if sum(stats.values()) != 1 << len(inputs[2][m]["axes"]):
            raise ValueError("Incomplete digit: " + m)
        db.execute("INSERT INTO finite_digit VALUES(?,?)", (m, dump(stats)))
    states, totals, bounded, basis = Counter(), Counter(), Counter(), Counter()
    with rdBase.BlockLogs():
        for parent, state, raw in rows:
            exact = {int(i) for i, in db.execute(
                "SELECT ordinal FROM domain_address WHERE parent=? AND decision='exact'", (parent,))}
            result, data = _factor(parent, state, json.loads(raw), inputs, masks, exact)
            db.execute("INSERT INTO finite_domain VALUES(?,?,?)", (parent, result, dump(data)))
            states[result] += 1
            basis.update(a["basis"] for a in data["axes"])
            report = {k: int(data[k]) for k in ("size", "passed", "rejected", "undetermined")}
            if report["size"] != report["passed"] + report["rejected"] + report["undetermined"]:
                raise ValueError("Inconsistent domain: " + parent)
            totals.update(report)
            if result != "on_demand":
                bounded.update(report)
    return dict(screened_mids=len(masks), replays=dict(counts), screened=sum(counts.values()),
                decisions=dict(states), axes=dict(basis), addresses={k: str(v) for k, v in totals.items()},
                bounded={k: str(v) for k, v in bounded.items()})


def page(db, parent, start, limit):
    """Rank within non-excluded space. Unscreened entries always undergo full replay on read."""
    from .agd_replay_assignments import page as replay

    if type(start) is not int or type(limit) is not int or start < 0 or limit < 1:
        raise ValueError("Expected zero-based start and positive integer limit")
    row = None
    if db.execute("SELECT 1 FROM sqlite_master WHERE name='broad_domain'").fetchone():
        row = db.execute("SELECT decision,detail FROM broad_domain WHERE parent=?", (parent,)).fetchone()
    version = "R21" if row else "R18"
    if not row:
        row = db.execute("SELECT decision,detail FROM finite_domain WHERE parent=?", (parent,)).fetchone()
    if not row:
        raise KeyError(parent)
    state, raw = row
    screen = json.loads(raw)
    count = int(screen["retained"])
    items = []
    for rank in range(start, min(count, start+limit)):
        index = address(screen, rank)
        item, = replay(db, parent, index, 1)["items"]
        if item["ordinal"] != index or (state == "exact" and not item["assignment_id"]):
            raise ValueError("Replayed address conflicts with the factor ledger")
        items.append(dict(rank=rank, **item))
    return dict(parent=parent, review=version, screening=state, retained=str(count),
                start=start, items=items, next=start+limit if start+limit < count else None)
