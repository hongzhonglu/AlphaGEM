"""Factor the indexed R11 address space under the R15 replay screens.

Counts refer to addresses, not distinct structures, reaction witnesses, EC
labels or flux permissions. No inference is made from an unscreened digit.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import json
from math import prod
from multiprocessing import Pool

from rdkit import rdBase

from .agd_position_columns import positions
from .agd_replay_forms import _LIMIT, _draw, _screen, check_form
from .agd_union_prepare import dump
from .agd_witness_retry import _labels


_SCHEMA = """CREATE TABLE domain_factor(
    parent TEXT PRIMARY KEY REFERENCES replay_space(parent),
    decision TEXT NOT NULL, detail TEXT NOT NULL CHECK(json_valid(detail))
    ) WITHOUT ROWID"""


def _scan(job):
    """Screen each distinct molecule/digit pair once, using both R15 names."""
    key, original, form, allowed = job
    mid, radix, common = key
    spec = tuple(form["spec"])
    axes = tuple(map(tuple, form["axes"]))
    choices = []
    with rdBase.BlockLogs():
        for digit in range(radix):
            graph = common[digit] if common else _draw(spec, axes, digit)
            reason = _screen(spec, graph, bool(form["records"].get(graph)))
            if allowed is not None and graph not in allowed:
                reason = "outside_published_members"
            if not reason:
                checks = positions({mid: original}, [(mid, None, None, graph)])
                if mid in checks and checks[mid][0] == "conflict":
                    reason = "position_conflict"
            choices.append((graph, reason))
    return key, choices


def _inputs(db, limit):
    labels = _labels(db)
    specs = {m: (labels.get(m, (n,))[0], f, z, g)
             for m, n, f, z, g in db.execute("SELECT * FROM annotation_compound")}
    forms = {m: json.loads(raw) for m, raw in db.execute("SELECT mid,detail FROM replay_form")}
    for m in forms.keys() & labels.keys():
        forms[m]["spec"][0] = labels[m][0]
    spaces = {}
    keys = set()
    for parent, size, raw in db.execute(
            "SELECT parent,size,detail FROM replay_space WHERE mode='indexed' ORDER BY parent"):
        d = json.loads(raw)
        if (d["blockers"] or d["size"] != size or int(size) <= _LIMIT
                or prod(n for _, n, _ in d["axes"]) != int(size)):
            raise ValueError("Invalid indexed space: " + parent)
        seen = set()
        for mids, n, common in d["axes"]:
            if (not mids or type(n) is not int or n < 1
                    or common and (len(common) != n or len(set(common)) != n)):
                raise ValueError("Invalid digit definition: " + parent)
            for m in mids:
                if (m in seen or forms[m]["reason"]
                        or not common and n != 1 << len(forms[m]["axes"])):
                    raise ValueError("Inconsistent replay form: " + m)
                seen.add(m)
                if n <= limit:
                    keys.add((m, n, tuple(common)))
        if seen != {m for m, _, _ in d["column"] if m in forms}:
            raise ValueError("Missing or unused variable: " + parent)
        check_form(d, specs, forms)
        spaces[parent] = d
    tasks = [(key, specs[key[0]], forms[key[0]], labels.get(key[0], (None, None))[1])
             for key in sorted(keys, key=lambda k: (-k[1], k))]
    return specs, labels, spaces, tasks


def _constraints(terms, specs, chosen, fixed):
    """Unary and within-axis portion of evaluate() and signature()."""
    result = {}
    for mid, site in terms:
        graph = chosen[mid]
        original = specs[mid][3]
        if original:
            key = ("old", original)
            if fixed.get(key, graph) != graph or result.setdefault(key, graph) != graph:
                return "inconsistent_repeat", {}
        key = ("site", graph, site)
        if key in result or key in fixed:
            return "collapsed_slots", {}
        result[key] = None
    return "", result


def _count(domains):
    """Multiply independent choices; join only on possible cross-axis constraints.

    Repeated original graphs require equality, while an occupied (graph, site)
    forbids a second occupation. Equivalent drawings keep their multiplicity.
    """
    keys = [{k for row in choices for k in row} for choices in domains]
    owners = Counter(key for axis in keys for key in axis)
    shared = {k for k, n in owners.items() if n > 1}
    if not shared:
        return prod(map(len, domains)), False
    counts = Counter({frozenset(): 1})
    for choices, active in zip(domains, keys):
        owners.subtract(active)
        group = Counter(frozenset((k, v) for k, v in row.items() if k in shared) for row in choices)
        following = Counter()
        for previous, paths in counts.items():
            existing = dict(previous)
            for current, multiplicity in group.items():
                if any(k in existing and (k[0] == "site" or existing[k] != v) for k, v in current):
                    continue
                retained = frozenset((k, v) for k, v in previous | current if owners[k])
                following[retained] += paths * multiplicity
        counts = following
    return sum(counts.values()), True


def _factor(desc, specs, labels, cache, limit=_LIMIT):
    """Partition addresses into passes, proven rejections and unscreened remainder."""
    column = desc["column"]
    terms = defaultdict(list)
    owner = {m: i for i, (mids, _, _) in enumerate(desc["axes"]) for m in mids}
    veto = {}
    amounts = [Fraction(q) for _, _, q in column]
    if 0 in amounts or {q > 0 for q in amounts} != {True, False}:
        veto["column"] = "invalid_signed_coefficients"
    # Two instances of the same original in one compartment must either
    # disagree with the repeat check or collide, even for an unscreened axis.
    seen = set()
    for m, k, _ in column:
        key = (specs[m][3] or ("missing", m), k)
        if key in seen:
            veto["column"] = "unavoidable_same_site_collision"
        seen.add(key)
        terms[owner.get(m)].append((m, k))

    fixed_graphs = {}
    for m, _ in terms[None]:
        g = fixed_graphs[m] = specs[m][3]
        if issue := _screen(specs[m], g, True):
            veto[m] = issue
        allowed = labels.get(m, (None, None))[1]
        if allowed is not None and g not in allowed:
            veto[m] = "outside_published_members"
    issue, fixed = _constraints(terms[None], specs, fixed_graphs, {})
    if issue:
        veto["column"] = issue

    domains, axes = [], []
    untested = 1
    for i, (mids, n, common) in enumerate(desc["axes"]):
        axis = dict(mids=mids, radix=str(n), passing_digits=None)
        axes.append(axis)
        if n > limit:
            axis["reason"] = "axis_limit"
            untested *= n
            continue
        data = {m: cache[m, n, tuple(common)] for m in mids}
        choices, digits, issues = [], [], Counter()
        for digit in range(n):
            issue = next((row[digit][1] for row in data.values() if row[digit][1]), "")
            if not issue:
                chosen = {m: row[digit][0] for m, row in data.items()}
                issue, constraints = _constraints(terms[i], specs, chosen, fixed)
            if issue:
                issues[issue] += 1
            else:
                digits.append(digit)
                choices.append(constraints)
        domains.append(choices)
        axis.update(passing_digits=digits, rejected_digits=dict(issues))

    viable, joined = _count(domains)
    total = int(desc["size"])
    remaining = 0 if veto else viable * untested
    if not remaining:
        decision = "fixed_veto" if veto else "empty_axis" if not all(domains) else "incompatible_axes"
    else:
        decision = "axis_limit" if untested > 1 else "exact"
    partial = decision == "axis_limit"
    return decision, dict(size=str(total), axes=axes, veto=veto, joined=joined,
                          passed=None if partial else str(remaining),
                          rejected=str(total - remaining), undetermined=str(remaining if partial else 0))


def audit(db, *, limit=_LIMIT):
    """Record a closed accounting of the indexed spaces in the new release only."""
    specs, labels, spaces, tasks = _inputs(db, limit)
    if len(tasks) < 8:
        cache = dict(map(_scan, tasks))
    else:
        with Pool(16) as pool:
            cache = dict(pool.imap_unordered(_scan, tasks, chunksize=1))
    db.execute(_SCHEMA)
    decisions, digits, totals, small = Counter(), Counter(), Counter(), Counter()
    for choices in cache.values():
        digits.update(reason or "passed" for _, reason in choices)
    with rdBase.BlockLogs():
        for parent, desc in spaces.items():
            state, detail = _factor(desc, specs, labels, cache, limit)
            db.execute("INSERT INTO domain_factor VALUES(?,?,?)", (parent, state, dump(detail)))
            decisions[state] += 1
            counts = {k: int(detail[k] or 0) for k in ("size", "passed", "rejected", "undetermined")}
            if counts["size"] != counts["passed"] + counts["rejected"] + counts["undetermined"]:
                raise ValueError("Unaccounted addresses: " + parent)
            totals.update(counts)
            if all(n <= limit for _, n, _ in desc["axes"]):
                small.update(counts)
                small["parents"] += 1
    return dict(reviewed=len(spaces), decisions=dict(decisions), axis_limit=limit,
                unique_molecule_axes=len(tasks), screened=sum(digits.values()),
                molecule_decisions=dict(digits), bounded=dict(small),
                addresses={k: str(v) for k, v in totals.items()})
