"""Offline citation audit only. Within-EC rankings are not model or inference inputs."""
from collections import Counter, defaultdict
from math import isfinite

from .ec_refresh import _input_digest
from .ec_reference import RELEASE


_FIELDS = ("gene_id", "ec", "reaction_id", "rank", "top_ties", "basis", "best_plm",
           "n_reference_sequences", "best_references", "inherited", "egg", "diamond",
           "annotation_reason")


def rank_group(reactions, references, similarities):
    """One full reference sequence can support several leaves, but counts once per leaf.

    A screened-out PLM hit contributes no similarity. Use the number of distinct
    external references to resolve equal scores. Unreferenced leaves have no rank.
    """
    support = defaultdict(set)
    for seq, leaves in references.items():
        for rid in leaves:
            if rid in reactions:
                support[rid].add(seq)
    values = {}
    winners = {}
    for rid, refs in support.items():
        scores = {s: similarities.get(s, 0.0) for s in refs}
        if any(not isfinite(x) or not 0 <= x <= 1 for x in scores.values()):
            raise ValueError("Invalid PLMSearch similarity")
        best = max(scores.values())
        best = best if best > 0.9 else 0.0
        values[rid] = best, len(refs)
        winners[rid] = tuple(sorted(s for s, v in scores.items() if best and v == best))
    counts = Counter(values.values())
    ranks = {}
    position = 1
    for value in sorted(counts, reverse=True):
        ranks[value] = position
        position += counts[value]
    ties = counts[max(counts)] if counts else 0
    rows = {}
    for rid in reactions:
        if rid not in values:
            rows[rid] = (None, ties, "no_reference", 0.0, 0, ())
            continue
        best, n = values[rid]
        rows[rid] = (ranks[best, n], ties, "nearest_plm" if best else "frequency_only",
                     best, n, winners[rid])
    return rows


def external_references(catalogue, blocked_ids, blocked_inputs, excluded_pmids=()):
    """Use explicit EC clauses only. Block all aliases of excluded sequences."""
    refs = defaultdict(lambda: defaultdict(set))
    forbidden = set(excluded_pmids)
    for seq, rows in catalogue.by_sequence.items():
        if (catalogue.prefix[seq] in blocked_inputs
                or not blocked_ids.isdisjoint(catalogue.accessions[seq])
                or any(forbidden.intersection(r["pmids"].split(";")) for r in rows)):
            continue
        for item in rows:
            ec, rid = item["ec"], item["reaction_id"]
            if (item["basis"] == "activity_ec"
                    and catalogue.pairs.get((ec, rid)) == (False, "open", "retrieved")):
                refs[ec][seq].add(rid)
    return refs


def rank_scope(catalogue, targets, plm_rows, traces, fields, *, references=None):
    """Return ranked evidence for all prepared EC paths, including unsupported leaves."""
    eligible = external_references(catalogue, set(targets),
                                   {_input_digest(s) for s in targets.values()})
    if references is None:
        references = eligible
    else:
        # A replay may exclude additional archives or publications. Its cache
        # must never reintroduce submitted proteins or unverified activities.
        for ec, refs in references.items():
            allowed = eligible.get(ec, {})
            for seq, leaves in refs.items():
                if seq not in allowed or not allowed[seq].issuperset(leaves):
                    raise ValueError("Ineligible cached external reference or reaction")
    groups = defaultdict(dict)
    for trace in traces:
        item = dict(zip(fields, trace, strict=True))
        key = item["gene_id"], item["ec"]
        rid = item["reaction_id"]
        if key[0] not in targets or rid in groups[key]:
            raise ValueError("Unbound gene or repeated reaction path")
        groups[key][rid] = item

    scores = defaultdict(dict)
    for hit in plm_rows:
        # PLMSearch emits the Swiss-Prot EC; the activity catalogue and prescore
        # use R36 canonical ECs. Never match by a shared prefix or by protein alone.
        g, ec = hit["gene_id"], catalogue.ec_alias.get(hit["ec"])
        score = float(hit["score"])
        if hit["release"] != RELEASE or not 0.9 < score <= 1:
            raise ValueError("Unexpected PLMSearch release or similarity")
        if (g, ec) not in groups:
            continue
        for item in catalogue.by_id.get(hit["reference_id"], ()):
            seq = item["sequence_sha256"]
            if item["ec"] != ec or seq not in references.get(ec, {}):
                continue
            if scores[g, ec].setdefault(seq, score) != score:
                raise ValueError("Conflicting similarities for the same reference sequence")

    for (gene, ec), paths in sorted(groups.items()):
        result = rank_group(paths, references.get(ec, {}), scores.get((gene, ec), {}))
        for rid in sorted(paths, key=lambda r: (result[r][0] or len(paths) + 1, r)):
            rank, ties, basis, best, count, refs = result[rid]
            row = paths[rid]
            yield (gene, ec, rid, rank, ties, basis, best, count, ";".join(refs),
                   row["inherited"], row["egg"], row["diamond"], row["reason"])
