"""EC retrieval scope for separately checked repeat instances, not assays."""
import csv
import json
import re

from . import agd_direct_scope as direct

_RESOURCES = {
    "outputs/agd-paired-instances-20261221/L8EYU3.txt":
        "d236123ddf3d06800bfc13f9179c8b7143877fe337cad446dfcb9a1f1e32918d",
}
# Only these explicitly named exclusions can be interpreted as cofactor-only.
# The excluded structures must not occur in either side of the original.
_COFAC = {"NAD(+)": "CHEBI:57540", "NADP(+)": "CHEBI:58349",
          "flavin adenine dinucleotide": "CHEBI:57692", "flavin mononucleotide": "CHEBI:58210"}


def _exclusions(notes, packet):
    removed = set()
    for block in notes.split("-!-"):
        if not direct._negative_scope(block):
            continue
        match = re.fullmatch(r"No activity with ([^.]+)\.", block.strip())
        if not match:
            return None
        names = set(re.split(", | and ", match[1]))
        if not names <= _COFAC.keys():
            return None
        removed.update(_COFAC[n] for n in names)
    if any(mid in removed for mid, _, _ in packet["terms"]):
        return None
    return sorted(removed)


def _activities(text):
    if not re.match(r"^ID\s+\S+\s+Reviewed;", text):
        raise ValueError("Expected reviewed catalytic evidence")
    accession = re.search(r"^AC\s+(\w+);", text, re.M)[1]
    for block in text.split("CC   -!- CATALYTIC ACTIVITY:")[1:]:
        body = " ".join(re.findall(r"^CC       (.*)", block.split("\nCC   -!-")[0], re.M))
        body = re.sub(r"\s+", " ", body).replace("- ", "-")
        reaction = re.search(r"Reaction=(.+?); Xref=", body)
        refs = re.findall(r"Rhea:RHEA:(\d+)\b", body)
        labels = re.findall(r"\bEC=([1-7](?:\.\d+){3});", body)
        source = re.findall(r"ECO:0000269\|PubMed:(\d+)", body)
        if reaction and len(refs) == len(labels) == 1 and source:
            yield dict(accession=accession, equation=reaction[1], rhea=refs[0], ec=labels[0], pmids=source)


def context(root):
    text = direct._read(root, direct._ENZYME, direct._PINS["enzyme.dat"]).decode()
    activities = [dict(a, sha256=pin) for path, pin in _RESOURCES.items()
                  for a in _activities(direct._read(root, path, pin).decode())]
    with direct._check(root / direct._SPROT, direct._SPROT_SHA).open() as stream:
        refs = {(row["MASTER_ID"], row["ID"]) for row in csv.DictReader(stream, delimiter="\t")
                if row["DIRECTION"] == "UN"}
    return dict(definitions=direct._definitions(text), clauses=direct._clauses(text),
                notes=dict(direct._notes(text)), activities=activities, refs=refs)


def _classify(ctx, packet, ec, proof):
    if reason := direct._eligibility("Rhea", packet["id"], packet, ec, ctx["definitions"], {}, {}):
        return reason
    notes = ctx["notes"].get(ec, "")
    proof["notes"] = notes
    excluded = _exclusions(notes, packet)
    if excluded is None:
        return "negative_scope_note"
    proof["excluded_cofactors"] = excluded
    if packet["equation"] in ctx["clauses"].get(ec, ()):
        return "main_clause"
    for act in ctx["activities"]:
        if (act["ec"] == ec and act["rhea"] == packet["id"] and act["equation"] == packet["equation"]
                and (act["rhea"], act["accession"]) in ctx["refs"]
                and set(act["pmids"]).intersection(packet["pmids"])):
            proof["reviewed_activity"] = act
            return "reviewed_clause"
    return "no_exact_clause"


def assess(db, ctx, source):
    code = source["accession"]
    raw, priority, profile, sha = db.execute("""SELECT packet,priority,profile,prompt_sha256
        FROM annotation_source WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
    packet = json.loads(raw)
    if (packet["id"] != code or packet["equation"] != source["equation"] or packet["status"] != "Approved"
            or packet["issue"] or packet["transport"] or not (priority and profile and sha)):
        raise ValueError("Missing reviewed source or routing: " + code)
    source.update(routing=dict(profile=profile, prompt_sha256=sha, priority=priority),
                  source_ec=packet["ec"], pmids=packet["pmids"], scope={})
    for ec in packet["ec"]:
        proof = {}
        proof["decision"] = _classify(ctx, packet, ec, proof)
        source["scope"][ec] = proof
    return source
