"""R27: resolve documented class scope, never infer observed n or an enzyme."""
from collections import Counter, defaultdict
import csv
import json
import re

from . import agd_direct_scope as direct
from . import agd_paired_scope as prior

_DIR = "outputs/agd-structural-series-20261221/clauses/"
_PIN = "4b9defd13e8c39a44500c951ffb795e4f5d41cc7ee0b236f4cc81680cfb87076"


def _resources(root, refs):
    files = json.loads(direct._check(root / _DIR / "manifest.json", _PIN).read_bytes())
    edges, activities = set(), defaultdict(list)
    for name, rec in files.items():
        if not re.fullmatch(r"chebi-\d+\.json|uniprot-[A-Z0-9]+\.tsv", name) or rec["status"] != 200:
            raise ValueError("Invalid series receipt: " + name)
        raw = direct._check(root / _DIR / name, rec["sha256"]).read_text()
        if name.endswith(".json"):
            for edge in json.loads(raw)["ontology_relations"]["outgoing_relations"]:
                if edge["relation_type"] == "is a" and name == f"chebi-{edge['init_id']}.json":
                    edges.add(("CHEBI:" + str(edge["init_id"]), "CHEBI:" + str(edge["final_id"])))
            continue
        row, = csv.DictReader(raw.splitlines(), delimiter="\t")
        ac = row["Entry"]
        if name != "uniprot-" + ac + ".tsv":
            raise ValueError("Changed accession: " + ac)
        for block in row["Catalytic activity"].split("CATALYTIC ACTIVITY: "):
            text = block.split("PhysiologicalDirection=")[0]
            match = re.match(r"Reaction=(.+?); Xref=Rhea:RHEA:(\d+),.*?; EC=([\d.]+);", text)
            pmids = sorted(set(re.findall(r"ECO:0000269\|PubMed:(\d+)", text)))
            if not match or not pmids or (match[2], ac) not in refs or match[3] != row["EC number"]:
                continue
            activities[match[2], match[3], match[1]].append(
                dict(accession=ac, pmids=pmids, function=row["Function [CC]"], sha256=rec["sha256"]))
    return edges, activities


def _notes(comment, equation):
    # A negation about an activator, coupling or a distinct cofactor is
    # not evidence against the exact named reactants. Unknowns stay vetoed.
    reviewed = []
    for block in map(str.strip, re.split(r"-!-|(?<=\.) (?=The enzyme )", comment)):
        if not direct._negative_scope(block):
            continue
        if re.fullmatch(r"It does not require \w+ for activation\.", block):
            basis = "activation_only"
        elif re.fullmatch(r"Does not accept menaquinone\.", block) and (
                "a ubiquinone" in equation and "a ubiquinol" in equation and "menaquin" not in equation):
            basis = "excluded_other_quinone"
        elif (re.fullmatch(r"The \w+ enzyme has no activity with [\w(),-]+benzoquinol \(cf\. EC [\d.]+\)\.", block)
              and "benzoquinone" in equation and "benzoquinol" not in equation):
            basis = "excluded_reduced_form"
        elif ("does not generate a proton motive force." in block and block.endswith("proton motive force.")
              and "proton motive force" not in equation and not direct._negative_scope(
                  block.split("does not generate")[0])):
            basis = "no_energy_coupling"
        else:
            return None
        reviewed.append(dict(block=block, basis=basis))
    return reviewed

def _cofactor(row, ec, main, resources, ctx):
    edges, activities = resources
    fixed = Counter(tuple(t) for t in row["terms"] if not t[0].startswith("POLYMER:"))
    flexible = [(m, k, q) for m, k, q in row["terms"] if m.startswith("POLYMER:")]
    if len(flexible) != 2:
        return
    for template in main[ec]:
        if template["equation"] not in ctx["clauses"].get(ec, ()):
            continue
        terms = Counter(tuple(t) for t in template["terms"])
        if not fixed <= terms:
            continue
        delta = list((terms - fixed).elements())
        pmids = set(template["pmids"]) & set(row["pmids"])
        if (len(delta) != 2 or not pmids or len({q for _, _, q in delta}) != 2
                or sorted(t[1:] for t in delta) != sorted(t[1:] for t in flexible)):
            continue
        pair = [(ctx["slots"][m]["cid"], t) for m, k, q in flexible for t, a, b in delta if (a, b) == (k, q)]
        base = dict(primary=template["id"], common_pmids=sorted(pmids), compared=pair)
        if len(pair) == 2 and set(pair) <= edges:
            return dict(base, basis="both_direct_children")
        # A fused naphthoquinone need not be a benzoquinone child. Only
        # accept an explicit published transfer to this named acceptor.
        if {t[0] for t in delta} != {"CHEBI:132124", "CHEBI:24646"}:
            continue
        label = next((ctx["slots"][m]["name"].removeprefix("a ") for m, k, q in flexible if q == "-1"), "")
        if not label.endswith("quinone") or "via the " + label + " pool" not in ctx["notes"].get(ec, ""):
            continue
        for act in activities[template["id"], ec, template["equation"]]:
            match = re.search(r"Electrons are transferred from ([\w-]+) to ([\w-]+) in ", act["function"])
            if (match and match[2] == label and match[1] in row["equation"].split(" = ")[0].split(" + ")
                    and pmids.intersection(act["pmids"])):
                return dict(base, basis="named_electron_acceptor", record=act)


def _classify(row, ec, main, ctx, resources, record):
    if reason := direct._eligibility("Rhea", row["id"], row, ec, ctx["definitions"], {}, {}):
        return reason
    notes = ctx["notes"].get(ec, "")
    record.update(notes=notes, observed_length_claimed=False, manifest_sha256=_PIN)
    interpretation = _notes(notes, row["equation"])
    if interpretation is None:
        return "negative_scope_note"
    record["negative_checks"] = interpretation
    if row["equation"] in ctx["clauses"].get(ec, ()):
        return "main_clause"
    activities = resources[1][row["id"], ec, row["equation"]]
    matched = [a for a in activities if set(a["pmids"]) & set(row["pmids"])]
    if matched:
        record.update(activities=matched, shared_studies=sorted(set(row["pmids"]).intersection(
            p for a in matched for p in a["pmids"])))
        return "reviewed_clause"
    if proof := _cofactor(row, ec, main, resources, ctx):
        record.update(cofactor=proof)
        return "verified_pair"
    return "no_exact_clause"


def assess(root, db, data):
    ctx = dict(prior.context(root), slots=data["slots"])
    resources = _resources(root, ctx["refs"])
    main = defaultdict(list)
    for raw, in db.execute("""SELECT packet FROM annotation_source WHERE source='Rhea'
            AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        row = json.loads(raw)
        for ec in row["ec"]:
            if (row["equation"] in ctx["clauses"].get(ec, ())
                    and not direct._eligibility("Rhea", row["id"], row, ec, ctx["definitions"], {}, {})):
                main[ec].append(row)
    sources = {}
    for item in data["decisions"]:
        code = item["accession"]
        raw, priority, profile, sha = db.execute("""SELECT packet,priority,profile,prompt_sha256
            FROM annotation_source WHERE source='Rhea' AND accession=?""", (code,)).fetchone()
        packet = json.loads(raw)
        if (packet["id"] != code or packet["equation"] != item["equation"] or packet["issue"]
                or packet["status"] != "Approved" or not (priority and profile and sha)
                or (packet["transport"] and item["instances"])):
            raise ValueError("Unverified original: " + code)
        item.update(scope={}, pmids=packet["pmids"], source_ec=packet["ec"],
                    routing=dict(priority=priority, profile=profile, prompt_sha256=sha))
        for ec in packet["ec"]:
            detail = {}
            detail["decision"] = (_classify(packet, ec, main, ctx, resources, detail)
                                  if item["instances"] else "no_complete_column")
            item["scope"][ec] = detail
        sources[code] = item
    return sources
