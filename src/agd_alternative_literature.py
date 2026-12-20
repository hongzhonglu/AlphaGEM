"""Recheck curated MEDLINE assertions against chemical columns, never target genes.

The frozen table selects quotations. It cannot grant evidence by itself.
Only explicit positive sentence roles and separately replayed whole molecules
are checked. The archived sources contain abstracts, not article full text.
"""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from . import agd_alternative_sabio as sabio
from .agd_ec_coverage import _definitions, _resolve
from .agd_formula_trace import _check


_DIR = "outputs/agd-global-forms-20261221/literature/"
_PINS = {
    _DIR + "manifest.json": "2a8bde9700e8d81ac7b0d204ebc5c7c96a6b7c90a209e367a1af9e5901d21c27",
    _DIR + "evidence.json": "8fe0fd52d18baef122274c24b938902f331df073deb7b08fca16948acb752d5e",
}
_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
_ABSTRACT = "/resultList/result/0/abstractText"
_INDEX = "unicode_codepoint_0_based_end_exclusive"
_NEGATIVE = re.compile(
    r"\b(?:no|not|neither|nor|without|except|unlike|absent|lack\w*|fail\w*|"
    r"negat\w*|inactiv\w*|inhibit\w*|suppress\w*|block\w*|prevent\w*|"
    r"uncertain|unlikely|cannot|could|might|may|hypothes\w*|putative|"
    r"speculat\w*|instead|rather|only|but|non[- ]substrate)\b|n't\b", re.I)


def _article(root, row, files):
    pmid = row["pmid"]
    name = "pmid-" + pmid + ".json"
    if not re.fullmatch("[1-9][0-9]*", pmid) or name != row["source_file"]:
        raise ValueError("Invalid literature accession")
    receipt = files[name]
    query = f"EXT_ID:{pmid} AND SRC:MED"
    url = _URL + f"query=EXT_ID%3A{pmid}+AND+SRC%3AMED&format=json&resultType=core&pageSize=1"
    if (receipt["url"] != url or receipt["final"] != url or receipt["status"] != 200
            or not receipt["utc"] or not receipt["date"] or receipt["sha256"] != row["source_sha256"]
            or receipt["content_type"].split(";")[0] != "application/json"):
        raise ValueError("Invalid Europe PMC receipt: " + pmid)
    raw = json.loads(_check(root / _DIR / name, receipt["sha256"]).read_bytes())
    article, = raw["resultList"]["result"]
    expected = dict(id=pmid, pmid=pmid, pmcid=row["pmcid"], source="MED", doi=row["doi"],
                    title=row["title"], pubYear=row["year"], pageInfo=row["pages"])
    if (raw["hitCount"] != 1 or raw["request"]["queryString"] != query
            or any(article.get(k) != v for k, v in expected.items())
            or row["pubmed_url"] != f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"):
        raise ValueError("Changed publication identity: " + pmid)
    return article


def _span(text, loc, claim, *, sentence=False):
    a, b = loc["start"], loc["end"]
    if (type(a) is not int or type(b) is not int or not 0 <= a < b <= len(text)
            or loc["indexing"] != _INDEX or loc["path"] != _ABSTRACT or text[a:b] != claim
            or sha256(claim.encode()).hexdigest() != loc["sha256"]):
        return False
    if sentence:
        # Never trim 'did not', a preceding qualifier, or a trailing exception.
        return ((a == 0 or text[:a].rstrip().endswith((".", "!", "?")))
                and claim.endswith(".") and (b == len(text) or text[b].isspace())
                and not _NEGATIVE.search(claim))
    return True


def _ec(row, article, title):
    ec, proof, anchor = row["ec"], row["ec_evidence"], row["location"]
    if proof["basis"] == "EC_explicit_in_quoted_sentence":
        return (proof["value"] == "EC " + ec
                and anchor["start"] <= proof["start"] < proof["end"] <= anchor["end"]
                and _span(article["abstractText"], proof, proof["value"])
                and row["catalyst_in_abstract"].casefold().endswith(title.casefold()))
    if proof["basis"] == "MEDLINE_assigned_enzyme_index":
        items = article["chemicalList"]["chemical"]
        enzymes = [(i, v) for i, v in enumerate(items) if v["registryNumber"].startswith("EC ")]
        if len(enzymes) != 1:
            return False
        i, item = enzymes[0]
        return (proof["path"] == f"/resultList/result/0/chemicalList/chemical/{i}"
                and proof["value"] == item and item["registryNumber"] == "EC " + ec
                and item["name"].casefold() == title.casefold()
                and title.casefold() in row["context_quote"].casefold())
    return False


def _roles(row, article, entry):
    """Two supported assertion grammars. Unknown constructions fail closed."""
    claim, context = row["quote"], row["context_quote"]
    if (row["statement_polarity"] != "positive" or _NEGATIVE.search(claim)
            or _NEGATIVE.search(context)):
        return None
    catalyst = re.escape(row["catalyst_in_abstract"])
    name = row["published_reactant"]
    product = row["published_product"]
    if row["transformation"] == "quaternary_ammonium_N_glucuronidation":
        # Bind the name inside an affirmative substrate list, never an inhibitor list.
        hit = re.fullmatch(r"(?:However, )?(?:expressed )?" + catalyst
            + r"(?: protein)? (?:exhibited|showed) glucuronidation activity toward "
              r"tertiary amine substrates, such as (?P<items>[^.;:]+), which form "
              r"(?P<product>quaternary ammonium-linked glucuronides)\.", claim, re.I)
        if (not hit or hit["product"] != product or product not in context
                or "catalyzed by UDP-glucuronosyltransferase" not in context
                or name.casefold() != entry["name"].casefold()):
            return None
        items = re.split(r", (?:and )?| and ", hit["items"])
        if items.count(name) != 1 or any(not re.fullmatch(r"[\w-]+", s) for s in items):
            return None
        return dict(action="N_glucuronidation", named_substrates=items, product_class=product)
    if row["transformation"] == "azidothymidine_5_prime_monophosphorylation":
        if (not re.fullmatch(catalyst + r" \(EC " + re.escape(row["ec"])
                + r"\) (?:was responsible for|catalyzed) phosphorylation of "
                + re.escape(name) + r" to its monophosphate\.", claim)
                or product != "its monophosphate"
                or not context.casefold().startswith(name.casefold() + " anabolism to the 5'-mono-")):
            return None
        # Require a direct definition in the same article, not a shared PMID or acronym.
        primary = {item["name"].casefold() for item in article["chemicalList"]["chemical"]}
        definitions = [s for s in entry["synonyms"] if s.casefold() in article["title"].casefold()
                       and re.search(re.escape(s) + r" \([^()]*, " + re.escape(name) + r"\)",
                                     article["abstractText"], re.I)]
        if entry["name"].casefold() not in primary or len(definitions) != 1:
            return None
        return dict(action="5_prime_monophosphorylation", defined_name=definitions[0],
                    indexed_name=entry["name"], product_class=product)
    return None


def _chemistry(row, db, saved, files, read, refs):
    """Replay all four original drawings plus the target's proton bookkeeping."""
    code = row["sabio"]
    record = sabio._record(read, "reaction", code)
    entries = {t["compound_id"]: sabio._record(read, "compound", t["compound_id"])
               for t in record["compound_in_reaction"]}
    terms = sabio._terms(record, entries)
    forms = {mid: sabio._forms(entry, files, read) for mid, entry in entries.items()}
    target = sabio._target(db, row["rid"])
    status, evidence = sabio._column(terms, forms, target["terms"])
    if (status != "verified_column" or target != saved["target"] or evidence != saved["column"]
            or evidence["test"] != row["source_ionization_check"] or evidence["test"]["residual"]
            or row["sabio_equation"] != record["reaction_equation"] or saved["accession"] != code
            or row["sabio_manifest_sha256"] != saved["manifest_sha256"] or sabio._PIN != saved["manifest_sha256"]
            or row["sabio_reaction_sha256"] != files[f"reaction-{code}.json"]["sha256"]):
        return None
    witnesses, pairs = [], {}
    for pair in evidence["pairs"]:
        mid, pub = pair["sabio"], pair["pubchem"]
        entry = entries[mid]
        cid = pub["cid"]
        pairs[pair["agd"]] = pair
        witnesses.append(dict(
            agd=pair["agd"], agd_graph=pair["graph"], agd_charge_delta=pair["proof"]["delta"],
            q=pair["q"], role="Substrate" if pair["q"] < 0 else "Product", name=entry["name"],
            sabio_compound=mid, sabio_sha256=files[f"compound-{mid}.json"]["sha256"],
            source_inchikey=Chem.InchiToInchiKey(entry["inchi"][0]), pubchem_cid=cid,
            pubchem_basis=pub["basis"], pubchem_inchikey=pub["inchikey"],
            sdf_sha256=files[f"cid-{cid}.sdf"]["sha256"]))
    if (witnesses != row["participants"] or len(pairs) != len(witnesses)
            or row["substrate"] not in witnesses or row["product"] not in witnesses):
        return None
    a, b = pairs[row["substrate"]["agd"]], pairs[row["product"]["agd"]]
    scope = saved["scope"]
    ref = scope["reference"]
    if (ref["code"] != row["reference_rhea"] or ref not in refs
            or scope["substrate"] != a["agd"] or scope["product"] != b["agd"]
            or a["q"] != -1 or b["q"] != 1):
        return None
    actual = {(p["q"], p["graph"]) for p in pairs.values() if p not in (a, b)}
    changed = {}
    for term in ref["terms"]:
        q, g = int(term["q"]), term["graph"]
        if g == "[H+]" and q == 1:
            continue
        if (q, g) in actual and not term["issue"]:
            actual.remove((q, g))
        elif q in changed:
            return None
        else:
            changed[q] = term
    if actual or set(changed) != {-1, 1}:
        return None
    return entries[a["sabio"]], a, b, changed, scope


def _chemical_roles(action, a, b, changed, scope):
    """Verify the chemical interpretation independently of the title and aliases."""
    if action == "N_glucuronidation":
        if (changed[-1]["smiles"] != "*[H]" or changed[1]["formula"] != "C6H8O6R"
                or a["pubchem"]["basis"] != "protonated_amine"):
            return None
        joined = sabio._amine(a["pubchem"]["graph"], b["graph"], changed[1]["smiles"])
        if joined and scope.get("join") == joined:
            return dict(protonated_substrate=a["pubchem"]["graph"], join=joined)
    elif action == "5_prime_monophosphorylation":
        left, right = sabio._replace_azido(a["graph"]), sabio._replace_azido(b["graph"])
        if (left and right and left["restored"] == changed[-1]["graph"]
                and right["restored"] == changed[1]["graph"]
                and left == scope.get("left") and right == scope.get("right")):
            return dict(analog_substrate=left, analog_product=right, principal_equation=False)
    return None


def _verify(row, article, definitions, source, db, files, read, refs):
    ec = row["ec"]
    info = dict(evidence=row, source_kind="MEDLINE_abstract", target_protein_assigned=False,
                assay_direction=None, flux_transfer=False, is_rhea_synonym=False,
                authority_granted=False, matched=False)
    if (row["annotation_scope"] != "existing_EC_public_chemical_evidence_only"
            or row["assay_direction"] is not None or row["flux_transfer"] is not False
            or row["target_protein_assigned"] is not False or row["is_rhea_synonym"] is not False):
        return "outside_evidence_scope", info
    for label in ("", "context_"):
        if not _span(article["abstractText"], row[label + "location"], row[label + "quote"], sentence=True):
            return "invalid_or_nonaffirmative_quote", info
    if (_resolve(definitions, ec) != (ec, "current")
            or not _ec(row, article, definitions[ec].rstrip("."))):
        return "ec_not_confirmed", info
    state, item = source.get((row["rid"], ec), (None, None))
    if state != row["relation"] or state not in {"verified_amine_class", "reviewed_analog_pair"}:
        return "missing_source_corroboration", info
    verified = _chemistry(row, db, item, files, read, refs.get(ec, ()))
    if not verified:
        return "different_compound_or_equation", info
    entry, a, b, changed, scope = verified
    roles = _roles(row, article, entry)
    if not roles:
        return "unproven_reactant_or_transformation", info
    proof = _chemical_roles(roles["action"], a, b, changed, scope)
    if not proof:
        return "incompatible_chemical_roles", info
    info.update(matched=True, text_roles=roles, chemical_proof=proof,
                ec_basis=row["ec_evidence"]["basis"], reference=scope["reference"])
    return "matched", info


def collect(root, db, source=None):
    """Return (rid, EC) -> (state, proof) for curated statements only, and stats."""
    root = Path(root)
    if source is None:
        source = sabio.collect(root, db)
    decisions, summary = source
    manifests, rows = [json.loads(_check(root / path, digest).read_bytes())
                       for path, digest in _PINS.items()]
    if {row["source_file"] for row in rows} != manifests.keys():
        raise ValueError("Publication archive/curation mismatch")
    text = _check(root / sabio._ENZYME, sabio._PINS_EXTRA[sabio._ENZYME]).read_text()
    definitions = _definitions(text)
    refs = sabio._references(db, {r["ec"] for r in rows}, sabio._clauses(text))
    files, _, read = sabio._archive(root)
    results = {}
    with rdBase.BlockLogs():
        for row in rows:
            key = row["rid"], row["ec"]
            if key in results:
                raise ValueError("Duplicate claim for a single EC column")
            article = _article(root, row, manifests)
            results[key] = _verify(row, article, definitions, decisions, db, files, read, refs)
    pins = {**_PINS, **summary["inputs"]}
    return results, dict(reviewed=len(rows), matched=sum(s == "matched" for s, _ in results.values()),
                         decisions=dict(Counter(s for s, _ in results.values())), inputs=pins, sha256=pins)
