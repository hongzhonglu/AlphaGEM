"""Replay complete frozen MNX 4.5 and Rhea 143 records for the annotation union.

External references are provenance, not permission to identify two equations.
Rhea master orientation and MNX relative roles imply no physiological bounds.
"""
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from .agd_ec_evidence import _RDF, _RDF_FILE, _RDF_SHA, _RHEA
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_ez_index import _composition
from .agd_fatty_inventory import _chebi
from .agd_formula_trace import _check
from .agd_rescue_equations import _column, _MNX, _MOLS, _PINS, _XREF
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .plmsearch_pipeline import file_sha256


_ROOT = "var/reaction-integration/"
_RAW = _ROOT + "rhea-143/raw/"
_FILES = {
    **{_ROOT + name: _PINS[name] for name in (_MNX, _MOLS, _XREF)},
    _RDF_FILE: _RDF_SHA, _AUDIT_FILE: _AUDIT_SHA, _CHEBI: _CHEBI_SHA,
    _RAW + "rhea-release.properties": "3c8c07b783e683ef38ce5796eb28563981ab33975c1f83bf3b29cdf6e603f41b",
    _RAW + "rhea-directions.tsv": "daeb374f4327c38808006613ca8bbef56d048f907a09ab9c55038baba2cf94f9",
    _RAW + "rhea-obsoletes.tsv": "694c7c3e4a9b69a9e0fadfdc294816bbb2b35085c0d934af324779681cd97d75",
}
_PREFIX = {
    "biggR": "BiGG", "bigg.reaction": "BiGG", "vmhR": "VMH", "vmhreaction": "VMH",
    "keggR": "KEGG", "kegg.reaction": "KEGG", "seedR": "ModelSEED", "seed.reaction": "ModelSEED",
    "metacycR": "MetaCyc", "metacyc.reaction": "MetaCyc", "rh": "Rhea", "rhea": "Rhea",
    "sabiorkR": "SABIO-RK", "sabiork.reaction": "SABIO-RK", "mnx": "MNX",
}
_EC = re.compile(r"[1-7](?:\.\d+){3}")
_SEE_ALSO = "{http://www.w3.org/2000/01/rdf-schema#}seeAlso"


def _emit(stream, record):
    stream.write(json.dumps(record, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n")


def _charge(value):
    return int(value) if re.fullmatch(r"[+-]?\d+", value or "") else None


def _refs(values):
    """Only collapse an SBML prefix when its unprefixed ID co-occurs."""
    refs = defaultdict(set)
    for ref in values:
        prefix, sep, key = ref.partition(":")
        refs[_PREFIX[prefix] if sep else "MNX"].add(key if sep else ref)
    for namespace in ("BiGG", "VMH"):
        if namespace in refs:
            items = refs[namespace]
            refs[namespace] = {i for i in items if not (i.startswith("R_") and i[2:] in items)}
    return {k: sorted(v) for k, v in refs.items()}


def _mnx_record(rid, equation, preferred, classes, balanced, transport, refs):
    parsed = _column(equation)
    terms = [[mid, role, str(q)] for mid, role, q in parsed]
    mids = {mid for mid, role, q in parsed}
    if not parsed:
        issue = "empty_or_unparsed_equation"
    elif "BIOMASS" in mids:
        issue = "biomass_pseudoreaction"
    elif "MNXM01" in mids:
        # MNXM01 is proton motive force. Its published graph is identical
        # to MNXM1 but it must never collapse onto the free proton.
        issue = "proton_motive_force"
    elif bool(transport) != (len({role for m, role, q in parsed}) > 1):
        issue = "transport_flag_conflict"
    else:
        issue = ""
    return dict(source="MNX", id=rid, name=rid, equation=equation, terms=terms,
                ec=sorted({i for i in classes.split(";") if _EC.fullmatch(i)}),
                classification=classes, preferred=preferred, refs=_refs(refs), raw_refs=sorted(refs),
                balance_flag=balanced, transport=bool(transport), issue=issue)


def _mnx(root, sources, compounds):
    refs = defaultdict(set)
    with (root / _ROOT / _XREF).open() as stream:
        for line in stream:
            if not line.startswith("#"):
                ref, rid, _ = line.rstrip("\n").split("\t", 2)
                refs[rid].add(ref)
    counts = Counter(raw_refs=sum(map(len, refs.values())))
    issues, wanted, ecs, xrefs = Counter(), set(), set(), Counter()
    with (root / _ROOT / _MNX).open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            rid = fields[0]
            links = refs.pop(rid)
            if fields[2] not in links:
                raise ValueError("MNX preferred source not found: " + rid)
            item = _mnx_record(*fields, links)
            _emit(sources, item)
            counts["reactions"] += 1
            counts["terms"] += len(item["terms"])
            counts["with_ec"] += bool(item["ec"])
            xrefs.update({k: len(v) for k, v in item["refs"].items()})
            ecs.update(item["ec"])
            wanted.update(m for m, role, q in item["terms"])
            if item["issue"]:
                issues[item["issue"]] += 1
    if refs or counts["reactions"] != 83796 or counts["raw_refs"] != 478098:
        raise ValueError("Incomplete MNX reaction or reference inventory")
    with (root / _ROOT / _MOLS).open() as stream:
        for line in stream:
            if line.partition("\t")[0] not in wanted:
                continue
            mid, name, ref, formula, z, _, _, key, graph = line.rstrip("\n").split("\t")
            wanted.remove(mid)
            _emit(compounds, dict(source="MNX", id=mid, name=name, formula=formula,
                                  charge=_charge(z), smiles=graph, inchikey=key, preferred=ref))
            counts["compounds"] += 1
            counts["with_smiles"] += bool(graph)
    if wanted or counts["compounds"] != 47646:
        raise ValueError("Incomplete MNX participant coverage")
    return dict(**counts, issues=dict(issues), distinct_ec=len(ecs), refs=dict(xrefs))


def _rhea_index(root):
    directions = {}
    with (root / _RAW / "rhea-directions.tsv").open() as stream:
        next(stream)
        for line in stream:
            ids = line.strip().split("\t")
            directions[ids[0]] = ids
    with (root / _RAW / "rhea-obsoletes.tsv").open() as stream:
        next(stream)
        retired = set(stream.read().split())
    masters, aliases = {}, {}
    with (root / _AUDIT_FILE).open() as stream:
        for line in stream:
            row = json.loads(line)
            rid, ids = row["master_id"], row["direction_aliases"]
            if row["rhea_status"] == "Obsolete":
                for key in ids:
                    retired.remove(key)
            elif directions.pop(rid) != ids:
                raise ValueError("Mismatched Rhea direction IDs: " + rid)
            if ids[0] != rid or len(ids) != 4 or set(ids) & aliases.keys():
                raise ValueError("Non-unique direction mapping: " + rid)
            masters[rid] = row
            aliases.update(dict.fromkeys(ids, rid))
    if directions or retired or len(aliases) != 77208 or len(masters) != 19302:
        raise ValueError("Incomplete Rhea master index")
    return masters, aliases


def _rhea_refs(root, aliases):
    """Some database links only occur on a directional ID in the original RDF."""
    links = defaultdict(lambda: defaultdict(set))
    seen = set()
    with gzip.open(root / _RDF_FILE) as stream:
        for _, node in ElementTree.iterparse(stream):
            if node.tag != _RDF + "Description":
                continue
            match = _RHEA.fullmatch(node.get(_RDF + "about", ""))
            if match:
                key = match[1]
                seen.add(key)
                for edge in node.findall(_SEE_ALSO):
                    url = edge.get(_RDF + "resource", "")
                    links[aliases[key]][key].add(url)
            node.clear()
    if seen != aliases.keys():
        raise ValueError("Rhea RDF and direction catalogue differ")
    return links


def _rhea_record(row, links):
    refs = defaultdict(set)
    for urls in links.values():
        for url in urls:
            if url.startswith("http://identifiers.org/kegg.reaction/"):
                refs["KEGG"].add(url.rsplit("/", 1)[1])
            elif url.startswith("http://identifiers.org/biocyc/METACYC:"):
                refs["MetaCyc"].add(url.partition("METACYC:")[2])
    terms, symbolic = [], False
    for p in row["participants"]:
        q = p["signed_coefficient"]
        sign = {"left": -1, "right": 1}[p["side"]]
        if q is None:
            symbolic = True
            q = ("-" if sign == -1 else "") + "(" + p["coefficient"] + ")"
        elif Fraction(q) != sign * Fraction(p["coefficient"]):
            raise ValueError("Inconsistent signed Rhea term: " + row["master_id"])
        role = p["location"] or ("unassigned" if row["source_transport"] else "0")
        terms.append([p["accession"], role, q])
    if row["rhea_status"] != "Approved":
        issue = row["rhea_status"].lower()
    elif row["source_parse_issues"] or not terms:
        issue = "incomplete_equation"
    elif symbolic:
        issue = "symbolic_coefficient"
    elif row["source_transport"] and (row["transport_location_unassigned"]
                                      or len(row["known_source_locations"]) != 2):
        issue = "unresolved_transport_roles"
    elif row["recommended_disposition"] == "state_specific_review":
        issue = "electronic_state"
    elif not row["source_balance"] or row["balance_state"] == "imbalanced":
        issue = "source_imbalance"
    else:
        issue = ""
    record = dict(source="Rhea", id=row["master_id"], name=row["equation"] or "RHEA:" + row["master_id"],
                  equation=row["equation"], terms=[] if symbolic else terms,
                  ec=sorted({ec for ec in row["ec"] if _EC.fullmatch(ec)}), classification=row["ec"],
                  refs={k: sorted(v) for k, v in refs.items()},
                  raw_refs={k: sorted(v) for k, v in links.items()},
                  direction_aliases=row["direction_aliases"], replacements=row["replacement_links"],
                  status=row["rhea_status"], transport=row["source_transport"], pmids=row["pmids"],
                  issue=issue)
    if symbolic:
        record["source_terms"] = terms
    return record


def _rhea_compound(p, chebi):
    mid = p["accession"]
    formula, z, key = p.get("formula") or "", p.get("charge") or "", p.get("inchikey") or ""
    graph = ""
    if mid.startswith("CHEBI:"):
        _, _, _, f, charge, graph, identifier, _ = chebi[mid]
        if (key != identifier or (formula != f and _composition(formula) != _composition(f))
                or (z and charge and _charge(z) != _charge(charge))):
            raise ValueError("Rhea/ChEBI participant conflict: " + mid)
    return dict(source="Rhea", id=mid, name=p["name"], formula=formula, charge=_charge(z),
                raw_charge=z, smiles=graph, inchikey=key)


def _rhea(root, sources, compounds):
    masters, aliases = _rhea_index(root)
    refs = _rhea_refs(root, aliases)
    participants, issues, ecs, counts = {}, Counter(), set(), Counter()
    status = Counter()
    for rid, row in masters.items():
        item = _rhea_record(row, refs.get(rid, {}))
        _emit(sources, item)
        counts["with_ec"] += bool(item["ec"])
        counts["terms"] += len(row["participants"])
        ecs.update(item["ec"])
        status[row["rhea_status"]] += 1
        if item["issue"]:
            issues[item["issue"]] += 1
        for p in row["participants"]:
            mid = p["accession"]
            prior = participants.setdefault(mid, p)
            if any(prior.get(k) != p.get(k) for k in ("name", "formula", "charge", "inchikey")):
                raise ValueError("Conflicting Rhea participant forms: " + mid)
    chebi = {r[1]: r for r in _chebi(root / _CHEBI) if r[1] in participants}
    for mid, p in sorted(participants.items()):
        record = _rhea_compound(p, chebi)
        counts["with_smiles"] += bool(record["smiles"])
        _emit(compounds, record)
    return dict(**counts, reactions=len(masters), all_ids=len(aliases), status=dict(status),
                issues=dict(issues), distinct_ec=len(ecs), compounds=len(participants))


def build(root: Path, r5: Path, out: Path) -> dict:
    """Export original sources, independently of which reactions R5 retained."""
    for relative, digest in _FILES.items():
        _check(root / relative, digest)
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "release"
        stage.mkdir()
        with ((stage / "sources.jsonl").open("w", encoding="utf-8") as sources,
              (stage / "compounds.jsonl").open("w", encoding="utf-8") as compounds):
            stats = {name: reader(root, sources, compounds) for name, reader in
                     (("MNX", _mnx), ("Rhea", _rhea))}
        result = dict(sources=stats, input_sha256=_FILES,
                      output_sha256={p.name: file_sha256(p) for p in sorted(stage.iterdir())})
        (stage / "summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        stage.rename(out)
    return result
