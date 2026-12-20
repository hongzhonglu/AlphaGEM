"""Reconstruct the official BiGG and ModelSEED source records for the AGD union.

An accession, even a historical AGD link, never verifies a reaction column.
Only the original EC field and publisher aliases contribute source labels.
"""

from collections import Counter, defaultdict
from contextlib import closing
import csv
from fractions import Fraction
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition, _molecule
from .agd_formula_sources import _FROZEN
from .agd_formula_trace import _SEED_MANIFEST, _check, _rows, _snapshot
from .plmsearch_pipeline import file_sha256


_AGD = "234a52ea1a30c78c2be065a753329556970fc38f53098a3c4d6045d13829dbb8"
_BIGG = "outputs/agd-r5-ec-bigg-20261218/official.tsv"
_XML = "models/bigg_universe.xml"
_METS = "working/bsub_biolog_sources_1217/bigg_metabolites.txt"
_ARCHIVE = "var/reaction-integration/"
_SEED = _ARCHIVE + "modelseed-2026/raw/"
_PROP = "rhea-143/raw/mnx45-chem_prop.tsv"
_XREF = "full/reference-snapshots/mnx45-chem_xref.tsv"
_PINS = {
    _BIGG: "e1c11add0cb2a1ed3403348eacefd96f1fe487e95a2a03a06eae0edd9a20947d",
    _METS: "2b12a1871e8c92cddc06e179795aa33d1377c988a74f029a0a754339888bf725",
    _XML: "e59782f0d4ae3af918966d24fa488be29a84d4da310fd009f96431d503150ac5",
    _SEED + "snapshot.json": _SEED_MANIFEST,
    _ARCHIVE + _PROP: _FROZEN[_PROP], _ARCHIVE + _XREF: _FROZEN[_XREF],
}
_BIGG_REFS = {"metanetx.reaction": "MNX", "seed.reaction": "ModelSEED",
              "kegg.reaction": "KEGG", "rhea": "Rhea", "biocyc": "MetaCyc"}


def _line(stream, **row):
    stream.write(json.dumps(row, sort_keys=True, ensure_ascii=False, allow_nan=False,
                            separators=(",", ":")) + "\n")


def _issue(terms):
    if not terms:
        return "empty_equation"
    values = [Fraction(q) for _, _, q in terms]
    if not all(values):
        return "zero_coefficient"
    if len(set((mid, role) for mid, role, _ in terms)) != len(terms):
        return "repeated_compound_site"
    if {q > 0 for q in values} != {False, True}:
        return "one_sided"
    return ""


def _seed_terms(equation, stoichiometry):
    """Retain the publisher orientation, including for a <= direction."""
    terms = []
    for sign, side in zip((-1, 1), re.split(" (?:<=>|=>|<=) ", equation), strict=True):
        if side:
            for piece in side.split(" + "):
                m = re.fullmatch(r"\(([-+.eE\d]+)\) (cpd\d+)\[(\d+)\]", piece)
                if not m:
                    raise ValueError(f"Invalid ModelSEED term: {piece}")
                q, mid, role = m.groups()
                terms.append((mid, role, str(sign * Fraction(q))))
    # Compound names sometimes include literal quotes or semicolons. Compare
    # numeric slots without treating the name as chemical identification.
    original = [(mid, role, str(Fraction(q))) for q, mid, role in re.findall(
        r"(?:^|;)([-+.eE\d]+):(cpd\d+):(\d+):", stoichiometry)]
    if sorted(terms) != sorted(original):
        raise ValueError(f"ModelSEED equation disagrees with signed slots: {equation}")
    return terms


def _modelseed(db, root, sources, compounds, inputs):
    raw = root / _SEED
    manifest = json.loads((raw / "snapshot.json").read_bytes())
    pins = {r["path"]: r["sha256"] for r in manifest["files"]}
    for path in pins:
        if re.fullmatch(r"Biochemistry/(?:compound|reaction)_\d+\.tsv", path):
            inputs[_SEED + path] = pins[path]

    def aliases(kind):
        path = f"Biochemistry/Aliases/Unique_ModelSEED_Reaction_{kind}.txt"
        inputs[_SEED + path] = pins[path]
        yield from _rows(_check(raw / path, pins[path]), csv.QUOTE_NONE)

    rxns = _snapshot(raw, manifest, "reaction", ("name", "equation", "stoichiometry", "ec_numbers",
                                                 "is_obsolete", "status", "reversibility", "linked_reaction"))
    compounds_by_id = _snapshot(raw, manifest, "compound", ("name", "formula", "charge", "smiles",
                                                             "inchikey", "is_obsolete"))
    ecs, refs = defaultdict(set), defaultdict(lambda: defaultdict(set))
    for row in aliases("ECs"):
        ecs[row["ModelSEED ID"]].add(row["External ID"])
    for row in aliases("Aliases"):
        tag = row["Source"]
        if tag in {"KEGG", "BiGG", "MetaCyc", "Rhea", "metanetx.reaction", "VMH", "SABIO-RK"}:
            refs[row["ModelSEED ID"]]["MNX" if tag == "metanetx.reaction" else tag].add(row["External ID"])
    links = defaultdict(list)
    for rid, target, legacy, relation in db.execute("""
        SELECT source_id,reaction_id,legacy_id,relation FROM source_reaction
        WHERE source='modelseed' ORDER BY source_id,reaction_id,legacy_id,relation
    """):
        links[rid].append(dict(id=target, relation=relation, legacy_id=legacy))
    if len(rxns) != 56006 or len(links) != 48260 or not links.keys() <= rxns.keys() or not ecs.keys() <= rxns.keys():
        raise ValueError("ModelSEED snapshot or prior links changed")
    stats, issues, used = Counter(), Counter(), set()
    for rid, outcome, target, data in db.execute("""
        SELECT source_id,outcome,reaction_id,details FROM modelseed_annotation_intake ORDER BY source_id
    """):
        name, equation, raw_slots, labels, obsolete, status, direction, related = rxns.pop(rid)
        prior = json.loads(data)
        original = sorted(set(labels.split("|")) - {"null", ""})
        targets = sorted({t["id"] for t in links.get(rid, ())})
        if (prior["source_equation"] != equation or (target not in targets if target else bool(targets))
                or not set(original) <= ecs[rid]):
            raise ValueError(f"Inconsistent prior record or EC aliases: {rid}")
        terms = _seed_terms(equation, raw_slots)
        issue = "obsolete" if obsolete == "1" else _issue(terms)
        used.update(mid for mid, _, _ in terms)
        _line(sources, source="ModelSEED", id=rid, name=name, equation=equation, terms=terms,
              ec=sorted(ecs[rid]), publisher_ec=original, status=status, direction=direction,
              linked_reaction=[] if related == "null" else related.split(";"),
              refs={k: sorted(v) for k, v in refs[rid].items()}, issue=issue,
              prior_targets=targets, prior_links=links.get(rid, []), prior_outcome=outcome,
              prior_ec=prior.get("ec", []))
        stats.update(reactions=1, has_ec=bool(ecs[rid]), has_prior=bool(targets), prior_links=len(links.get(rid, [])),
                     obsolete=obsolete == "1", prior_unlinked=not targets, has_original_ec=bool(original))
        if issue:
            issues[issue] += 1
    if rxns or stats["prior_links"] != 48301:
        raise ValueError("Incomplete ModelSEED intake")
    for mid in sorted(used):
        name, formula, charge, smiles, key, obsolete = compounds_by_id[mid]
        q = None if charge == "10000000" else int(charge)
        f = "" if formula == "null" else formula
        _line(compounds, source="ModelSEED", id=mid, name=name, formula=f, charge=q,
              smiles=smiles, inchikey=key, obsolete=obsolete == "1",
              structure_source="publisher" if smiles else "")
        stats.update(compounds=1, with_smiles=bool(smiles), with_formula_charge=bool(f) and q is not None)
    return dict(stats, issues=dict(issues), snapshot_commit=manifest["commit"])



def _bigg_terms(equation):
    terms = []
    for sign, side in zip((-1, 1), equation.split("<->"), strict=True):
        if side.strip():
            for piece in side.strip().split(" + "):
                fields = piece.split()
                mid = fields[-1]
                if len(fields) not in (1, 2) or not re.fullmatch(r"\w+_\w+", mid):
                    raise ValueError(f"Malformed BiGG slot: {piece}")
                q = 1 if len(fields) == 1 else Fraction(fields[0])
                terms.append((mid, mid.rsplit("_", 1)[1], str(q * sign)))
    return terms


def _links(values):
    links = defaultdict(set)
    for text in values:
        for namespace, accession in re.findall(r"identifiers\.org/([^/]+)/([^;\s]+)", text):
            links[namespace].add(accession)
    return links


def _published_metabolites(path):
    """Three unquoted line breaks are embedded in names in the frozen TSV."""
    records = {}
    with path.open(encoding="utf-8") as stream:
        header = next(stream).rstrip("\n").split("\t")
        for line in stream:
            while line.count("\t") == 2:
                line = line.rstrip("\n") + " " + next(stream)
            row = dict(zip(header, line.rstrip("\n").split("\t"), strict=True))
            mid = row["bigg_id"]
            if mid in records or mid.rsplit("_", 1)[0] != row["universal_bigg_id"]:
                raise ValueError(f"Inconsistent BiGG compound row: {mid}")
            records[mid] = _links([row["database_links"]])
    return records


def _read_xml(path):
    species, reactions = {}, {}
    for _, node in ET.iterparse(path):
        if not node.tag.endswith(("}species", "}reaction")):
            continue
        fields = {k.split("}")[-1]: v for k, v in node.attrib.items()}
        key = fields["id"][2:]
        refs = _links(v for t in node.iter() for v in t.attrib.values() if "identifiers.org" in v)
        if node.tag.endswith("}species"):
            if key in species or fields["compartment"] != "C_" + key.rsplit("_", 1)[1]:
                raise ValueError(f"BiGG XML species conflict: {key}")
            q = int(fields["charge"]) if "charge" in fields else None
            species[key] = fields.get("name", ""), fields.get("chemicalFormula", ""), q, refs
        else:
            if key in reactions:
                raise ValueError(f"BiGG XML reaction duplicate: {key}")
            terms = []
            for sign, side in ((-1, "listOfReactants"), (1, "listOfProducts")):
                for item in node.findall("{*}" + side + "/{*}speciesReference"):
                    mid = item.get("species")[2:]
                    terms.append((mid, mid.rsplit("_", 1)[1], str(sign * Fraction(item.get("stoichiometry")))))
            reactions[key] = terms, sorted(refs.get("ec-code", ()))
        node.clear()
    return species, reactions



def _graph(smiles, formula, charge, expected_key=None):
    """Reject unbalanced forms, invalid structures and unverified full keys."""
    if not _composition(formula) or charge is None or not float(charge).is_integer():
        return None
    mol, _ = _molecule(smiles)
    if mol is None or Chem.GetFormalCharge(mol) != int(charge):
        return None
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    if _composition(actual) != _composition(formula):
        return None
    key = Chem.MolToInchiKey(mol)
    if not key or (expected_key is not None and expected_key != key):
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True), actual, int(charge), key


def _structures(db, root, species):
    """Collect key-addressed graphs independently from accession-addressed ones."""
    keys, by_key, agd, mnx = set(), defaultdict(set), defaultdict(set), defaultdict(set)
    reverse, linked = defaultdict(set), set()
    for _, _, _, references in species.values():
        keys.update(references.get("inchikey", ()))
        linked.update(references.get("metanetx.chemical", ()))
    with (root / _ARCHIVE / _XREF).open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("bigg.metabolite:"):
                ref, mid, *_ = line.rstrip("\n").split("\t")
                reverse[ref.partition(":")[2]].add(mid)
                linked.add(mid)
    with (root / _ARCHIVE / _PROP).open(encoding="utf-8") as stream:
        for line in stream:
            if not line.startswith("MNXM"):
                continue
            mid, _, _, formula, q, _, _, key, smiles = line.rstrip("\n").split("\t")
            if (mid not in linked and key not in keys) or not re.fullmatch(r"-?\d+", q):
                continue
            graph = _graph(smiles, formula, int(q), key)
            if graph:
                item = graph, "MNX:" + mid
                if key in keys:
                    by_key[key].add(item)
                if mid in linked:
                    mnx[mid].add(item)
    for mid, f, q, raw in db.execute("""
        SELECT id,formula,charge,annotations FROM metabolite WHERE formula IS NOT NULL AND charge IS NOT NULL
    """):
        data = json.loads(raw)
        native = data["source_members"][data["representative_legacy_id"]]["cross_references"]
        structure = native.get("smiles")
        if isinstance(structure, list):
            structure = structure[0] if len(structure) == 1 else None
        graph = _graph(structure, f, q)
        if graph:
            item = graph, "AGD:" + mid
            if graph[3] in keys:
                by_key[graph[3]].add(item)
            for ref in data.get("cross_references", {}).get("bigg.metabolite", []):
                agd[ref].add(item)
    return by_key, agd, mnx, reverse


def _resolve(mid, record, structures):
    name, formula, charge, refs = record
    by_key, agd, mnx, reverse = structures
    base = mid.rsplit("_", 1)[0]
    keys, links = refs.get("inchikey", set()), refs.get("metanetx.chemical", set())
    result = dict(source="BiGG", id=mid, name=name, formula=formula, charge=charge, smiles="",
                  inchikey=sorted(keys), mnx=sorted(links), xml_formula=formula, xml_charge=charge)
    if len(keys) > 1:
        return dict(result, structure_issue="ambiguous_publisher_key")
    candidates = defaultdict(set)
    if keys:
        # Include all exact-key alternatives; the key alone cannot distinguish tautomers.
        evidence = by_key.get(next(iter(keys)), set())
    else:
        if not formula or charge is None:
            return dict(result, structure_issue="no_key_or_composition")
        evidence = set(agd.get(base, ()))
        for ref in links & reverse.get(base, set()):
            evidence.update(mnx.get(ref, ()))
    for graph, provenance in evidence:
        _, f, q, key = graph
        if (formula and _composition(formula) != _composition(f)) or (charge is not None and charge != q):
            continue
        candidates[graph].add(provenance)
    if len(candidates) != 1:
        return dict(result, structure_issue="competing_graphs" if candidates else "no_matching_graph")
    graph, origins = next(iter(candidates.items()))
    if not keys and {s.split(":")[0] for s in origins} != {"MNX", "AGD"}:
        return dict(result, structure_issue="no_joint_graph_support")
    return dict(result, smiles=graph[0], formula=formula or graph[1],
                charge=charge if charge is not None else graph[2], graph_inchikey=graph[3],
                structure_source="publisher_key" if keys else "reciprocal_mnx_agd_graph",
                structure_evidence=sorted(origins), structure_issue="")


def _bigg(db, root, sources, compounds):
    species, xml = _read_xml(root / _XML)
    published = _published_metabolites(root / _METS)
    for mid, (_, _, _, refs) in species.items():
        for namespace in ("inchikey", "metanetx.chemical"):
            if refs.get(namespace, set()) != published[mid].get(namespace, set()):
                raise ValueError(f"BiGG XML and official structure links disagree: {mid}")
    prior = defaultdict(set)
    for key, rid in db.execute("SELECT accession,reaction_id FROM reaction_accession WHERE namespace='bigg'"):
        prior[key].add(rid)
    seen, used, stats, issues = set(), set(), Counter(), Counter()
    for row in _rows(root / _BIGG, csv.QUOTE_NONE):
        rid = row["bigg_id"]
        if not rid or rid in seen:
            raise ValueError(f"Invalid BiGG source ID: {rid}")
        seen.add(rid)
        terms = _bigg_terms(row["reaction_string"])
        used.update(t[0] for t in terms)
        refs = _links([row["database_links"]])
        ec = sorted(refs.get("ec-code", ()))
        if rid in xml:
            if sorted(terms) != sorted(xml[rid][0]) or ec != xml[rid][1]:
                raise ValueError(f"BiGG XML and TSV reaction disagree: {rid}")
        issue = _issue(terms)
        if issue:
            issues[issue] += 1
        _line(sources, source="BiGG", id=rid, name=row["name"], equation=row["reaction_string"],
              terms=terms, issue=issue, ec=ec, xml_confirmed=rid in xml, prior_targets=sorted(prior.get(rid, ())),
              refs={_BIGG_REFS[k]: sorted(v.removeprefix("META:") for v in vals)
                    for k, vals in refs.items() if k in _BIGG_REFS})
        stats.update(reactions=1, has_ec=bool(ec), confirmed_xml=rid in xml, has_prior=rid in prior,
                     prior_links=len(prior.get(rid, ())))
    if len(seen) != 28301 or len(xml) != 25348 or xml.keys() - seen or species.keys() != used:
        raise ValueError("BiGG source coverage changed")
    with rdBase.BlockLogs():
        structures = _structures(db, root, species)
    graph_status = Counter()
    for mid in sorted(used):
        compound = _resolve(mid, species[mid], structures)
        graph_status[compound.get("structure_source") or compound["structure_issue"]] += 1
        _line(compounds, **compound)
        stats.update(compounds=1, with_smiles=bool(compound["smiles"]),
                     with_formula_charge=bool(compound["formula"]) and compound["charge"] is not None)
    return dict(stats, issues=dict(issues), structure_status=dict(graph_status))


def build(root: Path, r5: Path, out: Path) -> dict:
    """Create an immutable source package; never modify the upstream snapshots."""
    root, r5, out = (Path(x).resolve() for x in (root, r5, out))
    if out.exists():
        raise FileExistsError(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    inputs = dict(_PINS)
    for name, digest in inputs.items():
        _check(root / name, digest)
    master = _check(r5 / "alphagem_master.sqlite", _AGD)
    inputs[str(master.relative_to(root))] = _AGD
    with TemporaryDirectory(dir=out.parent) as temp, closing(sqlite3.connect(
            master.as_uri() + "?mode=ro", uri=True)) as db:
        stage = Path(temp) / "inputs"
        stage.mkdir()
        with (stage / "sources.jsonl").open("x", encoding="utf-8") as sources, (
                stage / "compounds.jsonl").open("x", encoding="utf-8") as compounds:
            seed = _modelseed(db, root, sources, compounds, inputs)
            bigg = _bigg(db, root, sources, compounds)
        summary = dict(ModelSEED=seed, BiGG=bigg, input_sha256=inputs,
                       output_sha256={p.name: file_sha256(p) for p in sorted(stage.iterdir())})
        (stage / "summary.json").write_text(json.dumps(summary, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        stage.rename(out)
    return summary
