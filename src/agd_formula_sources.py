"""Check missing AGD formulae against the actual archived publisher structures.

A null ModelSEED SMILES can reflect a deliberate "no pick" between classes of
different sizes. A specific, formula-free molecule is never reconstructed from
an alias. For *generic* search only, recover a missing graph when the charged
upstream class graph, independent source composition and exact MNX back-link
agree with no competing graph. Cross-references are not independent assays.
"""

from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .agd_ez_index import _composition
from .agd_formula_graph import pattern
from .agd_formula_trace import _check, _rows, _snapshot, _SEED_MANIFEST
from .plmsearch_pipeline import file_sha256


_TREE = "6cf5a5bc8668c1404bee86f316a9ad06af88c3f11c16835a5d7efa7b2d3f2f01"
_FROZEN = {
    "rhea-143/raw/chebi.owl.gz": "4a20804e538c14c6df944ca7103212539c6dcae09ed755b8496cdda0d8452c19",
    "rhea-143/raw/rhea.rdf.gz": "8f858aff8d984d8e882b90fac0d81d6980589fb819b460da388ccb796195fa25",
    "rhea-143/raw/mnx45-chem_prop.tsv": "8463f8ee94a1eaec6d6820a05bf09455675a9eb41ac72230dd0d85c9d6c800d2",
    "full/reference-snapshots/mnx45-chem_xref.tsv": "ba2451ffd9ba3342f8a64a966f8540d08ca82d9f70a28ee84a03aeb0bf6ed135",
}
_NAMESPACES = ("ChEBI", "KEGG", "MetaCyc")


def _inputs(root, base):
    raw = root / "var/reaction-integration"
    source = raw / "modelseed-2026/raw"
    manifest = json.loads(_check(source / "snapshot.json", _SEED_MANIFEST).read_text())
    tree = json.loads(_check(source / "github-tree.json", _TREE).read_text())
    if tree["sha"] != manifest["commit"] or tree["truncated"]:
        raise ValueError("Incomplete or mismatched ModelSEED tree")
    pins = {row["path"]: row["sha"] for row in tree["tree"]}
    for path, digest in _FROZEN.items():
        _check(raw / path, digest)
    structure = raw / "full/reference-snapshots/modelseed-evidence/Biochemistry/Structures"
    alias = source / "Biochemistry/Aliases/Unique_ModelSEED_Compound_Aliases.txt"
    files = [alias, structure / "Pick_Reasons.txt", structure / "_reports/Resolved_Structures.txt"]
    files.extend(structure / name / "smiles.tsv" for name in _NAMESPACES)
    inputs = dict(_FROZEN)
    for path in files:
        name = "Biochemistry/" + str(path).split("/Biochemistry/")[-1]
        body = path.read_bytes()
        # Verify supplemental evidence against the same Git object tree.
        if hashlib.sha1(f"blob {len(body)}\0".encode() + body).hexdigest() != pins[name]:
            raise ValueError("ModelSEED structure evidence mismatch: " + name)
        inputs[str(path.relative_to(raw))] = file_sha256(path)
    inventory = _snapshot(source, manifest, "compound", ("name", "formula", "charge", "smiles", "inchikey"))
    missing = {}
    for row in _rows(base / "trace/missing_compounds.tsv"):
        cid = row["compound_id"]
        name, formula, charge, smiles, inchikey = inventory[cid]
        if (cid in missing or inchikey or (name, formula, charge, smiles) !=
                (row["source_name"], row["formula_raw"], row["charge"], row["smiles"])):
            raise ValueError("Source row mismatch: " + cid)
        missing[cid] = row
    if len(missing) != 9869 or len({r["metabolite_id"] for r in missing.values()}) != 9780:
        raise ValueError("Expected the complete frozen AGD v2.7 missing-formula cohort")
    refs = {cid: defaultdict(set) for cid in missing}
    for row in _rows(alias):
        if row["ModelSEED ID"] in refs:
            refs[row["ModelSEED ID"]][row["Source"]].add(row["External ID"])
    inputs.update(tree=_TREE, snapshot=_SEED_MANIFEST,
                  missing_compounds=file_sha256(base / "trace/missing_compounds.tsv"))
    return raw, structure, missing, refs, inputs


def _rhea(path):
    classes = {}
    current = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                current = None
            elif match := re.search(r"<rh:accession>((?:GENERIC|POLYMER):\d+)</rh:accession>", line):
                current = match[1]
            elif current and (match := re.search(
                    r'<rdfs:subClassOf rdf:resource="http://rdf.rhea-db.org/([^"]+)"', line)):
                if match[1] in ("GenericPolypeptide", "GenericPolynucleotide", "Polymer"):
                    classes[current] = match[1]
                    current = None
    return classes


def _chebi(path, wanted):
    entries = {}
    current = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                code = line.partition("/obo/CHEBI_")[2].partition('"')[0]
                current = entries.setdefault(code, {}) if code in wanted else None
            elif line.startswith("</rdf:Description>"):
                current = None
            elif current is not None and line.startswith("<chemrof:"):
                key = line.partition(":")[2].partition(">")[0].split()[0]
                current[key] = line.partition(">")[2].partition("<")[0]
    return entries


def _mnx(raw, refs):
    reverse = defaultdict(set)
    with (raw / "full/reference-snapshots/mnx45-chem_xref.tsv").open() as stream:
        for line in stream:
            if not line.startswith("seed.compound:"):
                continue
            token, family, note = line.split("\t", 2)
            cid = token.partition(":")[2]
            if cid in refs and not note.startswith("secondary/obsolete/"):
                reverse[cid].add(family)
    wanted = set().union(*reverse.values(), *(r["metanetx.chemical"] for r in refs.values()))
    molecules = {}
    with (raw / "rhea-143/raw/mnx45-chem_prop.tsv").open() as stream:
        for line in stream:
            key = line.partition("\t")[0]
            if key in wanted:
                _, _, source, formula, charge, _, _, _, smiles = line.rstrip("\n").split("\t")
                molecules[key] = (formula.replace("*", "R"), charge, smiles, source)
    return reverse, molecules


def _charged_forms(directory):
    accessions = {}
    for namespace in _NAMESPACES:
        for r in _rows(directory / namespace / "smiles.tsv"):
            key = r["external_id"]
            if accessions.setdefault(key, namespace) != namespace:
                raise ValueError(f"Ambiguous charged structure namespace: {key}")
    forms = defaultdict(list)
    with (directory / "_reports/Resolved_Structures.txt").open() as stream:
        for line in stream:
            token, stage, graph, formula, charge, *_ = line.rstrip("\n").split("\t")
            if stage == "Charged" and token in accessions and not graph.startswith("InChI"):
                forms[accessions[token], token].append((formula, charge, graph))
    return forms

def _context(row, aliases, classes):
    declared = sorted({classes[key] for key in aliases["Rhea"] if key in classes})
    if declared:
        return "rhea:" + "+".join(declared)
    if aliases["Rhea"]:
        return "unresolved_rhea_generic_or_polymer"
    name = row["source_name"].casefold()
    # Labels can explain a refusal. They never authorize a chemical mapping.
    if re.search(r"protein|carrier|ferredoxin|ferrodoxin|flavodoxin|isomerase|disulfide|"
                 r"cytochrome|tubulin|acp\b|thioredoxin", name):
        return "label:carrier_or_protein"
    if re.search(r"dna|rna|polynucleotide|polymer|poly\(|poly\[", name):
        return "label:nucleic_acid_or_polymer"
    if re.search(r"donor|acceptor|electron|^e-$|^hn$|photon|light", name):
        return "label:electron_light_or_unspecified_partner"
    return "unspecified"


def _inspect(row, ref, picks, classes, forms, chebi, reverse, mnx):
    cid = row["compound_id"]
    category = _context(row, ref, classes)
    raw_status = (pattern(row["smiles"], row["formula"], row["charge"])[0]
                  if row["kind"] == "R" else "not_R")
    pick = picks.get(cid, "no_pick_record")
    checks = []
    eligible, backed = set(), set()

    def check(source, accession, formula, charge, smiles, basis=""):
        status = "no_structure"
        if smiles and "*" not in smiles:
            status = "individual_graph_cannot_define_source"
        elif smiles:
            status = "generic_without_matching_source_composition"
            if (row["kind"] == "R" and row["charge"] == charge
                    and _composition(formula) == _composition(row["formula"])):
                status, graph = pattern(smiles, row["formula"], row["charge"])
                if graph:
                    if source.startswith("SEED:"):
                        eligible.add(graph)
                    if source == "MNX:seed_backlink":
                        backed.add(graph)
        checks.append((source, accession, basis, formula, charge, smiles, status))

    for source in _NAMESPACES:
        for token in sorted(ref[source]):
            for f, q, g in forms.get((source, token), ()):
                check("SEED:" + source, token, f, q, g)
            if source == "ChEBI" and token in chebi:
                info = chebi[token]
                check("ChEBI", token, info.get("generalized_empirical_formula", ""),
                      info.get("charge", ""), info.get("smiles_string", ""))
    for key in sorted(reverse[cid] | ref["metanetx.chemical"]):
        if key in mnx:
            check("MNX:seed_backlink" if key in reverse[cid] else "MNX:alias", key, *mnx[key])
        else:
            checks.append(("MNX:alias", key, "", "", "", "", "missing_snapshot_entry"))
    statuses = {item[-1] for item in checks}
    recovered = ""
    if raw_status == "ok":
        outcome = "existing_generic_graph"
    elif row["kind"] == "X":
        outcome = "X_placeholder_no_individual_identity"
    elif row["kind"] == "blank":
        if category.startswith("rhea:"):
            outcome = "publisher_generic_or_polymer"
        elif "individual_graph_cannot_define_source" in statuses:
            outcome = "unanchored_external_specific_graph"
        elif any(g for _, _, _, _, _, g, _ in checks):
            outcome = "no_formula_external_graph_generic"
        elif any(f for _, _, _, f, _, _, _ in checks):
            outcome = "external_formula_without_defined_structure"
        else:
            outcome = "blank_no_usable_structure"
    elif row["smiles"]:
        outcome = "preserve_explicit_source:" + raw_status
    elif category != "unspecified":
        outcome = "context_required_for_missing_graph"
    elif len(eligible) > 1 or len(backed) > 1:
        outcome = "competing_generic_graphs"
    elif eligible and eligible == backed:
        outcome = "restored_generic_graph"
        recovered, = eligible
    elif eligible or backed:
        outcome = "uncorroborated_generic_graph"
    elif pick == "formula_conflict_no_pick":
        outcome = "publisher_formula_conflict"
    else:
        outcome = "no_generic_graph_matching_composition"
    fields = dict(metabolite_id=row["metabolite_id"], compound_id=cid, kind=row["kind"],
                  outcome=outcome, context=category,
                  recovered_formula=row["formula"] if recovered else "",
                  recovered_charge=row["charge"] if recovered else "",
                  recovered_smiles=recovered, source_name=row["source_name"],
                  raw_status=raw_status, source_pick=pick, agd_slots=row["agd_slots"],
                  source_formula=row["formula_raw"], source_charge=row["charge"],
                  rhea=";".join(sorted(ref["Rhea"])),
                  declared_refs=json.dumps({k: sorted(ref[k]) for k in _NAMESPACES if ref[k]}),
                  checked=len(checks), external_results=";".join(sorted(statuses)))
    return fields, checks


def audit_sources(root: Path, base: Path, out: Path) -> dict:
    """Return a retraceable result per cpd, keeping the frozen source immutable."""
    base, out = Path(base), Path(out)
    raw, directory, missing, refs, inputs = _inputs(Path(root).resolve(), base)
    forms = _charged_forms(directory)
    picks = {r["ID"]: r["Reason"] for r in _rows(directory / "Pick_Reasons.txt")}
    classes = _rhea(raw / "rhea-143/raw/rhea.rdf.gz")
    chebi = _chebi(raw / "rhea-143/raw/chebi.owl.gz", set().union(*(a["ChEBI"] for a in refs.values())))
    reverse, mnx = _mnx(raw, refs)
    report = dict(source_compounds=len(missing), metabolites=len({t["metabolite_id"] for t in missing.values()}),
                  input_sha256=inputs, scope="Generic graph evidence only, never a concrete formula repair")
    totals, contexts, reasons = defaultdict(Counter), defaultdict(Counter), defaultdict(Counter)
    restored = []
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "sources"
        stage.mkdir()
        with (stage / "reference_evidence.tsv").open("w", newline="") as audit, \
                (stage / "compound_evidence.tsv").open("w", newline="") as output:
            writer = csv.writer(audit, delimiter="\t", lineterminator="\n")
            writer.writerow(["compound_id", "authority", "accession", "reference", "formula",
                             "charge", "smiles", "status"])
            data = None
            for cid, row in sorted(missing.items()):
                values, checks = _inspect(row, refs[cid], picks, classes, forms, chebi, reverse, mnx)
                if data is None:
                    data = csv.DictWriter(output, values.keys(), delimiter="\t", lineterminator="\n")
                    data.writeheader()
                data.writerow(values)
                writer.writerows((cid, *check) for check in checks)
                totals[row["kind"]][values["outcome"]] += 1
                contexts[row["kind"]][values["context"]] += 1
                reasons[row["kind"]][values["source_pick"]] += 1
                if values["recovered_smiles"]:
                    restored.append(cid)
        report.update(outcomes=dict(totals), context=dict(contexts), pick_reasons=dict(reasons),
                      restored_generic_graphs=restored,
                      output_sha256={p.name: file_sha256(p) for p in sorted(stage.glob("*.tsv"))})
        (stage / "summary.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
        stage.rename(out)
    return report
