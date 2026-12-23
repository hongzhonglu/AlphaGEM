"""Exploratory NC650 scoring: report molecular evidence, never a reaction call."""

from collections import Counter, defaultdict
import csv
import json
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition, _molecule
from .agd_expand_sides import _currency
from .agd_leaf import load_leaf_policy
from .agd_routes import _FIELDS, _SIDES, _read_sides
from .agd_union_interface import _UNLABELLED, open_handoff_index
from .ec_handoff import _write
from .ec_specificity import file_digest
from .ezs650_inputs import read_inputs
from .ezs650_protein import STRIDE, WINDOW
from .ezs650_pairs import MolecularBatch, PAIR_FIELDS, research_sequence, write_table
from .ezs_nc_data import canonical_smiles

# No implicit relaxation of transport, scope, missing-EC or chemical identity exclusions.
_ROUTES = {"retrieved", "one_side", "same_ec_child", "ligand_only", "no_ligand",
           "not_ez_ready", "explicit_replay"}
_DRAWING_ONLY = {"unspecified_stereo", "unsupported_substrate_element"}
_SKIP = {"CHEBI:15377", "CHEBI:15378"}


def _explicit(path):
    """A deliberately separate input, never mixed into the automated EC pipeline."""
    sequences, routes = {}, []
    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        if reader.fieldnames != ["gene_id", "sequence", "reaction_id"]:
            raise ValueError("Expected gene_id, sequence, reaction_id TSV")
        for row in reader:
            gene, rid = row["gene_id"], row["reaction_id"]
            if (None in row or None in row.values() or not gene.strip() or not rid.strip()
                    or (gene, rid) in seen):
                raise ValueError("Missing or repeated explicit target")
            seq = research_sequence(row["sequence"])
            if sequences.setdefault(gene, seq) != seq:
                raise ValueError(f"Conflicting sequences for {gene}")
            seen.add((gene, rid))
            routes.append(dict.fromkeys(_FIELDS, "") | dict(
                gene_id=gene, reaction_id=rid, route="explicit_replay",
                result="explicit_replay", direction_source="none"))
    if not routes:
        raise ValueError("No explicit targets")
    return routes, sequences, {}, {"targets_sha256": file_digest(path)}


def _fallback_drawing(db, mid, reason, graph):
    """Use a source graph as a diagnostic only. Never resolve identity by formula."""
    if reason not in {"isotope_map_or_radical", "missing_smiles"}:
        return None
    row = db.execute("SELECT formula,charge,annotations FROM agd.metabolite WHERE id=?", (mid,)).fetchone()
    if not row:
        return None
    formula, charge, annotations = row
    source = reason
    if reason == "missing_smiles":
        data = json.loads(annotations)
        rep = data.get("representative_legacy_id")
        refs = data.get("source_members", {}).get(rep, {}).get("cross_references", {})
        codes = refs.get("seed.compound", [])
        if not isinstance(codes, list) or len(codes) != 1:
            return None
        packet = db.execute("SELECT packet FROM agd.annotation_molecule "
                            "WHERE source='ModelSEED' AND accession=?", (codes[0],)).fetchone()
        if not packet:
            return None
        item = json.loads(packet[0])
        if (item.get("source") != "ModelSEED" or item.get("id") != codes[0] or item.get("obsolete")
                or item.get("structure_source") != "publisher" or item.get("charge") != charge
                or _composition(item.get("formula")) != _composition(formula)):
            return None
        source = "ModelSEED:" + codes[0]
        graph = item.get("smiles")
    mol, _ = _molecule(graph)
    if (mol is None or not 2 <= mol.GetNumAtoms() <= 280 or Chem.GetFormalCharge(mol) != charge
            or any(a.GetIsotope() or a.GetAtomMapNum() for a in mol.GetAtoms())):
        return None
    actual = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    if not _composition(formula) or _composition(actual) != _composition(formula):
        return None
    if reason == "missing_smiles":
        if item.get("inchikey") != Chem.MolToInchiKey(mol):
            source += ":key_unconfirmed"
    elif any(a.GetNumRadicalElectrons() and a.GetSymbol() != "Mg" for a in mol.GetAtoms()):
        return None
    return canonical_smiles(graph), "drawing_only", source


def _drawings(sides, forms, graphs, db):
    """Keep the current graph's original stereochemical uncertainty, never invent an isomer."""
    regular, diagnostic = {}, {}
    complete = set()
    for sign in _SIDES:
        detail = sides[sign]["detail"]
        for mid, graph in detail["graphs"].items():
            regular[sign, mid] = (canonical_smiles(graph), "participant", "")
        for mid, code in detail["excluded"].items():
            if code not in _SKIP:
                regular[sign, mid] = (forms[code], "currency", code)
        if not detail["missing"] and any(s == sign for s, _ in regular):
            complete.add(sign)
        for mid, reason in detail["missing"].items():
            if reason in _DRAWING_ONLY:
                mol, _ = _molecule(graphs.get(mid))
                if mol is not None and 2 <= mol.GetNumAtoms() <= 280:
                    diagnostic[sign, mid] = (canonical_smiles(graphs[mid]), "drawing_only", reason)
    if not regular and not diagnostic:
        for sign in _SIDES:
            for mid, reason in sides[sign]["detail"]["missing"].items():
                drawing = _fallback_drawing(db, mid, reason, graphs.get(mid))
                if drawing:
                    diagnostic[sign, mid] = drawing
    return regular or diagnostic, complete


def _catalogue(index, wanted, prepared, audit):
    with open_handoff_index(index) as db, rdBase.BlockLogs():
        meta = dict(db.execute("SELECT key,value FROM meta"))
        if meta.get("release") != _UNLABELLED:
            raise ValueError("Expected R36 for NC650 research")
        hashes = dict(index_sha256=file_digest(index), agd_sha256=meta["agd_sha256"])
        if "handoff_inputs" in audit and any(audit["handoff_inputs"][k] != v for k, v in hashes.items()):
            raise ValueError("Prepared EC handoff uses another AGD release")
        sides = _read_sides(db, wanted)
        if any(sides[rid] != material for rid, material in prepared.items()):
            raise ValueError("Prepared side materials disagree with R36")
        graphs = dict(db.execute("SELECT id,smiles FROM agd.acid_active_compound"))
        forms = {code: canonical_smiles(graph) for (graph, _, _), code in _currency(db).items()
                 if code not in _SKIP}
        designs = {rid: _drawings(pair, forms, graphs, db) for rid, pair in sides.items()}
        policy = load_leaf_policy(db)
    return sides, designs, hashes, policy


def _collect(routes, sequences, designs):
    targets = defaultdict(set)
    for row in routes:
        if row["route"] in _ROUTES:
            key = row["gene_id"], row["reaction_id"]
            targets[key].add(row["ec"])
    proteins = {gene: research_sequence(sequences[gene]) for gene, _ in targets}
    batch, links = MolecularBatch(), {}
    for gene, rid in sorted(targets):
        molecules, _ = designs[rid]
        links[gene, rid] = {position: batch.add(proteins[gene], smiles)
                            for position, (smiles, _, _) in molecules.items()}
    return targets, proteins, batch, links


def score_research(directory, output, ensemble, cache, resources, index, explicit=None):
    """Private staging only. The caller publishes after checks and joins succeed."""
    if (directory is None) == (explicit is None):
        raise ValueError("Select exactly one research source")
    routes, sequences, materials, audit = (_explicit(explicit) if explicit else read_inputs(directory))
    wanted = {r["reaction_id"] for r in routes if r["route"] in _ROUTES}
    sides, designs, hashes, policy = _catalogue(index, wanted, materials, audit)
    targets, proteins, batch, links = _collect(routes, sequences, designs)
    scores = batch.score(ensemble, cache, resources)
    means = {row[0]: row[-2] for row in scores}
    write_table(output / "nc650_pairs.tsv", PAIR_FIELDS, scores)
    results, reactions, excluded, side_rows = {}, [], [], []
    exclusions = Counter()
    counts = Counter()
    for (gene, rid), lookup in links.items():
        molecules, complete = designs[rid]
        ecs = ";".join(sorted(targets[gene, rid]))
        ids = sorted(set(lookup.values()))
        roles = {role for _, role, _ in molecules.values()}
        if not ids:
            result = "no_encodable_molecule"
        elif "drawing_only" in roles:
            result = "drawing_only"
        elif not complete:
            result = "partial_only"
        else:
            result = "complete_side"
        results[gene, rid] = result
        counts[result] += 1
        row = (gene, rid, ecs, result, len(proteins[gene]), len(proteins[gene]) > WINDOW,
               len(complete), roles == {"currency"}, len(ids),
               sum(means[k] for k in ids) / len(ids) if ids else "")
        reason = policy.reason(rid)
        if reason:
            excluded.append((*row, reason))
            exclusions[reason] += 1
        else:
            reactions.append(row)
        for sign in _SIDES:
            material = sides[rid][sign]
            detail = material["detail"]
            mapped = {mid: dict(pair_id=pid, role=molecules[s, mid][1], source=molecules[s, mid][2])
                      for (s, mid), pid in lookup.items() if s == sign}
            side_rows.append((gene, rid, ecs, sign, material["status"], sign in complete,
                              json.dumps(mapped, sort_keys=True), json.dumps(detail["missing"], sort_keys=True),
                              json.dumps(detail["excluded"], sort_keys=True)))
    fields = ("gene_id", "reaction_id", "ecs", "readout", "residues", "windowed", "usable_sides",
              "currency_only", "n_pairs", "pair_mean")
    write_table(output / "nc650_reactions.tsv", fields, reactions)
    write_table(output / "nc650_excluded.tsv", (*fields, "reason"), excluded)
    write_table(output / "nc650_sides.tsv",
           ("gene_id", "reaction_id", "ecs", "side", "original_status", "complete",
            "molecules", "missing", "currency"), side_rows)
    outcomes = Counter()

    def annotated():
        for row in routes:
            result = (results[row["gene_id"], row["reaction_id"]] if row["route"] in _ROUTES
                      else "excluded_" + row["route"])
            outcomes[result] += 1
            reason = policy.reason(row["reaction_id"]) if row["route"] in _ROUTES else result
            yield [row[k] for k in _FIELDS] + [result, reason]

    write_table(output / "nc650_routes.tsv", (*_FIELDS, "nc650_result", "reaction_exclusion"), annotated())
    report = dict(
        schema="alphagem-nc650-research-r36-v2",
        source="explicit_replay" if explicit else "ec_handoff",
        status="nothing_to_score" if not targets else
               "incomplete" if counts["no_encodable_molecule"] else "scored",
        inference_run=bool(scores), model=ensemble.metadata, inputs=audit, reference=hashes,
        direction_inferred=False, model_write=False, unique_pairs=len(scores),
        window=WINDOW, max_stride=STRIDE, windowed_genes=sum(len(s) > WINDOW for s in proteins.values()),
        gene_reactions_examined=len(targets),
        leaf_policy=policy.metadata, leaf_gene_reactions=len(reactions),
        leaf_gene_reactions_scored=sum(row[-1] != "" for row in reactions),
        excluded_gene_reactions=dict(exclusions),
        gene_reactions_scored=len(targets) - counts["no_encodable_molecule"],
        route_counts=dict(outcomes), readouts=dict(counts),
        sha256={path.name: file_digest(path) for path in output.glob("nc650_*.tsv")})
    _write(output / "nc650_report.json", report)
    return report
