"""Produce homolog pairs from current PLM/BLAST tables or audit archived transfer.

No re-search, fitting, or phenotype labels. The historical homolog matrix is
used *only* as a regression check. GPR eligibility here means that distinct
targets can cover a complete Boolean route; it does not assert catalysis.
"""

import argparse
import ast
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import SeqIO
import cobra
import pandas as pd
import yaml

from .plmsearch_pipeline import PlmsearchSettings, file_sha256, fraction, percent
from .reference_mapping import load_reference_loci
from .solver_config import add_solver_arguments, ensure_solver, select_solver


def _protein(text):
    token = text.split()[0]
    return token.split("|")[1] if "|" in token else token


def _number(raw):
    value = float(raw)
    if not math.isfinite(value) or value < 0:
        raise ValueError(f"Invalid score: {raw}")
    return value


def _hit_table(path, required):
    with path.open(newline="") as stream:
        rows = csv.DictReader(stream)
        if not required.issubset(rows.fieldnames or []):
            raise ValueError(f"Incomplete hit table: {path}")
        for row in rows:
            if None in row or any(not (row[k] or "").strip() for k in required):
                raise ValueError(f"Incomplete hit at {path}:{rows.line_num}")
            yield row


def _best_hits(rows, minimum):
    """Preserve first-maximum tie semantics of cov_filter.bbh_analysis."""
    best = {}
    for row in rows:
        gene = row["gene"]
        score = percent(row["PID"])
        if _number(row["COV"]) >= minimum and (gene not in best or score > best[gene][0]):
            best[gene] = (score, row["subject"])
    return best


def decide_pairs(plm, aligned, forward, reverse, loci, targets, settings):
    """Combine eligible sources by locus/target; never pool distinct targets."""
    evidence = {}

    def pair(locus, target, accession):
        if target not in targets:
            raise ValueError(f"Foreign target protein: {target}")
        key = (locus or "", target, "" if locus else accession)
        return evidence.setdefault(key, {
            "reference_gene": locus, "target_gene": target, "accessions": set(),
            "support": [], "plm": {}, "best_hit": {},
        })

    with plm.open() as stream:
        for line in stream:
            query, protein, score = line.rstrip().split("\t")
            accession = _protein(protein)
            item = pair(loci[accession], _protein(query), accession)
            item["accessions"].add(accession)
            source = item["plm"]
            source[accession] = max(source.get(accession, 0), fraction(score))

    pair_fields = {"Gene1", "Gene2", "Identity", "COV1", "COV2", "E-value", "Score"}
    for row in _hit_table(aligned, pair_fields):
        key = row["Gene1"], row["Gene2"], ""
        if key not in evidence or not evidence[key]["plm"]:
            raise ValueError(f"Pair alignment without PLM hit: {key[:2]}")
        item = evidence[key]
        alignment = dict(identity=percent(row["Identity"]), ref_coverage=_number(row["COV1"]),
                         target_coverage=_number(row["COV2"]), e_value=_number(row["E-value"]),
                         bit_score=_number(row["Score"]))
        if item.setdefault("alignment", alignment) != alignment:
            raise ValueError(f"Conflicting alignments for the same locus: {key[:2]}")

    best_fields = {"gene", "subject", "PID", "COV", "eVal", "bitScore"}
    hits = list(_hit_table(forward, best_fields))
    best = _best_hits(hits, settings.bbh_coverage)

    def reverse_hits():
        for row in _hit_table(reverse, best_fields):
            if row["gene"] not in loci or row["subject"] not in targets:
                raise ValueError(f"Foreign reverse hit: {row['gene']}, {row['subject']}")
            yield row

    back = _best_hits(reverse_hits(), settings.bbh_coverage)
    for hit in hits:
        target, accession = hit["gene"], hit["subject"]
        locus = loci[accession]
        item = pair(locus, target, accession)
        item["accessions"].add(accession)
        pid, cov = percent(hit["PID"]), _number(hit["COV"])
        reciprocal = accession in back and back[accession][1] == target
        if not locus:
            reason = "unmapped_reference"
        elif cov < settings.bbh_coverage:
            reason = "forward_coverage"
        elif best[target] != (pid, accession):
            reason = "not_best_hit"
        elif accession not in back:
            reason = "no_reverse_hit_passing_coverage"
        elif settings.bbh_direction == "bidirect" and not reciprocal:
            reason = "not_reciprocal"
        elif pid <= settings.bbh_identity:
            reason = "identity"
        else:
            reason = "accepted"
        # Multiple HSPs for one accession are observations, not extra votes.
        rank = (reason == "accepted", cov >= settings.bbh_coverage, pid, cov)
        previous = item["best_hit"].get(accession)
        if previous is None or rank > previous[0]:
            item["best_hit"][accession] = (rank, dict(
                identity=pid, coverage=cov, reciprocal=reciprocal,
                reverse_best=back[accession][1] if accession in back else None,
                e_value=_number(hit["eVal"]), bit_score=_number(hit["bitScore"]), reason=reason,
            ))

    for key in sorted(evidence):
        item = evidence[key]
        item["accessions"] = sorted(item["accessions"])
        item["best_hit"] = {k: v[1] for k, v in item["best_hit"].items()}
        if any(r["reason"] == "accepted" for r in item["best_hit"].values()):
            item["support"].append("best_hit")
        if item["plm"]:
            a = item.get("alignment")
            if not item["reference_gene"]:
                reason = "unmapped_reference"
            elif max(item["plm"].values()) <= settings.threshold:
                reason = "plm_threshold"
            elif not a:
                reason = "no_paired_alignment"
            elif min(a["ref_coverage"], a["target_coverage"]) <= settings.coverage:
                reason = "pair_coverage"
            elif a["identity"] <= settings.identity:
                reason = "pair_identity"
            else:
                reason = "accepted"
                item["support"].append("plm_pair")
            item["plm_reason"] = reason
        item["decision"] = "accept" if item["support"] else "reject"
        yield item


def _witnesses(node, options, assignment):
    """Yield injective witnesses without distributing every AND over every OR."""
    if isinstance(node, ast.Name):
        if node.id in assignment:
            yield assignment
        else:
            for target in options[node.id]:
                if target not in assignment.values():
                    yield {**assignment, node.id: target}
    elif isinstance(node, ast.BoolOp) and isinstance(node.op, ast.Or):
        for child in node.values:
            yield from _witnesses(child, options, assignment)
    elif isinstance(node, ast.BoolOp) and isinstance(node.op, ast.And):
        def extend(i, current):
            if i == len(node.values):
                yield current
            else:
                for updated in _witnesses(node.values[i], options, current):
                    yield from extend(i + 1, updated)
        yield from extend(0, assignment)
    else:
        raise ValueError(f"Unsupported GPR expression {node!r}")


def project(reaction, mapping, draft):
    options = {g: sorted(mapping.get(g, ())) for g in sorted(reaction.gpr.genes)}
    missing = [g for g in options if not options[g]]
    witness = None
    if not options:
        status = "no_gpr"
    elif not reaction.gpr.eval(set(missing)):
        status = "missing_required_roles"
    else:
        witness = next(_witnesses(reaction.gpr.body, options, {}), None)
        status = "covered" if witness else "target_reused_across_roles"
    if reaction.id in draft:
        migration = "transferred"
    elif reaction.bounds == (0, 0):
        migration = "omitted_closed_in_reference"
    elif status in {"missing_required_roles", "target_reused_across_roles"}:
        migration = "omitted_incomplete_roles"
    else:
        migration = "omitted_despite_coverage" if options else "omitted_non_gene_reaction"
    return dict(
        reaction_id=reaction.id, reference_gpr=reaction.gene_reaction_rule,
        terms={m.id: {"coefficient": c, "compartment": m.compartment}
               for m, c in reaction.metabolites.items()},
        bounds=reaction.bounds, mapped_targets=options, unmapped_genes=missing,
        support=status, witness=witness, in_draft=reaction.id in draft, migration=migration,
        draft_gpr=draft.get(reaction.id),
    )


def _draft_gprs(path):
    # Read only the data representation of a COBRA YAML draft, never solve it.
    with path.open("rb") as stream:
        data = dict(yaml.load(stream, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader)))
    rules = {}
    for raw in data["reactions"]:
        row = dict(raw)
        if row["id"] in rules:
            raise ValueError(f"Duplicate reaction in {path}: {row['id']}")
        rules[row["id"]] = row["gene_reaction_rule"]
    return rules


@lru_cache(maxsize=5)
def _template(path, digest):
    # Cache by content, not the potentially mutable template filename alone.
    ensure_solver()
    return cobra.io.read_sbml_model(str(path))


def _write_json(stream, row):
    stream.write(json.dumps(row, allow_nan=False, sort_keys=True) + "\n")


def produce_matrix(work_dir, ref, settings, output_dir, *, resource_root="."):
    """Screen this search alone. No previous matrix, draft, manifest or model is read."""
    work, output = Path(work_dir), Path(output_dir)
    name = work.name
    if not ref or Path(ref).name != ref:
        raise ValueError("Invalid reference name")
    if output.exists():
        raise FileExistsError(output)
    for x in (settings.threshold, settings.coverage, settings.bbh_coverage):
        fraction(x)
    for x in (settings.identity, settings.bbh_identity):
        percent(x)
    if settings.bbh_direction not in {"direct", "bidirect"}:
        raise ValueError("Unknown best hit direction")

    fasta = work / f"{name}.fasta"
    loci_table = Path(resource_root) / "data_available" / f"{ref}.xlsx"
    inputs = [work / f"{name}_ss_predictor_filter{settings.threshold}",
              work / f"{name}_ss_{settings.threshold}_blast_results.csv",
              work / "bbh_cov.csv", work / "bbh2_cov.csv"]
    hashes = {str(path): file_sha256(path) for path in [fasta, loci_table, *inputs]}
    output.parent.mkdir(parents=True, exist_ok=True)

    target_list = []
    for record in SeqIO.parse(fasta, "fasta"):
        if not record.seq or not record.id or not _protein(record.id):
            raise ValueError("Missing target sequence or identifier")
        target_list.append(_protein(record.id))
    targets = set(target_list)
    if len(target_list) != len(targets) or not targets:
        raise ValueError("Duplicate or missing target IDs")
    loci = load_reference_loci(ref, resource_root=resource_root)

    support = Counter()
    accepted = []
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp)
        with (stage / "pairs.jsonl").open("w") as stream:
            for pair in decide_pairs(*inputs, loci, targets, settings):
                support["+".join(pair["support"]) or "rejected"] += 1
                if pair["support"]:
                    accepted.append((pair["reference_gene"], pair["target_gene"]))
                _write_json(stream, pair)
        matrix = stage / f"matrix_homolog{name}.xlsx"
        pd.DataFrame(accepted, columns=[0, 1]).to_excel(matrix)
        result = dict(pair_sources=dict(support), merged_pairs=len(accepted),
                      reference_genes=len({r for r, _ in accepted}),
                      target_genes=len({t for _, t in accepted}), inputs=hashes,
                      outputs={path.name: file_sha256(path) for path in stage.iterdir()})
        stage.rename(output)
    return result


def adjudicate(work_dir, reference_model, output_dir, *, resource_root="."):
    """Validate and replay a completed search in a new directory, never in place."""
    work, template, output = map(Path, (work_dir, reference_model, output_dir))
    root = Path(resource_root)
    manifest = work / "plmsearch_parameters.json"
    info = json.loads(manifest.read_text())
    name, ref = info["name"], info["reference"]
    if name != work.name or not ref or Path(ref).name != ref or info["status"] != "completed":
        raise ValueError("Expected completed PLM manifest for this workspace")
    settings = PlmsearchSettings(**info["parameters"])
    matrix = work / f"matrix_homolog{name}.xlsx"
    draft_path = work / f"model2{name}.yml"
    hashes = {str(path): file_sha256(path) for path in [manifest, template, matrix, draft_path]}
    expected = {
        matrix: info["matrix_sha256"],
        work / f"{name}.fasta": info["input_sha256"][f"working/{name}/{name}.fasta"],
        root / f"data_available/{ref}.xlsx": info["input_sha256"][f"data_available/{ref}.xlsx"],
    }
    for path, digest in expected.items():
        if file_sha256(path) != digest:
            raise ValueError(f"Input changed since this run: {path}")
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    reactions = Counter()
    migration = Counter()
    mapping = defaultdict(set)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "replay"
        result = produce_matrix(work, ref, settings, stage, resource_root=root)
        hashes.update(result["inputs"])
        for filename, expected_hash in info.get("search_tables_sha256", {}).items():
            if hashes[str(work / filename)] != expected_hash:
                raise ValueError(f"Input changed since this run: {filename}")
        fresh = pd.read_excel(stage / matrix.name, dtype=str, keep_default_na=False)
        accepted = set(fresh[[0, 1]].itertuples(index=False, name=None))
        old = pd.read_excel(matrix, dtype=str, keep_default_na=False)
        expected = set(old[[0, 1]].itertuples(index=False, name=None))
        if accepted != expected:
            raise ValueError(f"Evidence mismatch: {len(expected - accepted)} missing; "
                             f"{len(accepted - expected)} new")
        for locus, target in accepted:
            mapping[locus].add(target)
        draft = _draft_gprs(draft_path)
        model = _template(template.resolve(), hashes[str(template)])
        if not draft or not set(draft) <= set(model.reactions.list_attr("id")):
            raise ValueError("Draft reactions do not match reference")

        with (stage / "reactions.jsonl").open("w") as stream:
            for reaction in model.reactions:
                row = project(reaction, mapping, draft)
                label = "in_draft" if row["in_draft"] else "omitted"
                reactions[f"{row['support']}:{label}"] += 1
                migration[row["migration"]] += 1
                _write_json(stream, row)
        result.update(name=name, reference=ref, template_id=model.id,
                      matrix_pair_set_equal=True, reactions=dict(reactions), migration=dict(migration),
                      parameters=info["parameters"], inputs=hashes,
                      outputs={path.name: file_sha256(path) for path in stage.iterdir()})
        (stage / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
        stage.rename(output)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work_dir", type=Path)
    parser.add_argument("reference_model", type=Path)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("--resource-root", type=Path, default=Path("."))
    add_solver_arguments(parser)
    args = parser.parse_args()
    select_solver(args.solver)
    result = adjudicate(args.work_dir, args.reference_model, args.output_dir,
                        resource_root=args.resource_root)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
