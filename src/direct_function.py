"""Deterministic B2b decisions from archived per-tool evidence, not target GPRs."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
import pickle
import re
import tempfile
import xml.etree.ElementTree as ET

import pandas as pd
from Bio import SeqIO

from src.ec_specificity import file_digest, gene_id, SOURCE_WEIGHTS


TOOLS = tuple(SOURCE_WEIGHTS)
EC = re.compile(r"[1-7]\.\d+\.\d+\.\d+")
RHEA = "http://rdf.rhea-db.org/"
RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
SUBCLASS = "{http://www.w3.org/2000/01/rdf-schema#}subClassOf"
POLICY = "direct-function-v1"


@dataclass(frozen=True)
class Catalogue:
    ec: dict
    kegg: dict
    external: dict
    approved: set
    generic: dict
    hashes: dict

    @classmethod
    def load(cls, root):
        root = Path(root)
        rdf, kegg, protein, generic = (
            root / "rhea/rhea.rdf", root / "data_available/rhea2kegg_reaction.tsv",
            root / "rhea/rhea2uniprot_sprot.tsv", root / "data_available/general2specific.pkl",
        )
        # The Rhea RDF/XML dump can repeat a subject across descriptions.
        # Index all master reactions, including excluded competitors, without LIMIT.
        ec, masters, approved = defaultdict(set), set(), set()
        stream = ET.iterparse(rdf, events=("start", "end"))
        _, top = next(stream)
        for event, node in stream:
            if event != "end" or node.tag != RDF + "Description":
                continue
            subject = node.get(RDF + "about", "").removeprefix(RHEA)
            if subject.isdigit():
                for term in node:
                    uri = term.get(RDF + "resource", "")
                    if term.tag == SUBCLASS and uri == RHEA + "Reaction":
                        masters.add(subject)
                    elif term.tag == f"{{{RHEA}}}status" and uri == RHEA + "Approved":
                        approved.add(subject)
                    elif term.tag == f"{{{RHEA}}}ec":
                        ec[uri.rsplit("/", 1)[-1]].add(subject)
            top.clear()

        def mappings(path):
            table = defaultdict(set)
            with path.open(encoding="utf-8") as handle:
                for record in csv.DictReader(handle, delimiter="\t"):
                    master = record["MASTER_ID"]
                    if not master.isdigit() or not record["ID"]:
                        raise ValueError(f"Invalid cross-reference in {path}")
                    table[record["ID"]].add(master)
            return table

        # Trusted bundled legacy resource; not loaded from the target work directory.
        with generic.open("rb") as f:
            children = {str(k): set(map(str, v)) for k, v in pickle.load(f).items()}
        ec_index = {k: ids & masters for k, ids in ec.items() if ids & masters}
        if not ec_index or not approved & masters:
            raise ValueError("Empty Rhea master/EC index; verify the release format")
        return cls(ec_index, mappings(kegg), mappings(protein), approved & masters, children,
                   {p.name: file_digest(p) for p in (rdf, kegg, protein, generic)})


@dataclass(frozen=True, order=True)
class Evidence:
    source: str
    kind: str
    identifier: str
    raw: str = ""


def decide(gene, assertions, catalogue):
    """A broad assertion may support one uniquely anchored reaction, never all its leaves."""
    domains = {}
    anchors = set()
    unmapped = []
    for claim in sorted(set(assertions)):
        lookup = getattr(catalogue, claim.kind)
        masters = lookup.get(claim.identifier, set())
        if not masters:
            unmapped.append(claim)
            continue
        # An unknown or empty generic domain must not collapse to a unique leaf.
        domain = set()
        expandable = False
        for rid in masters:
            if rid in catalogue.generic:
                expandable = True
                domain.update(catalogue.generic[rid] or {rid})
            else:
                domain.add(rid)
        domains[claim] = domain
        if not expandable and len(domain) == 1:
            anchors.update(domain)

    assignments = defaultdict(list)
    for claim, domain in domains.items():
        matched = anchors & domain
        if len(matched) == 1:
            assignments[next(iter(matched))].append(claim)
        else:
            # Record ambiguous support, but do not turn it into votes.
            unmapped.append(claim)
    rows = []
    for rid, claims in sorted(assignments.items()):
        sources = sorted({x.source for x in claims})
        weight = round(sum(SOURCE_WEIGHTS[x] for x in sources), 1)
        if rid in catalogue.generic or rid not in catalogue.approved:
            reason = "not_approved_concrete_master"
        elif weight < 0.4:
            reason = "insufficient_support"
        else:
            reason = "specific_consensus"
        rows.append(dict(gene_id=gene, rhea=rid,
                         decision="accept" if reason == "specific_consensus" else "reject",
                         reason=reason, sources=sources, weight=weight,
                         external_ids=sorted({x.identifier for x in claims if x.kind == "external"}),
                         evidence=[vars(c) for c in claims]))
    rejected = [dict(**vars(c), reason="ambiguous" if c in domains else "unmapped",
                     competing_rhea=sorted(domains.get(c, ()))) for c in unmapped]
    return rows, rejected


def _fasta(path):
    sequences = {}
    for entry in SeqIO.parse(path, "fasta"):
        gene = gene_id(entry.id)
        if not gene or gene in sequences or not entry.seq:
            raise ValueError(f"Missing or repeated protein in {path}: {entry.id}")
        sequences[gene] = str(entry.seq)
    return sequences


def _collect(work, name, disabled):
    fasta = work / f"{name}.fasta"
    subset = work / f"{name}_homoleft.fasta"
    paths = {
        "clean": work / f"{name}_homoleft_maxsep.csv",
        "deepec": work / f"{name}_deepec_result/DeepECv2_result.txt",
        "eggnog": work / f"eggec2{name}.xlsx",
        "plmsearch": work / f"{name}_rheaid_plmsearch.xlsx",
    }
    targets, left = _fasta(fasta), _fasta(subset)
    if not targets or any(targets.get(g) != seq for g, seq in left.items()):
        raise ValueError("Empty input or submitted proteins do not match the target FASTA")
    if not left:
        marker = work / "nonhomolog_worklist.json"
        empty = json.loads(marker.read_text())
        if (empty.get("inference") != "no_target_proteins" or
                empty.get("input_proteins") != len(targets) or
                empty.get("matched_proteins") != len(targets) or
                empty.get("nonhomolog_proteins") != 0):
            raise ValueError("Unverified empty tool worklist")
        disabled = set(TOOLS)
    hashes = {fasta.name: file_digest(fasta), subset.name: file_digest(subset)}
    if not left:
        hashes[marker.name] = file_digest(marker)
    for tool, path in paths.items():
        if tool not in disabled:
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError(f"{tool} failed: missing/empty required result {path}")
            hashes[path.name] = file_digest(path)

    # Both eggNOG and PLM query the full FASTA. Only eggNOG's export is
    # restricted to homoleft, so its input and output ID spaces differ.
    calls = defaultdict(set)
    seen = defaultdict(set)
    filtered = defaultdict(set)

    def target(value, source):
        gene = gene_id(value)
        if gene not in (targets if source == "plmsearch" else left):
            raise ValueError(f"{source}: unknown target {value!r}")
        seen[source].add(gene)
        return gene

    if "clean" not in disabled:
        with paths["clean"].open() as handle:
            for record in csv.reader(handle):
                if not record:
                    continue
                gene = target(record[0], "clean")
                for value in record[1:]:
                    code, score = value.removeprefix("EC:").split("/")
                    if not math.isfinite(float(score)):
                        raise ValueError(f"Invalid CLEAN score for {gene}")
                    if EC.fullmatch(code) and float(score) > 0.7:
                        calls[gene].add(Evidence("clean", "ec", code, value))
                    else:
                        filtered[gene].add("clean")

    if "deepec" not in disabled:
        with paths["deepec"].open() as handle:
            rows = csv.reader(handle, delimiter="\t")
            if next(rows, None) not in (["sequence_ID", "prediction"], ["sequence_ID", "EC"]):
                raise ValueError("Invalid DeepEC result header")
            for identifier, prediction in rows:
                gene = target(identifier, "deepec")
                for value in prediction.split(";"):
                    code = value.removeprefix("EC:")
                    if EC.fullmatch(code):
                        calls[gene].add(Evidence("deepec", "ec", code))
                    elif code not in {"None", "-", ""}:
                        filtered[gene].add("deepec")

    for tool in ("clean", "deepec"):
        if tool not in disabled and seen[tool] != left.keys():
            raise ValueError(f"{tool} failed: incomplete results for the submitted FASTA")

    if "eggnog" not in disabled:
        tab = pd.read_excel(paths["eggnog"], dtype=str, keep_default_na=False)
        cols = [k for k in tab if not str(k).startswith("Unnamed:") and k not in {"Rec", "EC"}]
        if len(cols) != 1 or "Rec" not in tab:
            raise ValueError("Invalid eggNOG result columns")
        for identifier, rec in zip(tab[cols[0]], tab["Rec"]):
            gene = target(identifier, "eggnog")
            for code in rec.split(","):
                if re.fullmatch(r"R\d{5}", code.strip()):
                    calls[gene].add(Evidence("eggnog", "kegg", code.strip()))
                elif code.strip() not in {"", "-"}:
                    filtered[gene].add("eggnog")

    if "plmsearch" not in disabled:
        tab = pd.read_excel(paths["plmsearch"], dtype=str, keep_default_na=False)
        for query, accession, raw in tab[["Query", "ID", "Rhea_id"]].itertuples(index=False, name=None):
            gene = target(query, "plmsearch")
            if not accession:
                raise ValueError(f"Missing PLM external accession for {gene}")
            calls[gene].add(Evidence("plmsearch", "external", accession, raw))
    return targets, left, calls, filtered, hashes, disabled


def _tool_states(gene, left, evidence, filtered, off):
    has_hit = {claim.source for claim in evidence}
    states = {}
    for tool in TOOLS:
        if tool in off:
            status = "not_run"
        elif gene not in left and tool == "eggnog":
            status = "outside_export_subset"
        elif gene not in left and tool in ("clean", "deepec"):
            status = "not_submitted"
        elif tool in has_hit:
            status = "evidence"
        elif tool in filtered:
            status = "filtered"
        else:
            status = "no_hit"
        states[tool] = status
    return states


def _compare(path, accepted):
    frame = pd.read_excel(path, dtype=str, keep_default_na=False)
    old = {(g, r) for r, rule in zip(frame["rhea"], frame["reaction"])
           for g in rule.split(" or ") if g}
    return dict(legacy=len(old), retained=len(old & accepted), removed=len(old - accepted),
                added=len(accepted - old), legacy_sha256=file_digest(path))


def run_direct_function(name, *, work_dir, resource_root, output_dir, compare_legacy=False,
                        disabled=(), catalogue=None):
    """Consume a completed tool stage. A missing required artifact fails the run."""
    work, out = Path(work_dir), Path(output_dir)
    if Path(name).name != name or name in ("", ".", ".."):
        raise ValueError("Expected a run name, not a path")
    if set(disabled) - set(TOOLS) or set(disabled) == set(TOOLS):
        raise ValueError("Invalid disabled tool set")
    if out.exists():
        raise FileExistsError(f"Use a new output directory: {out}")
    targets, left, calls, filtered, hashes, off = _collect(work, name, set(disabled))
    catalogue = catalogue or Catalogue.load(resource_root)
    counts = {tool: Counter() for tool in TOOLS}
    reasons, rejected, accepted = Counter(), Counter(), set()
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        folder = Path(tmp)
        with (folder / "decisions.jsonl").open("w") as rxn, (folder / "protein_status.jsonl").open("w") as proteins:
            for gene in sorted(targets):
                evidence = calls[gene]
                rows, unused = decide(gene, evidence, catalogue)
                states = _tool_states(gene, left, evidence, filtered[gene], off)
                for tool, status in states.items():
                    counts[tool][status] += 1
                selected = []
                for row in rows:
                    reasons[row["reason"]] += 1
                    if row["decision"] == "accept":
                        selected.append(row["rhea"])
                        accepted.add((gene, row["rhea"]))
                    rxn.write(json.dumps(row, sort_keys=True) + "\n")
                rejected.update(u["reason"] for u in unused)
                protein = dict(gene_id=gene, tools=states, accepted_rhea=selected, rejected_evidence=unused,
                               decision="accept" if selected else "reject")
                proteins.write(json.dumps(protein, sort_keys=True) + "\n")

        report = dict(policy=POLICY, run=name, targets=len(targets), submitted_subset=len(left),
                      accepted=len(accepted), tools=counts, decisions=reasons,
                      rejected_evidence=rejected, inputs=hashes, resources=catalogue.hashes)
        if compare_legacy:
            report["comparison"] = _compare(work / f"{name}gpr_score.xlsx", accepted)
        (folder / "summary.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        folder.rename(out)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--name", required=True)
    parser.add_argument("--work-dir", required=True, type=Path)
    parser.add_argument("--resource-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--compare-legacy", action="store_true")
    parser.add_argument("--disable", action="append", choices=TOOLS, default=[])
    args = parser.parse_args()
    print(json.dumps(run_direct_function(args.name, work_dir=args.work_dir, resource_root=args.resource_root,
                                         output_dir=args.output_dir, compare_legacy=args.compare_legacy,
                                         disabled=args.disable)))


if __name__ == "__main__":
    main()
