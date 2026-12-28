"""Combine independent EC calls before any AGD lookup or specificity model."""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell

from .ec_specificity import SOURCE_WEIGHTS, content_digest, file_digest, gene_id, read_sequences
from .eggnog_ko import ko_calls


THRESHOLD = 0.4
CLEAN_THRESHOLD = 0.7
_EC = re.compile(r"[1-7](?:\.[1-9][0-9]*){3}")
_SOURCES = ("clean", "deepec", "eggnog", "plmsearch")
_EVIDENCE = ("gene_id", "source", "raw_ec", "ec", "normalization", "source_score", "status", "weight",
             "release", "reference_count", "identical_count")
_SCORES = ("gene_id", "ec", *_SOURCES, "sources", "score", "passed")


def _probability(raw):
    score = float(raw)
    if not math.isfinite(score) or not 0 <= score <= 1:
        raise ValueError(f"Invalid tool score: {raw}")
    return score


def _tsv(path, required):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", strict=True)
        header = rows.fieldnames or []
        if len(header) != len(set(header)) or not set(required) <= set(header):
            raise ValueError(f"Missing or duplicate columns in {path}: expected {required}")
        for row in rows:
            if None in row or None in row.values():
                raise ValueError(f"Malformed {path} row {rows.line_num}")
            yield row


def _clean(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.reader(handle, strict=True):
            if not row:
                continue
            if len(row) < 2:
                raise ValueError("Missing CLEAN EC/score field")
            for call in row[1:]:
                raw, sep, score = call.strip().partition("/")
                if not sep or not raw.startswith("EC:"):
                    raise ValueError(f"Malformed CLEAN EC/score: {call}")
                yield row[0], raw, _probability(score)


def _deep(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        header = next(rows, [])
        if header not in (["sequence_ID", "EC"], ["sequence_ID", "prediction"],
                          ["sequence_ID", "prediction", "score"]):
            raise ValueError(f"Unexpected DeepEC columns: {header}")
        for row in rows:
            if len(row) != len(header):
                raise ValueError("Malformed DeepEC result row")
            score = _probability(row[2]) if len(row) == 3 else None
            for ec in re.split(r"[,;\s]+", row[1].strip()):
                yield row[0], ec, score


def _eggnog(path):
    book = load_workbook(path, read_only=True)
    try:
        rows = book.active.values
        header = next(rows, ())
        ids = [i for i, name in enumerate(header)
               if name not in (None, "EC", "Rec") and not str(name).startswith("Unnamed:")]
        if len(ids) != 1 or header.count("EC") != 1:
            raise ValueError(f"Unexpected eggNOG columns: {header}")
        for row in rows:
            if not any(value is not None for value in row):
                continue
            fields = row[header.index("EC")]
            for ec in re.split(r"[,;\s]+", str(fields or "").strip()):
                yield row[ids[0]], ec, None
    finally:
        book.close()


def _bind_plm(files, inputs, targets, reference_sha256, threshold):
    if "manifest" not in files:
        return None
    run = json.loads(files["manifest"].read_text(encoding="utf-8"))
    sequences = read_sequences(files["fasta"])
    if targets - sequences.keys():
        raise ValueError("PLMSearch target missing from FASTA")
    selected = {g: sequences[g] for g in targets}
    expected = {files[k].name: inputs[k] for k in ("plmsearch", "hits")}
    if (run.get("schema") != "plmsearch-ec-v1" or run.get("status") != "completed"
            or not run.get("release") or run.get("targets_sha256") != content_digest(selected)
            or not re.fullmatch(r"[a-f0-9]{64}", str(run.get("reference_sha256")))
            or (reference_sha256 is not None and run["reference_sha256"] != reference_sha256)
            or run.get("threshold") != threshold
            or run.get("files") != expected or run.get("counts", {}).get("targets") != len(targets)):
        raise ValueError("PLMSearch manifest, worklist or file digest mismatch")
    _probability(run["threshold"])
    return run


def _verify_archive(work, files, inputs):
    archive = json.loads(files["archive"].read_text(encoding="utf-8"))
    if archive.get("schema") != "ec-fasta-v1" or archive.get("status") != "completed":
        raise ValueError("Incomplete EC FASTA archive")
    manifest = archive.get("files", {})
    expected = {str(files[k].relative_to(work)): inputs[k]
                for k in ("fasta", "clean", "deepec", "eggnog", "egg_raw") if k in files}
    if not expected.items() <= manifest.items():
        raise ValueError("EC FASTA archive does not match tool inputs")
    for key, digest in manifest.items():
        path = (work / key).resolve(strict=True)
        if not path.is_relative_to(work.resolve()) or file_digest(path) != digest:
            raise ValueError(f"EC FASTA archive file mismatch: {key}")


def _plm(summary, hits, targets, run, external):
    """Verify aggregates against independently retained per-reference evidence."""
    release = run["release"] if run else None
    mappings = {}
    required = ("gene_id", "ec", "score", "release")
    for row in _tsv(summary, (*required, "reference_count")):
        gene, ec = row["gene_id"], row["ec"]
        if gene not in targets or (gene, ec) in mappings or not ec:
            raise ValueError(f"Unexpected or repeated PLMSearch key: {gene}, {ec}")
        release = release or row["release"]
        if not release or row["release"] != release:
            raise ValueError("Mixed or missing PLMSearch reference releases")
        count = int(row["reference_count"])
        if count < 1:
            raise ValueError("Missing PLMSearch references")
        mappings[gene, ec] = (_probability(row["score"]), count)

    references = defaultdict(set)
    maximum = defaultdict(float)
    identical = Counter()
    flags = ("same_accession", "same_model_input") if external is not None else ()
    for row in _tsv(hits, (*required, "reference_id", "identical", *flags)):
        key = row["gene_id"], row["ec"]
        ref = row["reference_id"].strip()
        if (key not in mappings or row["release"] != release or not ref
                or any(row[f] not in {"0", "1"} for f in ("identical", *flags)) or ref in references[key]):
            raise ValueError(f"Unmatched or duplicate PLMSearch reference: {key}, {ref}")
        references[key].add(ref)
        score = _probability(row["score"])
        if run and score <= run["threshold"]:
            raise ValueError("PLMSearch hit below recorded threshold")
        maximum[key] = max(maximum[key], score)
        identical[key] += int(row["identical"])
        if (external is not None and score > 0.9 and gene_id(ref) != key[0]
                and all(row[f] == "0" for f in ("identical", *flags))):
            external[key].add(gene_id(ref))
    for key, (score, count) in mappings.items():
        if len(references[key]) != count or maximum[key] != score:
            raise ValueError(f"PLMSearch aggregate disagrees with raw hits: {key}")
        yield key[0], key[1], score, release, count, identical[key]
    if run and (run["counts"].get("gene_ec") != len(mappings)
                or run["counts"].get("hit_rows") != sum(map(len, references.values()))):
        raise ValueError("PLMSearch row counts differ from manifest")


def _source_calls(files, targets, counts, run, external):
    for source, reader in (("clean", _clean), ("deepec", _deep), ("eggnog", _eggnog)):
        seen = set()
        for label, raw, score in reader(files[source]):
            if label is None or not (gene := gene_id(label)):
                raise ValueError(f"Empty gene identifier from {source}")
            if gene not in targets:
                counts["outside_worklist"][source] += 1
                continue
            seen.add(gene)
            yield gene, source, raw, score, "", "", ""
        missing = targets - seen
        if missing and source != "eggnog":
            raise ValueError(f"Missing {source} output for {len(missing)} targets: {min(missing)}")
        for gene in sorted(missing):
            yield gene, source, "", None, "", "", ""
    seen = set()
    for gene, raw, score, release, count, identical in _plm(
            files["plmsearch"], files["hits"], targets, run, external):
        seen.add(gene)
        yield gene, "plmsearch", raw, score, release, count, identical
    for gene in sorted(targets - seen):
        yield gene, "plmsearch", "", None, "", "", ""


def _canonical(raw, normalize):
    ec = raw.strip().removeprefix("EC:")
    if ec in {"", "-", "None"}:
        return "", "none", "no_ec"
    if not _EC.fullmatch(ec):
        return "", "invalid", "incomplete_or_invalid_ec"
    mapped = normalize(ec) if normalize else ec
    if isinstance(mapped, tuple):
        mapped, reason = mapped
        if not isinstance(reason, str) or not reason:
            raise ValueError("EC normalization requires a reason")
    elif mapped is None:
        reason = "unresolved"
    else:
        reason = "transferred" if mapped != ec else "unchanged"
    if mapped is None:
        return "", reason, "unresolved_ec"
    if not _EC.fullmatch(mapped):
        raise ValueError(f"Invalid EC returned by normalizer: {mapped}")
    return mapped, reason, "counted"


def _record_votes(stage, files, targets, run, normalize, counts, refresh_index):
    # Cache only within this run: normalizers are bound to an individual release.
    canonical = lru_cache(maxsize=None)(lambda raw: _canonical(raw, normalize))
    votes = defaultdict(set)
    external = defaultdict(set) if "ko" in files else None
    direct = set()
    with (stage / "protein_ec_evidence.tsv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(_EVIDENCE)
        for gene, source, raw, score, release, nref, identical in _source_calls(
                files, targets, counts, run, external):
            ec, reason, status = canonical(raw)
            if source == "eggnog" and status != "no_ec":
                direct.add(gene)
            weight = 0
            if status == "counted":
                if source == "clean" and score <= CLEAN_THRESHOLD:
                    status = "below_clean_threshold"
                elif source in votes[gene, ec]:
                    status = "duplicate_source"
                else:
                    votes[gene, ec].add(source)
                    weight = SOURCE_WEIGHTS[source]
            counts["evidence"][status] += 1
            writer.writerow((gene, source, raw, ec, reason, score, status, weight, release, nref, identical))
        if external is not None:
            # Keep the raw PLM audit intact, but join KO support on the same
            # canonical key as the votes. One accession can carry both labels.
            by_ec = defaultdict(set)
            for (gene, raw), refs in external.items():
                ec, _, status = canonical(raw)
                if status == "counted":
                    by_ec[gene, ec].update(refs)
            support = Counter({k: len(refs) for k, refs in by_ec.items()})
            counts["ko"] = Counter()
            calls = ko_calls(files, targets, canonical, direct, support,
                             stage / "eggnog_ko.tsv", counts["ko"])
            for gene, ec, ko, hits in calls:
                tools = votes[gene, ec]
                if "eggnog" in tools or "plmsearch" not in tools:
                    raise ValueError(f"KO vote inconsistent with primary sources: {gene} {ec}")
                tools.add("eggnog")
                counts["evidence"]["counted"] += 1
                writer.writerow((gene, "eggnog", "", ec, "ko_unique_current", "", "counted",
                                 SOURCE_WEIGHTS["eggnog"], ko, hits, 0))
        if refresh_index is not None:
            from .ec_refresh import refresh_calls

            existing = defaultdict(set)
            for (gene, ec), tools in votes.items():
                if "deepec" in tools:
                    existing[gene].add(ec)
            seq = read_sequences(files["fasta"])
            queries = {g: seq[g] for g in targets}
            added = refresh_calls(queries, existing, refresh_index, stage)
            for gene, ec in added:
                if (gene not in targets or existing.get(gene) or "deepec" in votes[gene, ec]
                        or canonical(ec) != (ec, "current", "counted")):
                    raise ValueError(f"Invalid DeepEC supplemental assignment: {gene} {ec}")
                votes[gene, ec].add("deepec")
                counts["evidence"]["counted"] += 1
                writer.writerow((gene, "deepec", "", ec, "alignment_consensus", "", "counted",
                                 SOURCE_WEIGHTS["deepec"], "2026_04", "", 0))
            counts["refreshed_gene_ec"] = len(added)
    return votes


def _write_scores(stage, votes):
    book = Workbook(write_only=True)
    sheet = book.create_sheet("EC")
    sheet.freeze_panes = "C2"
    sheet.append(_SCORES)
    passing = []
    with (stage / "function_scores.tsv").open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(_SCORES)
        for (gene, ec), tools in sorted(votes.items()):
            sources = [s for s in _SOURCES if s in tools]
            weights = [SOURCE_WEIGHTS[s] if s in tools else 0 for s in _SOURCES]
            score = round(sum(weights), 10)
            passed = score >= THRESHOLD
            if passed:
                passing.append(dict(gene_id=gene, ec=ec, sources=sources, score=score))
            row = [gene, ec, *weights, ";".join(sources), score, passed]
            writer.writerow(row)
            # Preserve user identifiers as strings even when Excel sees a formula.
            cell = WriteOnlyCell(sheet, value=gene)
            cell.data_type = "s"
            sheet.append([cell, *row[1:]])
    book.save(stage / "function_scores.xlsx")
    return passing


def prescore(work, plm_dir, output, *, targets, normalize=None, reference_sha256=None,
             plm_threshold=0.9, allow_unbound=False, ko_index=None, refresh_index=None):
    """Return passed (gene_id, ec, sources, score) records and publish the audit atomically.

    Inputs use a shared, explicit target set, which may be a subset of a historical
    archive. The EC-only PLM run must belong to that exact worklist. No Rhea or
    reaction ID is an EC vote, even if the corresponding EC is otherwise unique.
    """
    work, plm_dir, output = map(Path, (work, plm_dir, output))
    if os.path.lexists(output):
        raise FileExistsError(f"Use an unused EC prescore output path: {output}")
    if not isinstance(targets, (set, frozenset)) or any(
        not isinstance(g, str) or not g or gene_id(g) != g or any(c in g for c in "\t\n\r")
        for g in targets
    ):
        raise ValueError("Expected a set of canonical target gene identifiers")
    targets = frozenset(targets)
    name = work.name
    files = {
        "clean": work / f"{name}_homoleft_maxsep.csv",
        "deepec": work / f"{name}_deepec_result/DeepECv2_result.txt",
        "eggnog": work / f"eggec2{name}.xlsx",
        "plmsearch": plm_dir / "plmsearch_ec.tsv",
        "hits": plm_dir / "plmsearch_ec_hits.tsv",
    }
    manifest = plm_dir / "plmsearch_ec_manifest.json"
    if os.path.lexists(manifest) or not allow_unbound or reference_sha256 is not None:
        files.update(manifest=manifest, fasta=work / f"{name}.fasta")
    archive = work / "ec_fasta_manifest.json"
    if os.path.lexists(archive):
        files.update(archive=archive, fasta=work / f"{name}.fasta")
    if ko_index is not None and targets:
        if normalize is None:
            raise ValueError("KO supplementation requires AGD EC normalization")
        files.update(ko=Path(ko_index), egg_raw=work / f"test{name}.emapper.annotations")
    if refresh_index is not None and (normalize is None or "manifest" not in files):
        raise ValueError("EC refresh requires verified PLM inputs and AGD normalization")

    def hashes():
        return {key: file_digest(path) for key, path in files.items()}

    inputs = hashes()
    run = _bind_plm(files, inputs, targets, reference_sha256, _probability(plm_threshold))
    if "archive" in files:
        _verify_archive(work, files, inputs)
    counts = dict(targets=len(targets), outside_worklist=Counter(), evidence=Counter())
    output.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        votes = _record_votes(stage, files, targets, run, normalize, counts, refresh_index)
        if inputs != hashes():
            raise ValueError("Tool inputs changed while collecting EC evidence")
        passing = _write_scores(stage, votes)
        counts.update(
            gene_ec=len(votes), passed_gene_ec=len(passing),
            failed_gene_ec=len(votes) - len(passing),
            genes_with_ec=len({gene for gene, _ in votes}),
            passed_genes=len({row["gene_id"] for row in passing}),
        )
        report = dict(
            schema="ec-prescore-v1", status="passed" if passing else "nothing_to_score",
            input_sha256=inputs, target_ids_sha256=content_digest(sorted(targets)),
            plm_binding="verified" if run else "unbound",
            ko_supplement="enabled" if "ko" in files else "no_targets" if not targets else "disabled",
            refresh_enabled=refresh_index is not None,
            plm_release=run["release"] if run else None,
            reference_sha256=run["reference_sha256"] if run else None,
            plm_threshold=run["threshold"] if run else None,
            threshold=THRESHOLD, clean_strict_threshold=CLEAN_THRESHOLD,
            weights=SOURCE_WEIGHTS, normalization="external" if normalize else "numeric_only",
            counts=counts, outputs_sha256={p.name: file_digest(p) for p in stage.iterdir()},
        )
        (stage / "report.json").write_text(
            json.dumps(report, ensure_ascii=False, sort_keys=True, indent=2) + "\n", encoding="utf-8",
        )
        stage.rename(output)
    return passing
