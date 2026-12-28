"""Offline citation audit of existing scores. Outputs are not prediction or model inputs."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from .agd_activity import verified_ec_aliases
from .agd_leaf import load_leaf_policy
from .agd_union_interface import open_handoff_index
from .ec_refresh import DEFAULT_INDEX, _input_digest, _R36_SHA, _validate
from .ec_reference import SOURCE_ROWS, SOURCE_SHA
from .ec_specificity import SOURCE_WEIGHTS, content_digest, file_digest, gene_id
from .ezs650_ensemble import CHECKPOINT_SHA256, _ORIGIN
from .ezs650_inputs import read_audit_inputs
from .ezs650_pairs import research_sequence, write_table
from .ezs650_research import _ROUTES, _catalogue, _collect
from .function_prescore import THRESHOLD, _SOURCES
from .reaction_evidence_build import R36, CATALOGUE

_MANIFEST = "947f492814a8022ce8da2c25855286386169a6565b270f471c9708b998e86f5f"


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t", strict=True)


def _check(path, expected):
    if file_digest(path) != expected:
        raise ValueError(f"Digest mismatch: {path.name}")


def _seq(sequence):
    return sha256(sequence.encode("ascii")).hexdigest()


def _verify_gate(prepared, targets, routes):
    """Bind every route to the same distinct tool votes, including unmapped ECs."""
    votes = defaultdict(set)
    for row in table(prepared / "protein_ec_evidence.tsv"):
        if row["status"] != "counted":
            if float(row["weight"]) != 0:
                raise ValueError("Excluded evidence has non-zero weight")
            continue
        key = row["gene_id"], row["ec"]
        source = row["source"]
        if (source in votes[key] or source not in SOURCE_WEIGHTS
                or float(row["weight"]) != SOURCE_WEIGHTS[source]):
            raise ValueError(f"Invalid or duplicate tool vote: {key}")
        votes[key].add(source)
    passed = {}
    for row in table(prepared / "function_scores.tsv"):
        key = row["gene_id"], row["ec"]
        tools = votes.pop(key, None)
        if key[0] not in targets or not tools:
            raise ValueError(f"Unbound or duplicate Gene–EC score: {key}")
        weights = [SOURCE_WEIGHTS[s] if s in tools else 0 for s in _SOURCES]
        score = round(sum(weights), 10)
        sources = ";".join(s for s in _SOURCES if s in tools)
        if (weights != [float(row[s]) for s in _SOURCES] or row["sources"] != sources
                or float(row["score"]) != score or row["passed"] != str(score >= THRESHOLD)):
            raise ValueError(f"Inconsistent Gene–EC score: {key}")
        if score >= THRESHOLD:
            passed[key] = score, sources
    bound = {(r["gene_id"], r["ec"], float(r["score"]), r["sources"]) for r in routes}
    if votes or bound != {(*key, *v) for key, v in passed.items()}:
        raise ValueError("Missing or conflicting Gene–EC evidence in routes")
    return set(passed)


def _egg(path, crosswalk):
    calls = defaultdict(set)
    header = None
    with path.open(encoding="utf-8-sig") as stream:
        for line in stream:
            if line.startswith("#query\t"):
                if header is not None:
                    raise ValueError("Duplicate eggNOG header")
                header = line.rstrip("\r\n").split("\t")
            if not line.strip() or line.startswith("#"):
                continue
            if not header:
                raise ValueError("Missing eggNOG header")
            row = dict(zip(header, line.rstrip("\r\n").split("\t"), strict=True))
            gene = gene_id(row["#query"])
            for rn in re.findall(r"\bR\d{5}\b", row["KEGG_Reaction"]):
                if rn in crosswalk:
                    calls[gene].add(crosswalk[rn])
    if not header or "KEGG_Reaction" not in header:
        raise ValueError("Missing eggNOG reaction column")
    return calls


def _align(index, sequences, tmp):
    genes = sorted(sequences)
    if not genes:
        return {}
    query, result = tmp / "query.faa", tmp / "hits.tsv"
    with query.open("x") as stream:
        for i, gene in enumerate(genes):
            stream.write(f">q{i}\n{sequences[gene]}\n")
    subprocess.run(["diamond", "blastp", "--db", index / "reference.dmnd",
                    "--query", query, "--out", result, "--threads", "8",
                    "--max-target-seqs", "0", "--max-hsps", "1",
                    "--query-cover", "70", "--subject-cover", "70", "--id", "30",
                    "--evalue", "1e-10", "--outfmt", "6", "qseqid", "sseqid", "bitscore",
                    "--quiet"], check=True)
    hits = defaultdict(dict)
    with result.open() as stream:
        for q, ref, bits in csv.reader(stream, delimiter="\t"):
            if not re.fullmatch(r"q[0-9]+", q) or not float(bits) > 0:
                raise ValueError("Invalid alignment")
            hits[genes[int(q[1:])]][ref] = float(bits)
    return hits


def _identities(path, by_sequence):
    """Partial EC records are not search hits but can disprove uniqueness."""
    prefix, registered = {}, set()
    accessions = defaultdict(set)
    fingerprint = sha256()
    with gzip.open(path, "rb") as stream:
        fingerprint.update(next(stream, b""))
        for line in stream:
            fingerprint.update(line)
            accession, _, sequence = line.decode("ascii").rstrip().split("\t")
            registered.add(accession)
            digest = _seq(sequence)
            if digest in by_sequence:
                prefix[digest] = _input_digest(sequence)
                accessions[digest].add(accession)
    if len(registered) != SOURCE_ROWS or fingerprint.hexdigest() != SOURCE_SHA:
        raise ValueError("Unexpected Swiss-Prot sequence ownership snapshot")
    for digest, rows in by_sequence.items():
        if not all(row["accession"] in accessions[digest] for row in rows):
            raise ValueError("Cited accession and sequence disagree with Swiss-Prot")
    return prefix, registered, accessions


class Catalogue:
    def __init__(self, root, db):
        folder = root / CATALOGUE
        _check(folder / "manifest.json", _MANIFEST)
        meta = json.loads((folder / "manifest.json").read_text())
        for name, digest in meta["sha256"].items():
            _check(folder / name, digest)
        self.leaf = load_leaf_policy(db)
        if meta["leaf"] != self.leaf.metadata["mask_sha256"]:
            raise ValueError("Unexpected leaf hierarchy")
        self.kegg = {r["kegg"]: r["reaction_id"] for r in table(folder / "kegg.tsv")}
        self.refresh = root / DEFAULT_INDEX
        self.refresh_meta = _validate(self.refresh)
        self.by_sequence = defaultdict(list)
        self.by_id = defaultdict(list)
        for r in table(folder / "activities.tsv"):
            self.by_sequence[r["sequence_sha256"]].append(r)
            self.by_id[r["accession"]].append(r)
        self.prefix, self.registered, self.accessions = _identities(
            self.refresh.parent / "source.tsv.gz", self.by_sequence)
        self.ec_alias = verified_ec_aliases(db)
        # A supplemental path does not have an annotation_pair. Check the
        # equation itself in the same frozen master, never the route name alone.
        self.open_leaves = {rid for rid, in db.execute("""
            SELECT id FROM agd.replay_equation
            WHERE kind='open' AND partition='metabolic' AND strict_structure=1
              AND ez_ready=1 AND flux_id IS NOT NULL AND flux_id!=''
        """) if not self.leaf.reason(rid)}
        self.pairs = {(e, rid): (bool(inherit), kind, result)
                      for e, rid, inherit, kind, result in db.execute(
                          "SELECT ec,reaction_id,inherited_only,kind,result FROM annotation_pair")}

    def supports(self, sequences, plm, alignments, blocked_ids, blocked_inputs, excluded_pmids):
        """Only other sequences' EC-scoped, cited activities can support transfer."""
        proofs = defaultdict(lambda: defaultdict(set))

        def count(gene, ref, tool):
            seq = ref["sequence_sha256"]
            if (not self.accessions[seq].isdisjoint(blocked_ids) or self.prefix[seq] in blocked_inputs
                    or excluded_pmids.intersection(ref["pmids"].split(";"))):
                return
            proofs[gene, ref["ec"], ref["reaction_id"]][tool].add(seq)

        for row in table(plm):
            gene = row["gene_id"]
            if gene in sequences and float(row["score"]) > 0.9:
                ec = self.ec_alias.get(row["ec"])
                for ref in self.by_id.get(row["reference_id"], ()):
                    if ref["ec"] == ec:
                        count(gene, ref, "plm")
        for gene in sequences:
            for seq in alignments.get(gene, ()):
                for ref in self.by_sequence.get(seq, ()):
                    count(gene, ref, "diamond")
        return proofs


def read_activity(path):
    """Keep provenance for each supplemental path, including tied references."""
    activity = defaultdict(set)
    for row in table(path):
        key = row["gene_id"], row["ec"], row["reaction_id"]
        record = (row["mode"], row["reference_id"], row["rhea_master"], row["pubmed"],
                  row["lookup_basis"], row["result"])
        if record in activity[key]:
            raise ValueError(f"Repeated supplemental evidence: {key}")
        activity[key].add(record)
    return activity


def _lookup_reason(key, records, direct, kind, inherited, result, activity, catalogue):
    """A cited equation can be known even when the clause supplies no EC."""
    if direct:
        return "conflicting_activity_ec"
    if inherited:
        return "inherited_lookup_only"
    if key[2] not in catalogue.open_leaves:
        return "not_open_verified_equation"
    if kind == "supplement":
        # Bind the exact source, not just a key from someone else's transfer.
        if not isinstance(activity, dict):
            raise ValueError("Supplemental activity needs source records from read_activity()")
        evidence = activity[key]
        for ref in records:
            expected = ("sequence_match", ref["accession"], ref["master"], ref["pmids"],
                        "single_protein_ec", "retrieved")
            if expected not in evidence:
                return "supplement_not_exact"
    elif kind != "open" or result != "retrieved":
        return "not_open_verified_equation"
    return "cited_reaction_only"


def classify(catalogue, gene, seq, rid, ecs, activity, proofs, egg):
    """Accept direct sequence-bound observations only; never transfer a vote into a GPR."""
    digest = _seq(seq)
    accession = gene
    # A local FASTA name is not a Swiss-Prot ID. Allow only a unique, full
    # sequence match; never reinterpret a known accession with another sequence.
    owners = catalogue.accessions.get(digest, ())
    if gene not in catalogue.registered and len(owners) == 1:
        accession, = owners
    exact = [r for r in catalogue.by_id.get(accession, ())
             if r["sequence_sha256"] == digest and r["reaction_id"] == rid]
    direct, lookup = defaultdict(list), defaultdict(list)
    for r in exact:
        if r["basis"] == "activity_ec":
            direct[r["ec"]].append(r)
        elif r["basis"] == "single_protein_ec":
            lookup[r["ec"]].append(r)
    outcomes = []
    for ec in sorted(ecs):
        key = gene, ec, rid
        scoped = catalogue.pairs.get((ec, rid))
        if scoped is None:
            if key not in activity:
                raise ValueError(f"Unbound supplemental reaction: {key}")
            inherited, kind, result = False, "supplement", "activity_only"
        else:
            inherited, kind, result = scoped
            if result not in {"retrieved", "non_strict_structure", "not_ez_ready"}:
                raise ValueError(f"Excluded reaction in input: {key}")
        sources = proofs.get(key, {})
        plm, diamond = sources.get("plm", set()), sources.get("diamond", set())
        rn = rid in egg.get(gene, ())
        if direct.get(ec) and kind == "open" and result == "retrieved" and not inherited:
            reason = "direct_activity" if accession == gene else "unique_sequence_activity"
        elif direct.get(ec):
            reason = "not_open_verified_equation"
        elif lookup.get(ec):
            reason = _lookup_reason(key, lookup[ec], direct, kind, inherited, result, activity, catalogue)
        elif exact:
            reason = "no_matching_explicit_ec"
        elif inherited and not (plm or diamond or rn):
            reason = "inherited_only"
        elif plm or diamond or rn:
            reason = "transfer_only"
        else:
            reason = "no_target_activity"
        outcomes.append(dict(gene_id=gene, reaction_id=rid, ec=ec, kind=kind, inherited=inherited,
                             reason=reason, plm=len(plm), diamond=len(diamond), egg=rn,
                             distinct_sequences=len(plm | diamond),
                             reference_sequences=";".join(sorted(plm | diamond)),
                             reviewed_accession=accession if exact else "", direct_records=direct.get(ec, []),
                             lookup_records=lookup.get(ec, [])))
    return outcomes


_SCOPE_FIELDS = ("gene_id", "reaction_id", "ec", "kind", "inherited", "reason", "plm",
                 "diamond", "egg", "distinct_sequences", "reference_sequences", "priority",
                 "reviewed_accession", "citations", "lookup_citations")
_FIELDS = ("gene_id", "reaction_id", "sequence_sha256", "ecs", "accepted_ec", "annotation",
           "reason", "master", "pmids", "priority", "participant_mean", "currency_mean",
           "drawing_only_mean", "model_action")


def decide(catalogue, sequences, candidates, activity, proofs, egg, roles):
    """One decision per gene/leaf, without pooling votes between different ECs."""
    groups = set()
    scoped = {}
    for (g, r), ecs in candidates.items():
        if not ecs or catalogue.leaf.reason(r):
            raise ValueError("Non-leaf or missing EC")
        detail = classify(catalogue, g, sequences[g], r, ecs, activity, proofs, egg)
        scoped[g, r] = detail
        for item in detail:
            item["priority"] = bool(not item["inherited"] or item["distinct_sequences"]
                                    or item["egg"] or item["direct_records"] or item["lookup_records"])
            if item["priority"]:
                groups.add((g, item["ec"]))
    rows, traces = [], []
    for (g, r), detail in sorted(scoped.items()):
        accepted, masters, pmids = set(), set(), set()
        reasons = set()
        accepted_reason = ""
        for item in detail:
            if (g, item["ec"]) not in groups:
                item["priority"] = True
            records = ()
            if item["reason"] in {"direct_activity", "unique_sequence_activity"}:
                accepted.add(item["ec"])
                records = item["direct_records"]
            elif item["reason"] == "cited_reaction_only":
                records = item["lookup_records"]
            if records:
                accepted_reason = item["reason"]
            for ref in records:
                masters.add(ref["master"])
                pmids.update(ref["pmids"].split(";"))
            reasons.add(item["reason"])
            for column, key in (("citations", "direct_records"), ("lookup_citations", "lookup_records")):
                item[column] = json.dumps(
                    {v["master"]: v["pmids"].split(";") for v in item[key]}, sort_keys=True)
            traces.append(tuple(item[k] for k in _SCOPE_FIELDS))
        primary = any(v["priority"] for v in detail)
        rows.append((g, r, _seq(sequences[g]), ";".join(sorted(candidates[g, r])),
                     ";".join(sorted(accepted)), "accept" if accepted_reason else "reject",
                     accepted_reason or ";".join(sorted(reasons)),
                     ";".join(sorted(masters)), ";".join(sorted(pmids)), primary,
                     *roles[g, r], "no_write"))
    return rows, traces


def _roles(folder, sequences, expected, report, designs, links):
    """Separate ordinary participants, currency and diagnostic structures; don't infer sides."""
    means, owners = {}, {}
    for name in ("nc650_reactions.tsv", "nc650_pairs.tsv", "nc650_sides.tsv"):
        _check(folder / name, report["sha256"][name])
    for row in table(folder / "nc650_pairs.tsv"):
        pid, owner = row["pair_id"], row["sequence_sha256"]
        folds = [float(row[f"fold{i}"]) for i in range(4)]
        value = float(row["mean_score"])
        if (pid in means or pid != content_digest([owner, row["smiles"]])
                or not all(0 <= v <= 1 for v in folds) or not 0 <= value <= 1
                or abs(sum(folds) / 4 - value) > 1e-7):
            raise ValueError("Invalid NC650 pair")
        means[pid], owners[pid] = value, owner
    inputs = {g: _seq(research_sequence(seq)) for g, seq in sequences.items()}
    by_role, seen = defaultdict(dict), defaultdict(set)
    names = ("participant", "currency", "drawing_only")
    for row in table(folder / "nc650_sides.tsv"):
        key = row["gene_id"], row["reaction_id"]
        if key not in expected:
            continue  # research diagnostic includes parents
        if row["side"] in seen[key]:
            raise ValueError("Repeated NC650 side")
        seen[key].add(row["side"])
        g, rid = key
        actual = json.loads(row["molecules"])
        ref = {mid: dict(pair_id=pid, role=designs[rid][0][s, mid][1], source=designs[rid][0][s, mid][2])
               for (s, mid), pid in links[key].items() if s == row["side"]}
        if actual != ref or set(row["ecs"].split(";")) != expected[key]:
            raise ValueError("Molecular evidence does not match R36")
        for item in actual.values():
            pid, role = item["pair_id"], item["role"]
            if (owners[pid] != inputs[key[0]] or role not in names
                    or by_role[key].setdefault(pid, role) != role):
                raise ValueError("Wrong pair owner or conflicting molecular role")
    result = {}
    for row in table(folder / "nc650_reactions.tsv"):
        key = row["gene_id"], row["reaction_id"]
        pids = by_role[key]
        if (key in result or key not in expected or set(row["ecs"].split(";")) != expected[key]
                or seen[key] != {"negative", "positive"} or len(pids) != int(row["n_pairs"])
                or not pids or not 0 <= float(row["pair_mean"]) <= 1
                or abs(sum(means[p] for p in pids) / len(pids) - float(row["pair_mean"])) > 1e-7):
            raise ValueError("Unbound or incomplete NC650 reaction")
        result[key] = tuple(sum(vals) / len(vals) if vals else "" for vals in (
            [means[p] for p, role in pids.items() if role == name] for name in names))
    if result.keys() != expected.keys():
        raise ValueError("Missing NC650 reactions")
    return result


def run(root, prepared, scored, output, work=None, *, rank_activities=False):
    from .ec_benchmark_report import _verify_inputs
    from .ec_handoff import _targets

    if output.exists():
        raise FileExistsError(output)
    work = work or prepared / "target"
    if any(output.resolve().is_relative_to(folder.resolve()) for folder in (prepared, scored, work)):
        raise ValueError("Keep offline audit output outside the preparation, scores and work directory")
    targets = _targets(work)
    coverage = json.loads((prepared / "coverage_report.json").read_text())
    manifest = json.loads((prepared / "plmsearch_ec_manifest.json").read_text())
    if (manifest["exclude_self"] or manifest["release"] != "2026_04" or manifest["threshold"] != 0.9
            or manifest["reference_sha256"] != "008c02571c51cba4c90ef32ccdf856259dbf9710facfd4b23e9be40cd3d948cd"):
        raise ValueError("Expected Swiss-Prot 2026_04 preparation outside self-exclusion benchmark")
    _verify_inputs(prepared, targets, False, coverage, manifest)
    report = json.loads((prepared / "report.json").read_text())
    routes, sequences, materials, audit = read_audit_inputs(prepared)
    nc = json.loads((scored / "nc650_report.json").read_text())
    if (nc["schema"] != "alphagem-nc650-research-r36-v2" or nc["source"] != "ec_handoff"
            or not _ORIGIN.items() <= nc["model"].items()
            or [(f["fold"], f["checkpoint_sha256"]) for f in nc["model"]["folds"]] != list(enumerate(CHECKPOINT_SHA256))
            or nc["inputs"] != audit or nc["reference"]["index_sha256"] != _R36_SHA
            or audit["handoff_inputs"]["index_sha256"] != _R36_SHA
            or any(targets.get(g) != seq for g, seq in sequences.items())):
        raise ValueError("Mismatched R36 preparation and scores")
    passed = _verify_gate(prepared, targets, routes)
    index = root / R36 / "ec.sqlite"
    _check(index, _R36_SHA)
    with open_handoff_index(index) as db:
        catalogue = Catalogue(root, db)
    if (not report.get("refresh_enabled") or json.loads((prepared / "ec_refresh.json").read_text())["index"]
            != catalogue.refresh_meta):
        raise ValueError("Unverified EC alignment reference")
    wanted = {v["reaction_id"] for v in routes if v["route"] in _ROUTES}
    _, designs, hashes, policy = _catalogue(index, wanted, materials, audit)
    if nc["reference"] != hashes or nc["leaf_policy"] != policy.metadata:
        raise ValueError("Mismatched NC650 release")
    all_pairs, _, _, links = _collect(routes, sequences, designs)
    candidates = {k: v for k, v in all_pairs.items() if not policy.reason(k[1])}
    roles = _roles(scored, sequences, candidates, nc, designs, links)
    legacy_activity = "activity" in coverage["inputs"]
    activity = read_activity(prepared / "activity_evidence.tsv") if legacy_activity else {}
    egg = {}
    if targets:
        raw = work / f"test{work.name}.emapper.annotations"
        if "egg_raw" not in report["input_sha256"]:
            raise ValueError(f"Preparation must include the original eggNOG file: {raw}")
        _check(raw, report["input_sha256"]["egg_raw"])
        egg = _egg(raw, catalogue.kegg)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as tmp:
        subset = {g: sequences[g] for g, _ in candidates}
        align = _align(catalogue.refresh, subset, Path(tmp))
        proofs = catalogue.supports(subset, prepared / "plmsearch_ec_hits.tsv", align,
                                    set(targets), {_input_digest(s) for s in targets.values()}, set())
        rows, traces = decide(catalogue, sequences, candidates, activity, proofs, egg, roles)
        stage = Path(tmp) / "result"
        stage.mkdir()
        write_table(stage / "reaction_annotations.tsv", _FIELDS, rows)
        write_table(stage / "reaction_scope.tsv", _SCOPE_FIELDS, traces)
        if rank_activities:
            from .reaction_ranking import _FIELDS as rank_fields, rank_scope
            ranking = rank_scope(catalogue, targets, table(prepared / "plmsearch_ec_hits.tsv"),
                                 traces, _SCOPE_FIELDS)
            write_table(stage / "reaction_ranking.tsv", rank_fields, ranking)
        no_leaf = passed - {(v[0], v[2]) for v in traces}
        reasons = defaultdict(set)
        for v in routes:
            key = v["gene_id"], v["ec"]
            if key in no_leaf:
                reasons[key].add(policy.reason(v["reaction_id"]) if v["route"] in _ROUTES else v["route"])
        write_table(stage / "unmapped_ec.tsv", ("gene_id", "ec", "annotation", "reason"),
                    [(g, e, "reject", ";".join(sorted(reasons[g, e]))) for g, e in sorted(no_leaf)])
        meta = dict(schema="reaction-annotations-v3", purpose="audit_only", model_write=False,
                    legacy_activity_input=legacy_activity, swiss_source_sha256=SOURCE_SHA,
                    request_sha256=coverage["request_sha256"], catalogue_sha256=_MANIFEST,
                    nc650_report_sha256=file_digest(scored / "nc650_report.json"),
                    assignments=len(rows), decisions=dict(Counter(v[5] for v in rows)),
                    accepted_with_explicit_ec=sum(bool(v[4]) for v in rows),
                    accepted_reaction_only=sum(v[6] == "cited_reaction_only" for v in rows),
                    passed_gene_ec=len(passed), no_leaf_gene_ec=len(no_leaf),
                    sha256={p.name: file_digest(p) for p in stage.iterdir()})
        if rank_activities:
            meta["rank_method"] = "external-plm-frequency-v1"
        (stage / "report.json").write_text(json.dumps(meta, sort_keys=True, indent=2))
        stage.rename(output)
    return meta


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--resource-root", type=Path, default=Path("."))
    parser.add_argument("--work-dir", type=Path, help="Original work directory for archived preparation")
    parser.add_argument("--rank-activities", action="store_true",
                        help="Compare external references within each EC; does not change decisions")
    for name in ("prepared-dir", "scored-dir", "output-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.resource_root, args.prepared_dir, args.scored_dir, args.output_dir,
                         args.work_dir, rank_activities=args.rank_activities)))
