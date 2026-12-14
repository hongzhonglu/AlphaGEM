"""Join AGD structures to verified EZSpecificity complex features.

Scores refer to protein / substrate pairs only. The two catalogue sides
are not substrate assignments. Nothing here changes a model or a GPR.
"""

import argparse
from collections import Counter, defaultdict
from contextlib import closing, contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from rdkit import Chem, rdBase

from .agd_ez_index import build_index
from .agd_references import _AGD_27
from .ec_specificity import collect_evidence, read_sequences
from .ezspecificity_runtime import _TEST, _features, _read, predict
from .plmsearch_pipeline import file_sha256


_INDEX = "f5daf7edc336c647bfdde8a421ff0f0d0117bf23a12ee2323017f9044cd49e4c"


def _digest(db):
    # Stable across SQLite page sizes; validating just the meta table would
    # allow a modified enzyme lookup or graph to pass as the native release.
    digest = sha256()
    for table, order in (("meta", "key"), ("ec_link", "ec,reaction_id"),
                         ("catalogue", "reaction_id"), ("term", "reaction_id,slot"),
                         ("compound", "metabolite_id")):
        digest.update(table.encode())
        for row in db.execute(f"SELECT * FROM {table} ORDER BY {order}"):
            digest.update(json.dumps(row, separators=(",", ":")).encode())
            digest.update(b"\n")
    return digest.hexdigest()


@contextmanager
def open_index(path):
    path = Path(path).resolve(strict=True)
    if any(os.path.lexists(str(path) + suffix) for suffix in ("-wal", "-journal")):
        raise ValueError("Uncommitted index changes")
    with closing(sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        meta = dict(db.execute("SELECT key,value FROM meta"))
        if (meta.get("agd_sha256") != _AGD_27 or meta.get("rdkit_version") != rdBase.rdkitVersion
                or _digest(db) != _INDEX):
            raise ValueError("Expected the verified AGD v2.7 / RDKit 2024.03.6 index")
        yield db


def _lookup(db):
    structures = defaultdict(set)
    for smiles, mid in db.execute("""
        SELECT DISTINCT smiles,metabolite_id FROM compound JOIN term USING(metabolite_id)
        JOIN ec_link USING(reaction_id) WHERE status='ok'
    """):
        structures[smiles].add(mid)
    return structures


def _ligand_check(directory, row, graph):
    path = directory / "structure" / "ligand" / f"{row['structure_index']}.sdf"
    with rdBase.BlockLogs():
        molecule = Chem.MolFromMolFile(str(path))
    if molecule is None:
        raise ValueError(f"Invalid ligand: {path}")
    for atom in molecule.GetAtoms():
        atom.SetAtomMapNum(0)
    if Chem.MolToSmiles(molecule, isomericSmiles=True) == graph:
        return "exact"
    reference = Chem.MolFromSmiles(graph)
    if Chem.MolToSmiles(molecule, isomericSmiles=False) != Chem.MolToSmiles(reference, isomericSmiles=False):
        raise ValueError(f"Ligand connectivity differs from substrate metadata: {path}")
    return "isomeric_smiles_differ"


def public_check(db, root, directory):
    """Use the released fold-0 test split; never use benchmark labels to rank."""
    structures = _lookup(db)
    selected, links = [], {}
    for _, graph, ec, row in _features(directory, split=_TEST):
        if graph not in structures:
            continue
        mids = sorted(structures[graph])
        same_ec = sorted({rid for mid in mids for rid, in db.execute("""
            SELECT reaction_id FROM term JOIN ec_link USING(reaction_id)
            WHERE metabolite_id=? AND ec=?
        """, (mid, ec))})
        selected.append(row)
        links[row["pair_id"]] = dict(**row, metabolite_ids=mids, reported_ec=ec,
                                     ligand_check=_ligand_check(directory, row, graph),
                                     shared_ec_equations=same_ec)
    result = predict(root, directory, selected)
    scores = result.pop("scores")
    for score in scores:
        links[score["pair_id"]].update(score)
    return dict(scope="public_fold_0_structure_overlap", status="scored",
                counts=dict(split_rows=len(_read(directory, _TEST)), scored_rows=len(scores),
                            distinct_pairs=len({r["pair_key"] for r in selected}),
                            exact_ligands=sum(r["ligand_check"] == "exact" for r in links.values()),
                            rows_with_ec_overlap=sum(bool(r["shared_ec_equations"]) for r in links.values())),
                model=result, rows=list(links.values()))


def _work_inputs(work):
    name = work.name
    paths = [work / f"{name}.fasta", work / f"eggec2{name}.xlsx",
             work / f"{name}_homoleft_maxsep.csv",
             work / f"{name}_deepec_result" / "DeepECv2_result.txt"]
    hashes = {str(p.relative_to(work)): file_sha256(p) for p in paths}
    sequences = read_sequences(paths[0])
    rows, _ = collect_evidence(work, name, plm_use=False)
    groups = defaultdict(set)
    for row in rows:
        gene = row["gene_id"]
        if not sequences.get(gene):
            raise ValueError(f"Missing target sequence: {gene}")
        groups[gene, row["ec"]].add(row["source"])
    if any(file_sha256(work / p) != value for p, value in hashes.items()):
        raise ValueError("Archived target inputs changed")
    return hashes, sequences, groups


def target_check(db, directory, work):
    """Audit archived EC calls against available complex metadata, not reaction roles."""
    from .agd_ec_index import is_extended, lookup, verify

    extended = is_extended(db)
    if extended:
        verify(db)
    hashes, sequences, groups = _work_inputs(work)
    features = defaultdict(list)
    for sequence, graph, _, row in _features(directory, split="datas.csv"):
        features[sequence, graph].append(row)
    feature_sequences = {s for s, _ in features}
    by_ec, matches = {}, {}
    records, pairs = [], set()
    for (gene, ec), sources in sorted(groups.items()):
        if ec not in by_ec:
            if extended:
                matches[ec] = {row["reaction_id"]: row for row in lookup(db, ec, terms=False)}
            table = "ec_specific" if extended else "ec_link"
            by_ec[ec] = db.execute(f"""
                SELECT reaction_id, r.status, t.slot, t.metabolite_id, c.smiles, c.status
                FROM {table} JOIN catalogue r USING(reaction_id)
                LEFT JOIN term t USING(reaction_id)
                LEFT JOIN compound c USING(metabolite_id)
                WHERE ec=? ORDER BY reaction_id,slot
            """, (ec,)).fetchall()
        equations = {}
        matched = set()
        for rid, state, slot, mid, graph, validity in by_ec[ec]:
            if rid not in equations:
                equations[rid] = dict(scope=state, terms=[])
                if extended:
                    match = matches[ec][rid]
                    equations[rid].update(ec_basis=match["basis"], paths=match["paths"])
            eq = equations[rid]
            if state != "metabolic":
                continue
            if slot is None:
                raise ValueError(f"Missing AGD terms: {rid}")
            # Keep the complete equation in the index. Only a documented
            # substrate in a matching complex can create a coverage hit;
            # other participants never impose scoring requirements.
            term = dict(slot=slot, metabolite_id=mid, graph_status=validity)
            if graph in {"[H+]", "[H][H]"}:  # All hydrogen-only graphs in the pinned release.
                term["excluded"] = "hydrogen_only"
            elif validity == "ok":
                hits = features.get((sequences[gene], graph), ())
                if hits:
                    term["complexes"] = {r["pair_id"]: _ligand_check(directory, r, graph)
                                         for r in hits}
                    matched.update(r["pair_key"] for r in hits
                                   if term["complexes"][r["pair_id"]] == "exact")
            eq["terms"].append(term)
        states = {eq["scope"] for eq in equations.values()}
        if not states:
            reason = "no_specific_equation" if extended else "no_ec_link"
        elif "metabolic" not in states:
            reason = "no_open_metabolic_equation"
        elif sequences[gene] not in feature_sequences:
            reason = "no_target_sequence_in_features"
        else:
            reason = "pair_overlap" if matched else "no_exact_pair"
        pairs.update(matched)
        records.append(dict(gene_id=gene, ec=ec, sources=sorted(sources), reason=reason,
                            equations=equations))
    counts = dict(Counter(row["reason"] for row in records))
    return dict(scope="target_metadata_overlap_only", status="overlap" if pairs else "blocked",
                work=work.name, inputs=hashes,
                counts=dict(groups=len(groups), matched_pairs=len(pairs), **counts),
                rows=records)


def _publish(report, output):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "report.json"
        stage.write_text(json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2) + "\n",
                         encoding="utf-8")
        os.link(stage, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    index = modes.add_parser("index")
    index.add_argument("--db", type=Path, required=True)
    index.add_argument("--output", type=Path, required=True)
    benchmark = modes.add_parser("score-public", help="Score the structure-matched fold-0 test subset")
    audit = modes.add_parser("audit-target", help="Check availability of exact target features only")
    for mode in (benchmark, audit):
        mode.add_argument("--index", type=Path, required=True)
        mode.add_argument("--ez-root", type=Path, required=True)
        mode.add_argument("--output", type=Path, required=True)
    audit.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()
    if os.path.lexists(args.output):
        parser.error("Output must be a new path")
    if args.mode == "index":
        if rdBase.rdkitVersion != "2024.03.6":
            parser.error("This projection was verified with RDKit 2024.03.6")
        print(json.dumps(build_index(args.db, args.output)))
        return 0
    directory = args.ez_root / "data" / "small_family" / "halogenase"
    with open_index(args.index) as db:
        if args.mode == "score-public":
            report = public_check(db, args.ez_root, directory)
        else:
            from .agd_ec_index import _EC_RELEASE, is_extended
            report = target_check(db, directory, args.work_dir.resolve(strict=True))
            if is_extended(db):
                report["ec_specific_sha256"] = _EC_RELEASE
    report.update(agd_sha256=_AGD_27, projection_sha256=_INDEX)
    _publish(report, args.output)
    print(json.dumps({key: report[key] for key in ("scope", "status", "counts")}))
    return 2 if report["status"] == "blocked" else 0


if __name__ == "__main__":
    raise SystemExit(main())
