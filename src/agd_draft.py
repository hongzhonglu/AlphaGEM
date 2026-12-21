"""Rebuild only the two template-dependent drafts from verified PLM inputs."""

from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock
import json
import shutil

from Bio import SeqIO
import cobra
import pandas as pd

from . import model_build1, model_build2
from .agd_references import load_reference, verify_search_bundle
from .plmsearch_pipeline import file_sha256


# The first legacy builder uses module-level state. Do not interleave transfers.
_TRANSFER = Lock()

# GPR occurrence differences between models/<name> and the native AGD
# source: set of decoded FBC geneProductRef IDs in old minus new and vice
# versa, not all declared genes. No legacy SBML is loaded in production.
_LOCUS_DELTA = json.loads(Path(__file__).with_name("agd_locus_delta.json").read_text(encoding="utf-8"))


def _transfer_delta(bundle, native, pairs):
    previous = native
    old_sha = bundle.sha256
    if bundle.name in _LOCUS_DELTA:
        delta = _LOCUS_DELTA[bundle.name]
        removed, added = set(delta["removed"]), set(delta["added"])
        if delta["native_sha256"] != bundle.sha256 or native & removed or not added <= native:
            raise ValueError("AGD template disagrees with the pinned reference GPR delta")
        previous = (native - added) | removed
        old_sha = delta["previous_sha256"]
    old_targets = set(pairs.loc[pairs.iloc[:, 1].isin(previous)].iloc[:, 2])
    current_targets = set(pairs.loc[pairs.iloc[:, 1].isin(native)].iloc[:, 2])
    if not current_targets:
        raise ValueError("No PLM reference genes match the registered template GPRs")
    return dict(previous_reference_sha256=old_sha,
                targets_requiring_reannotation=sorted(old_targets - current_targets),
                targets_gaining_first_gpr_locus=sorted(current_targets - old_targets),
                targets_without_native_gpr_locus=len(set(pairs.iloc[:, 2]) - current_targets))


def _verify_search(bundle, search, root):
    manifest = search / "plmsearch_parameters.json"
    info = json.loads(manifest.read_text(encoding="utf-8"))
    name = search.name
    if (info.get("status") != "completed" or info.get("name") != name
            or info.get("reference") != bundle.name):
        raise ValueError("Expected a completed PLM search for this target and AGD reference")
    if load_reference(root, bundle.db_path, bundle.name) != bundle:
        raise ValueError("AGD reference bundle changed")
    verify_search_bundle(bundle, info)
    work = f"working/{name}"
    target = search / f"{name}.fasta"
    matrix = search / f"matrix_homolog{name}.xlsx"
    table = root / "data_available" / f"{bundle.name}.xlsx"
    resources = {
        f"{work}/{target.name}": target,
        f"data_available/{bundle.name}.fasta": table.with_suffix(".fasta"),
        f"data_available/{bundle.name}.xlsx": table,
        f"{work}/{name}_embedding.pkl": search / f"{name}_embedding.pkl",
        f"working/{bundle.name}_embedding.pkl": root / "working" / f"{bundle.name}_embedding.pkl",
        "plmsearchtools/model/plmsearch.sav": root / "plmsearchtools/model/plmsearch.sav",
    }
    for key, path in resources.items():
        if file_sha256(path) != info.get("input_sha256", {}).get(key):
            raise ValueError(f"PLM input SHA-256 mismatch: {path}")
    if file_sha256(matrix) != info.get("matrix_sha256"):
        raise ValueError("PLM matrix SHA-256 mismatch")

    pairs = pd.read_excel(matrix, dtype=str, keep_default_na=False)
    if len(pairs.columns) != 3 or pairs.empty:
        raise ValueError("Expected a nonempty indexed PLM homolog matrix")
    refs, targets = (set(pairs.iloc[:, i]) for i in (1, 2))
    counts = dict(merged_pairs=len(pairs), reference_genes=len(refs), target_genes=len(targets))
    if (pairs.iloc[:, 1:].duplicated().any() or any(not g.strip() for g in refs | targets)
            or any(info.get("counts", {}).get(k) != v for k, v in counts.items())):
        raise ValueError("PLM matrix contains missing or duplicate IDs or inconsistent counts")
    fasta_ids = set()
    for record in SeqIO.parse(target, "fasta"):
        fields = record.id.split("|")
        if len(fields) != 3 or not fields[1] or fields[1] in fasta_ids or not record.seq:
            raise ValueError("Malformed normalized target FASTA")
        fasta_ids.add(fields[1])
    loci = pd.read_excel(table, dtype=str, keep_default_na=False)["Gene Names (ordered locus)"]
    if not targets <= fasta_ids or not refs <= set(loci.str.strip()):
        raise ValueError("PLM matrix IDs do not match the FASTA or reference mapping")
    return matrix, pairs, targets, dict(
        name=name, reference=bundle.name, namespace=bundle.namespace,
        reference_sha256=bundle.sha256, db_sha256=bundle.db_sha256,
        manifest_sha256=file_sha256(manifest), matrix_sha256=info["matrix_sha256"],
        target_sha256=info["input_sha256"][f"{work}/{target.name}"], counts=counts,
    )


def build_draft(bundle, search_dir, root, staging_dir):
    """Return the reloaded model2 and provenance. Never read historical drafts."""
    source, root, output = (Path(p).resolve() for p in (search_dir, root, staging_dir))
    if output == source or source in output.parents or (output.exists() and any(output.iterdir())):
        raise ValueError("Expected an empty staging directory outside the PLM archive")
    matrix, pairs, targets, audit = _verify_search(bundle, source, root)
    template = cobra.io.read_sbml_model(str(bundle.path))
    native = {g.id for g in template.genes if g.reactions}
    matched = native.intersection(pairs.iloc[:, 1])
    audit.update(_transfer_delta(bundle, native, pairs))
    name = source.name
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp) / "draft"
        stage.mkdir()
        local = stage / matrix.name
        shutil.copyfile(matrix, local)
        if file_sha256(local) != audit["matrix_sha256"]:
            raise ValueError("PLM matrix changed while staging")
        with _TRANSFER:
            model_build1.modelbuild(bundle.path, name, work_dir=stage)
            model_build2.modelbuild(bundle.path, name, work_dir=stage)
        local.unlink()
        model = cobra.io.load_yaml_model(stage / f"model2{name}.yml")
        if not model.genes or not set(model.genes.list_attr("id")) <= targets:
            raise ValueError("AGD draft has no mapped target genes or contains foreign genes")
        objective = cobra.util.solver.linear_reaction_coefficients
        def coefficients(m):
            return {r.id: k for r, k in objective(m).items()}

        if (not coefficients(model) or coefficients(model) != coefficients(template)
                or model.objective.direction != template.objective.direction):
            raise ValueError("AGD draft does not retain the registered objective")
        if file_sha256(bundle.path) != bundle.sha256:
            raise ValueError("AGD template changed during transfer")
        audit.update(
            reference_genes_matched=len(matched), reactions=len(model.reactions),
            genes=len(model.genes), metabolites=len(model.metabolites),
            objective=coefficients(model), objective_direction=model.objective.direction,
            outputs={p.name: file_sha256(p) for p in sorted(stage.iterdir())},
        )
        stage.replace(output)
    return model, audit
