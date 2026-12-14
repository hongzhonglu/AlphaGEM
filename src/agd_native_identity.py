"""Strict, model-scoped structure witnesses for AGD native metabolite links.

Regenerate the bundled projection with RDKit 2024.03.6 and the pinned inputs:
  python -m src.agd_native_identity --root . --chebi /path/to/chebi.sdf.gz \
      --output /tmp/agd_native_chebi.json
Sources: ChEBI complete SDF (https://www.ebi.ac.uk/chebi/downloads/) and
MetaNetX/MNXref 4.4 (https://www.metanetx.org, CC BY 4.0; see the input
TSV headers for full provenance). Each node lists the verified AGD ID, the
original site/formula/charge and accessions in _KEYS order, and its graph
source. If an exact-graph collision was resolved, its signed whole-equation
pair follows the source.
No names, formula-only links, EC evidence or benchmark labels are used.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import canonical_smiles
from .agd_references import load_reference
from .plmsearch_pipeline import file_sha256
from .reaction_identity import composition_key, structure_conflict


_INPUTS = {
    "chebi.sdf.gz": "8c6a54770430ad184afce516f75f03ee5c2fcda89a8a06af632038bf8d5374d3",
    "chem_prop.tsv": "08fe10affdf3219d2d2b6ab5244e18f098bc5e5c71c25ed634c8aa95f42b5af8",
    "chem_depr.tsv": "f652a1e0458430cd65a62ac1f03c9adda8b4bed3c47119d653993e96603218b1",
}
_KEYS = ("chebi", "metanetx.chemical", "bigg.metabolite", "kegg.compound")
_PROJECTION = "47edf1ec8ac14d8a8dd43efd149142c9b577b06756764d7f4cb8f6ab461f7e43"


def _signature(node):
    return [node.compartment, node.formula, node.charge,
            *((node.annotation or {}).get(k) for k in _KEYS)]


@lru_cache(maxsize=1)
def _evidence():
    path = Path(__file__).with_name("agd_native_chebi.json")
    content = path.read_bytes()
    if sha256(content).hexdigest() != _PROJECTION:
        raise ValueError("Native AGD structure witnesses changed")
    return json.loads(content)


def _values(annotation, key):
    value = annotation.get(key) or ()
    return {value} if isinstance(value, str) else set(value)


@lru_cache(maxsize=8192)
def _canonical(text):
    return canonical_smiles(text)


@lru_cache(maxsize=1024)
def _inchis(graph):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(graph)
        return {"inchi": Chem.MolToInchi(mol), "inchikey": Chem.MolToInchiKey(mol)}


def structure_claims_agree(node, graph):
    """Reject contradictory identifiers even if another annotation agrees."""
    for key, value in (node.annotation or {}).items():
        kind = key.lower().replace("_", "").replace("-", "")
        if kind not in {"inchi", "inchikey", "smiles", "isomericsmiles", "canonicalsmiles"}:
            continue
        rows = [value] if isinstance(value, str) else value
        if not isinstance(rows, (list, tuple, set)) or not rows:
            return False
        for text in rows:
            if not isinstance(text, str) or not text.strip():
                return False
            if kind.endswith("smiles"):
                if _canonical(text) != graph:
                    return False
            elif text.strip().removeprefix("InChIKey=") != _inchis(graph)[kind]:
                return False
    return True


def native_graph(namespace, node):
    """Return an exact graph only for a witnessed, unchanged native node."""
    pack = _evidence().get(namespace)
    if not pack:
        return None
    record = pack["nodes"].get(node.id)
    if not record or record[1] != _signature(node):
        return None
    graph = pack["graphs"][record[0]]
    declared = _values(node.annotation or {}, "alphagem.compound")
    if declared and declared != {record[0]}:
        return None
    return graph if structure_claims_agree(node, graph) else None


def resolve_native_identity(db, namespace, prototypes, nodes, template):
    """Return model ID -> AGD ID and diagnostics for unverified local aliases.

    An explicit model link is necessary but never sufficient. The witnessed
    native node, its surviving target copy and the incoming AGD graph must all
    agree. No identity is propagated to another namespace or compartment.
    """
    if template is None or namespace not in _evidence():
        return {}, ()
    pack = _evidence()[namespace]
    matches, conflicts = {}, set()
    for (mid, site), prototype in prototypes.items():
        candidates = db.execute("""
            SELECT DISTINCT source_id FROM reference_metabolite
            WHERE model=? AND metabolite_id=? AND level='named_crossref_and_composition'
        """, (namespace, mid))
        for source, in candidates:
            node = nodes.get(source)
            if node is None:
                continue
            if source not in template.metabolites:
                if node.compartment == site:
                    conflicts.add(f"unresolved_native_identity:{source}")
                continue
            original = template.metabolites.get_by_id(source)
            if original.compartment != site and node.compartment != site:
                continue
            record = pack["nodes"].get(source)
            if not record or record[0] != mid:
                conflicts.add(f"unresolved_native_identity:{source}")
                continue
            expected = native_graph(namespace, original)
            incoming = {_canonical(v) for v in _values(prototype.annotation, "smiles")}
            if (not expected or incoming != {expected} or native_graph(namespace, node) != expected
                    or not structure_claims_agree(prototype, expected)
                    or composition_key(node) is None or composition_key(node) != composition_key(prototype)
                    or structure_conflict(original, node) or structure_conflict(prototype, node)):
                conflicts.add(f"native_identity_conflict:{source}")
                continue
            matches[source] = mid
    return matches, tuple(sorted(conflicts))


def _chebi_graphs(path, wanted):
    # The MOL block is the primary structure. The text SMILES in older
    # exports may lose aromatic [nH] or valence information.
    graphs = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream, rdBase.BlockLogs():
        carry = ""
        while chunk := stream.read(1 << 22):
            *blocks, carry = (carry + chunk).split("$$$$\n")
            for block in blocks:
                key = block.partition("> <ChEBI ID>\n")[2].partition("\n")[0]
                if key in wanted:
                    mol = Chem.MolFromMolBlock(block)
                    if mol is not None:
                        graphs[key] = canonical_smiles(Chem.MolToSmiles(mol))
    return graphs


def _mnx_graphs(directory, wanted):
    redirects = defaultdict(set)
    with (directory / "chem_depr.tsv").open() as stream:
        for line in stream:
            if not line.startswith("#"):
                old, new, *_ = line.strip().split("\t")
                redirects[old].add(new)
    ids = {}
    for key in wanted:
        seen, todo = set(), {key}
        while todo:
            item = todo.pop()
            seen.add(item)
            todo.update(redirects.get(item, set()) - seen)
        ids[key] = seen
    needed = set().union(*ids.values())
    graphs = {}
    with (directory / "chem_prop.tsv").open() as stream:
        for line in stream:
            key = line.partition("\t")[0]
            if key in needed:
                raw = line.rstrip("\n").split("\t")
                if len(raw) >= 9:
                    graphs[key] = canonical_smiles(raw[8])
    return ids, graphs


def _form_relation(other, graph, node):
    if not other or other == graph:
        return None
    # A native proton is explicitly a generic model pool in MNX, BiGG and
    # KEGG. Do not equate its isotope-specific ChEBI alias with generic H+.
    if (_signature(node)[1:] == ["H", 1, "CHEBI:24636", "MNXM1", "h", "C00080"]
            and other == "[1H+]" and graph == "[H+]"):
        return "isotope_specific_chebi_not_used"
    with rdBase.BlockLogs():
        a, b = Chem.MolFromSmiles(other), Chem.MolFromSmiles(graph)
        neutral = rdMolStandardize.Uncharger()
        if Chem.MolToSmiles(neutral.uncharge(a)) == Chem.MolToSmiles(neutral.uncharge(b)):
            return "alternate_protonation_not_used"
    return "conflict"


def _witness(node, data, chebi, mnx):
    formula, charge, annotations = data
    cross = annotations["source_members"][annotations["representative_legacy_id"]]["cross_references"]
    graphs = {canonical_smiles(v) for v in _values(cross, "smiles")}
    if (node.formula, node.charge) != (formula, charge) or len(graphs) != 1 or None in graphs:
        return None
    graph = graphs.pop()
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(graph)
        if (Chem.GetFormalCharge(mol) != charge or CalcMolFormula(mol).split("+")[0].split("-")[0] != formula):
            return None
    cid = node.annotation.get("chebi")
    mid = node.annotation.get("metanetx.chemical")
    cg = chebi.get(cid)
    ids, structures = mnx
    agd_xrefs = annotations["cross_references"]
    # A deprecated accession can split into multiple records. Use only a
    # terminal ID independently linked by AGD and matching the full graph.
    endpoints = sorted(k for k in ids.get(mid, ()) if structures.get(k) == graph
                       and (k == mid or k in _values(agd_xrefs, "metanetx.chemical")))
    if cg == graph and cid in _values(agd_xrefs, "chebi"):
        if structures.get(mid) and structures[mid] != graph:
            return None
        return graph, [cid]
    if endpoints:
        difference = _form_relation(cg, graph, node)
        if difference != "conflict":
            return graph, endpoints + ([difference] if difference else [])
    return None


def _resolve_collision(db, namespace, node, links):
    """Choose among exact graphs only via a unique, signed native equation.

    A canonical ID can distinguish otherwise identical structure records
    used in different roles. No transitive guesses: every other participant
    must be independently and uniquely witnessed before this pass.
    """
    proven = defaultdict(list)
    for reaction in sorted(node.reactions, key=lambda r: r.id):
        if len(reaction.compartments) != 1 or len(reaction.metabolites) < 2:
            continue
        others = [m for m in reaction.metabolites if m.id != node.id]
        if not all(len(links.get(m.id, {})) == 1 for m in others):
            continue
        native = {next(iter(links[m.id])): Fraction(str(reaction.metabolites[m])) for m in others}
        if len(native) != len(others):
            continue
        rows = db.execute("""
            SELECT DISTINCT reaction_id FROM reference_reaction WHERE model=? AND source_id=?
            AND level IN ('previous_accepted_reference_link','signed_current_graph_and_site')
        """, (namespace, reaction.id)).fetchall()
        if len(rows) != 1:
            continue
        rid = rows[0][0]
        terms = db.execute("""
            SELECT metabolite_id,coefficient FROM reaction_term WHERE reaction_id=? AND role=0
            AND (SELECT role_count FROM reaction WHERE id=?)=1
        """, (rid, rid)).fetchall()
        column = {mid: Fraction(value) for mid, value in terms}
        if (len(column) != len(terms) or len(column) != len(native) + 1
                or not native.keys() < column.keys()):
            continue
        mid, = column.keys() - native.keys()
        if mid not in links[node.id]:
            continue
        native[mid] = Fraction(str(reaction.metabolites[node]))
        scale = {column[key] / value for key, value in native.items()}
        if len(scale) == 1 and 0 not in scale:
            proven[mid].append(f"{reaction.id}:{rid}")
    if len(proven) != 1:
        return {}
    mid, = proven
    graph, proof = links[node.id][mid]
    return {mid: (graph, proof + [proven[mid][0]])}


def _build(root, chebi_path):
    import cobra
    directory = root / "data_available"
    for name, sha in _INPUTS.items():
        if file_sha256(chebi_path if name == "chebi.sdf.gz" else directory / name) != sha:
            raise ValueError(f"Expected pinned source: {name}")
    ref = load_reference(root, "var/reaction-integration/full/alphagem-agd-id-v2.7/alphagem_master.sqlite", "yeast")
    cobra.Configuration().solver = "glpk"
    template = cobra.io.read_sbml_model(str(ref.path))

    def keys(key):
        return {m.annotation[key] for m in template.metabolites if key in m.annotation}

    chebi = _chebi_graphs(chebi_path, keys("chebi"))
    mnx = _mnx_graphs(directory, keys("metanetx.chemical"))
    pack = dict(agd=ref.db_sha256, template=ref.sha256, inputs=_INPUTS, rdkit=rdBase.rdkitVersion,
                graphs={}, nodes={})
    db = sqlite3.connect(ref.db_path.as_uri() + "?mode=ro&immutable=1", uri=True)
    links = defaultdict(dict)
    for source, mid, formula, charge, ann in db.execute("""
        SELECT DISTINCT source_id,metabolite_id,m.formula,m.charge,m.annotations
        FROM reference_metabolite r JOIN metabolite m ON r.metabolite_id=m.id
        WHERE model=? AND level='named_crossref_and_composition'
    """, (ref.namespace,)):
        node = template.metabolites.get_by_id(source)
        witness = _witness(node, (formula, charge, json.loads(ann)), chebi, mnx)
        if witness:
            links[source][mid] = witness
    for source, choices in sorted(links.items()):
        if len(choices) > 1:
            choices = _resolve_collision(db, ref.namespace, template.metabolites.get_by_id(source), links)
        if len(choices) == 1:
            mid, (graph, proof) = next(iter(choices.items()))
            pack["graphs"][mid] = graph
            pack["nodes"][source] = [mid, _signature(template.metabolites.get_by_id(source)), proof]
    db.close()
    return {ref.namespace: pack}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--chebi", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    options = parser.parse_args()
    evidence = _build(options.root, options.chebi)
    with options.output.open("x", encoding="utf-8") as handle:
        json.dump(evidence, handle, sort_keys=True, separators=(",", ":"))
        handle.write("\n")
