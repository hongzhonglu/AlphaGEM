"""R14: audit equivalent coordination sites without assigning a geometry or changing a model.

Only a complete original can support a symmetric equation. A site classification
cannot by itself make an equation strict, annotate an enzyme or license flux.
"""
from collections import Counter
from fractions import Fraction
import json

from rdkit import Chem, rdBase

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check
from .agd_ionic_sites import _validated
from .agd_reconcile_inorganic import _original, _source_reader, _witness
from .agd_union_catalogue import _encode_key
from .agd_union_prepare import dump
from .agd_variant_sources import _ontology, _registry


_SCHEMA = """
CREATE TABLE boundary_coordination(parent TEXT PRIMARY KEY REFERENCES recovery_centre,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE boundary_coordination_site(mid TEXT PRIMARY KEY REFERENCES recovery_centre_site,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
"""
_METALS = frozenset({12, *range(21, 31), *range(39, 49), *range(72, 81)})


def _ligands(mol, index):
    """Remove only centre-to-neighbour edges; retain the attachment position in each fragment."""
    atom = mol.GetAtomWithIdx(index)
    edges = {b.GetOtherAtomIdx(index): str(b.GetBondType()) for b in atom.GetBonds()}
    cut = Chem.RWMol(mol)
    for i in edges:
        cut.RemoveBond(index, i)
        cut.GetAtomWithIdx(i).SetAtomMapNum(1)
    fragments = []
    for group in Chem.GetMolFrags(cut):
        if index in group:
            continue
        contacts = sorted(set(group).intersection(edges))
        positions = sorted((mol.GetAtomWithIdx(i).GetSymbol(), edges[i]) for i in contacts)
        fragments.append(dict(donors=contacts, edges=positions, size=len(group),
                              rooted=Chem.MolFragmentToSmiles(cut, atomsToUse=list(group), isomericSmiles=True)))
    return fragments


def classify(mol):
    """Classify connectivity only. A positive result is not a 3-D assignment."""
    if not mol or len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetIsotope() or a.GetAtomMapNum() or a.GetNumRadicalElectrons() or not a.GetAtomicNum()
            for a in mol.GetAtoms()):
        return "unsupported_geometry", []
    pending = [x for x in Chem.FindPotentialStereo(mol) if x.specified != Chem.StereoSpecified.Specified]
    centres = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() not in _METALS:
            continue
        arms = _ligands(mol, a.GetIdx())
        centres.append(dict(index=a.GetIdx(), element=a.GetSymbol(), degree=a.GetDegree(),
                            formal_charge=a.GetFormalCharge(), ligands=arms,
                            groups=sorted(len(arm["donors"]) for arm in arms),
                            donors=sorted(".".join(e[0] for e in arm["edges"]) for arm in arms)))
    if len(centres) != 1:
        return ("linked_centres" if centres else "unsupported_geometry"), centres
    centre = centres[0]
    groups = centre["groups"]
    multidentate = sum(n > 1 for n in groups)
    if multidentate:
        if len(groups) == 1:
            return "single_polydentate", centres
        if multidentate > 1:
            return "several_polydentates", centres
        return "polydentate_plus_single", centres
    if (groups != [1] * 6 or len(pending) != 1 or pending[0].type != Chem.StereoType.Atom_Octahedral
            or pending[0].centeredOn != centre["index"]):
        return "unsupported_geometry", centres
    equivalence = {(item["rooted"], tuple(item["edges"])) for item in centre["ligands"]}
    if len(equivalence) != 1:
        return "different_monodentates", centres
    # Keep a deliberately narrow domain: no donor change, ambiguous remaining
    # stereocentre, multi-atom ligand conformation or multiple attachment.
    if any(arm["size"] != 2 or arm["edges"][0][1] != "SINGLE" for arm in centre["ligands"]):
        return "unsupported_geometry", centres
    return "equivalent_octahedral", centres


def _sites(root, db):
    sites, codes = {}, {}
    for mid, previous, f, z, graph in db.execute("""SELECT s.mid,s.detail,c.formula,c.charge,c.smiles
            FROM recovery_centre_site s JOIN annotation_compound c ON s.mid=c.id
            WHERE s.decision='metal_geometry' ORDER BY s.mid"""):
        mol = _validated((graph, f, z), False)
        group, centres = classify(mol)
        evidence = dict(group=group, centres=centres, formula=f, charge=z, graph=graph, prior=json.loads(previous))
        sites[mid] = (group, evidence)
        if group != "equivalent_octahedral":
            continue
        if Chem.MolToSmiles(mol) != graph:
            sites[mid] = ("noncanonical_drawing", evidence)
            continue
        raw = db.execute("SELECT annotations FROM metabolite WHERE id=?", (mid,)).fetchone()
        refs = json.loads(raw[0]).get("cross_references", {}).get("chebi", []) if raw else []
        if not isinstance(refs, list) or len(refs) != 1:
            sites[mid] = ("no_unique_direct_chebi", evidence)
            continue
        codes[mid] = refs[0]
    if codes:
        wanted = set(codes.values())
        records, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), wanted)
        registry = _registry(root, wanted)
        for mid, code in codes.items():
            evidence = sites[mid][1]
            mol = Chem.MolFromSmiles(evidence["graph"])
            key, inchi = Chem.MolToInchiKey(mol), Chem.MolToInchi(mol)
            status, proof = _witness(records.get(code), registry.get(code, []), evidence["graph"],
                                     evidence["formula"], evidence["charge"], key, inchi)
            evidence.update(chebi=code, inchikey=key, inchi=inchi, receipt=proof, registry=status)
            sites[mid] = ("symmetric" if status == "confirmed" else status, evidence)
    return sites


def _source(record, expected, sites, members, read):
    """Require the original MNX graph, charge and direct ChEBI ID on each symmetric participant."""
    if record.get("source") != "MNX":
        return "not_primary_mnx"
    reason = _original(record, expected, read)
    if reason != "exact_column":
        return reason
    seen = set()
    for code, _, _ in record["terms"]:
        item = members.get(code)
        if not item or item.get("source") != "MNX" or item.get("id") != code:
            return "source_participant_mismatch"
        graph, f, z = read("MNX", code)
        if graph not in sites:
            continue
        site = sites[graph]
        if ((item.get("preferred") or "").upper() != site["chebi"] or item.get("inchikey") != site["inchikey"]
                or (f, z) != (site["formula"], site["charge"])):
            return "unconfirmed_mnx_identity"
        seen.add(graph)
    return "exact_column" if seen == sites.keys() else "missing_symmetric_participant"


def _verify(db, parent, active, sites, read, detail):
    kind, part, raw, stored, strict = db.execute("""SELECT kind,partition,terms,chemical_key,strict_structure
            FROM annotation_equation WHERE id=?""", (parent,)).fetchone()
    target = json.loads(raw)
    detail.update(kind=kind, partition=part, terms=target, stored_id_key=stored)
    if strict or part != "metabolic" or len({k for _, k, _ in target}) != 1:
        return "unsupported_partition_or_status"
    graphs, signed, ledger = {}, [], []
    for m, role, q in target:
        f, z, g = db.execute("SELECT formula,charge,smiles FROM annotation_compound WHERE id=?", (m,)).fetchone()
        if m not in active and not _validated((g, f, z), True):
            detail["invalid_participant"] = m
            return "unverified_fixed_participant"
        graphs[m] = dict(formula=f, charge=z, graph=g)
        signed.append((g, role, Fraction(q)))
        ledger.append((f, z, Fraction(q)))
    # R12 and R13 store non-strict slots by ID; the graph signature is new evidence.
    id_key = signature([("id:" + m, k, Fraction(q)) for m, k, q in target])
    if not id_key or _encode_key(id_key) != stored or not set(active) <= graphs.keys():
        raise ValueError("Changed R13 parent identity: " + parent)
    key = signature(signed)
    detail.update(molecules=graphs, balance=balance(ledger))
    if not key or detail["balance"]:
        return "unbalanced_or_collapsed"
    detail["graph_key"] = _encode_key(key)
    existing = db.execute("SELECT id FROM annotation_equation WHERE chemical_key=?", (detail["graph_key"],)).fetchone()
    if existing:
        detail["existing"] = existing[0]
        return "existing_registered_column"
    by_graph = {sites[m][1]["graph"]: sites[m][1] for m in active}
    if len(by_graph) != len(active):
        return "nonunique_metal_identity"
    detail.update(originals=[], excluded=[])
    for source, code, raw in db.execute("""SELECT o.source,o.accession,s.packet FROM annotation_origin o
            JOIN annotation_source s USING(source,accession) WHERE o.prior_id=? ORDER BY 1,2""", (parent,)):
        packet = json.loads(raw)
        if packet.get("id") != code or packet.get("source") != source:
            raise ValueError("Archive identity changed: " + parent)
        members = {}
        if source == "MNX":
            for accession, _, _ in packet["terms"]:
                row = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                                 (source, accession)).fetchone()
                if row:
                    members[accession] = json.loads(row[0])
        reason = _source(packet, key, by_graph, members, read)
        if reason == "exact_column":
            detail["originals"].append(dict(packet=packet, molecules=members))
        else:
            detail["excluded"].append(dict(source=source, accession=code, reason=reason))
    return "symmetric" if detail["originals"] else "no_matching_original"


def _parents(db, sites):
    confirmed = {item["graph"]: item["chebi"] for result, item in sites.values() if result == "symmetric"}
    read = _source_reader(db, confirmed)
    parents, covered = {}, set()
    for parent, prior, raw in db.execute("SELECT parent,decision,detail FROM recovery_centre ORDER BY parent"):
        record = json.loads(raw)
        active = sorted(record["centres"].keys() & sites.keys())
        if not active:
            continue
        covered.update(active)
        decisions = {m: sites[m][0] for m in active}
        extra = dict(record["others"], **{m: "other_centre" for m in record["centres"] if m not in sites})
        detail = dict(prior=prior, sites=decisions, extra=extra)
        issues = sorted(set(decisions.values()) - {"symmetric"})
        if issues:
            result = "+".join(issues)
        elif extra:
            result = "other_blockers"
        elif record["children"] or prior == "registered":
            result = "prior_registered"
        else:
            result = _verify(db, parent, active, sites, read, detail)
        parents[parent] = result, detail
    if len(sites) != 203 or len(parents) != 435 or covered != sites.keys():
        raise ValueError("Incomplete R13 metal cohort")
    keys = Counter(item["graph_key"] for status, item in parents.values() if status == "symmetric")
    for parent, (status, detail) in parents.items():
        if status == "symmetric" and keys[detail["graph_key"]] != 1:
            parents[parent] = "duplicate_source_column", detail
    return parents


def audit(root, db):
    """Record classifications and exact source evidence only, on a fresh R13 copy."""
    with rdBase.BlockLogs():
        sites = _sites(root, db)
        parents = _parents(db, sites)
    for statement in _SCHEMA.split(";"):
        if statement.strip():
            db.execute(statement)
    db.executemany("INSERT INTO boundary_coordination_site VALUES(?,?,?)",
                   ((m, decision, dump(detail)) for m, (decision, detail) in sites.items()))
    db.executemany("INSERT INTO boundary_coordination VALUES(?,?,?)",
                   ((p, decision, dump(detail)) for p, (decision, detail) in parents.items()))
    return dict(reviewed=len(parents), sites=dict(Counter(status for status, _ in sites.values())),
                decisions=dict(Counter(status for status, _ in parents.values())),
                with_other_blockers=sum(bool(item["extra"]) for _, item in parents.values()),
                chebi_sha256=_CHEBI_SHA)
