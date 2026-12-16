"""Read the frozen source ledgers. Only whole-equation witnesses may add a link."""

from collections import Counter, defaultdict
import csv
from fractions import Fraction
import json
import re

from rdkit import Chem, rdBase

from .agd_source_resolution import _AUDIT_FILE, resolve_rhea
from .plmsearch_pipeline import file_sha256


def _fixed_h(smiles):
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(smiles)
        return Chem.MolToInchiKey(mol, options="/FixedH") if mol else None


def _seed_equation(db, rid, record):
    """Replay the v2.7 signed projection, including already audited proton edits."""
    proof = record.get("whole_equation_proof", {})
    if proof.get("role_map") != {"0": 0}:
        return False
    if (record["relation"] == "agd_verified_relative_proton_form_and_clear_ec"
            and (proof.get("residual_by_role") != {"0": "0"} or not proof.get("atom_edits"))):
        return False
    scale = Fraction(proof["signed_scale"])
    if not scale:
        return False
    slots, target = Counter(), Counter()
    for item in record["source_slots"]:
        if item["role"] != 0 or not item["fixed_h_key"]:
            return False
        slots[item["fixed_h_key"]] += Fraction(item["coefficient"])
    proton = _fixed_h("[H+]")
    for edit in proof.get("atom_edits", []):
        if (edit["role"] != 0 or slots[edit["source"]] != Fraction(edit["coefficient"])
                or _fixed_h(edit["source_to_target"]["edited_source_smiles"]) != edit["target"]
                or _fixed_h(edit["target_to_source"]["edited_source_smiles"]) != edit["source"]):
            return False
        value = slots.pop(edit["source"])
        slots[edit["target"]] += value
        slots[proton] -= value * Fraction(edit["hydrogen_and_charge_delta"])
    for graph, coefficient, role in db.execute("""
        SELECT c.smiles, t.coefficient, t.role FROM term t JOIN compound c USING(metabolite_id)
        WHERE t.reaction_id=?
    """, (rid,)):
        if role or not (key := _fixed_h(graph)):
            return False
        target[key] += Fraction(coefficient)
    return bool(target) and {k: v * scale for k, v in slots.items() if v} == dict(target)


def _seed_witnesses(db, master, wanted):
    """Require the accepted intake, source ledger and v2.7 reaction to agree."""
    links = master.db.execute("""
        SELECT s.source_id, s.reaction_id, s.relation, i.details, a.named_ec_evidence,
               a.source_ec, r.annotations
        FROM source_reaction s JOIN modelseed_intake_v22 i
             ON s.source_id=i.source_id AND s.reaction_id=i.target_reaction AND i.outcome=s.relation
        JOIN annotation_record a ON a.source='modelseed' AND a.source_id=s.source_id
        JOIN reaction r ON r.id=s.reaction_id
        WHERE s.source='modelseed' AND s.relation IN
         ('agd_exact_signed_equation_and_clear_ec','agd_verified_relative_proton_form_and_clear_ec')
    """)
    for sid, rid, relation, details, named, declared, annotation in links:
        codes = set(json.loads(details)["ec"])
        if len(codes) != 1 or not codes & wanted:
            continue
        ec, = codes
        authorities = json.loads(named)
        references = [set(v) for v in authorities.values()]
        if json.loads(declared):
            references.append(set(json.loads(declared)))
        result = "inconsistent_ec_evidence"
        if references and all(x == codes for x in references):
            records = [r for r in json.loads(annotation)["source_records"]
                       if r["database"] == "ModelSEED" and r["accession"] == sid
                       and r["relation"] == relation and set(r.get("ec", [])) == codes]
            if len(records) == 1 and _seed_equation(db, rid, records[0]):
                result = "verified"
            else:
                result = "missing_or_inconsistent_equation_proof"
        yield ec, "modelseed_equation", sid, result, [rid]
        for external in authorities:
            yield ec, "named_ec", external, "annotation_not_equation", [rid]


def _rhea_witnesses(master, root, wanted):
    with (root / _AUDIT_FILE).open(encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            for ec in set(record["ec"]) & wanted:
                mid = record["master_id"]
                targets = []
                if record["rhea_status"] != "Approved":
                    result = "unapproved"
                elif not record["complete_structure"]:
                    result = "not_concrete"
                elif set(record["ec"]) != {ec}:
                    result = "ambiguous_ec"
                else:
                    check = resolve_rhea(master, mid, resource_root=root)
                    result = check["reason"]
                    if check["status"] == "resolved" and check["equation_check"] == "verified":
                        result, targets = "verified", [check["reaction_id"]]
                yield ec, "rhea_equation", mid, result, targets


def _cross_references(kegg, mnx, seed_manifest, wanted):
    """Search the frozen raw EC declarations; accessions alone cannot prove identity."""
    with kegg.open(encoding="utf-8") as stream:
        for ec, rxn in csv.reader(stream, delimiter="\t"):
            if ec.removeprefix("ec:") in wanted:
                yield ec[3:], "kegg", rxn[3:]
    with mnx.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            row = line.rstrip("\n").split("\t")
            for ec in set(row[3].split(";")) & wanted:
                yield ec, "mnx", row[0]
    for item in json.loads(seed_manifest.read_text(encoding="utf-8"))["files"]:
        if not re.fullmatch(r"Biochemistry/reaction_[0-9]+\.tsv", item["path"]):
            continue
        path = seed_manifest.parent / item["path"]
        if file_sha256(path) != item["sha256"]:
            raise ValueError(f"ModelSEED snapshot mismatch: {path.name}")
        with path.open(encoding="utf-8") as stream:
            for row in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
                if row["is_obsolete"] == "0":
                    for ec in set(row["ec_numbers"].split(";")) & wanted:
                        yield ec, "seed", row["id"]


def gap_evidence(db, master, root, kegg, mnx, seed_manifest, wanted):
    """Yield (EC, source, accession, assessment, AGD IDs) for all matching rows."""
    by_id = defaultdict(set)
    for ns, name, rid in master.db.execute("""
        SELECT namespace, accession, reaction_id FROM reaction_accession
        WHERE namespace IN ('seed','kegg','mnx')
    """):
        by_id[ns, name].add(rid)
    for ec, namespace, name in _cross_references(kegg, mnx, seed_manifest, wanted):
        targets = sorted(by_id[namespace, name])
        yield ec, namespace, name, "xref_only" if targets else "no_agd_xref", targets
    for ec, family, rid in master.db.execute("""
        SELECT a.ec,a.family_id,t.reaction_id
        FROM annotation_family a LEFT JOIN family_target t USING(family_id)
    """):
        if ec in wanted:
            yield ec, "family", family, "family_only", [rid] if rid else []
    yield from _rhea_witnesses(master, root, wanted)
    yield from _seed_witnesses(db, master, wanted)
