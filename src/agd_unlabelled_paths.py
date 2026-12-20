"""Direct chemistry links with no EC on either side. Do not flatten compartments."""
from collections import Counter
import json
from pathlib import Path

from rdkit import rdBase

from . import agd_class_paths as paths
from . import agd_direct_scope as direct
from . import agd_primary_classes as primary
from .agd_union_prepare import dump


def _review(db, outer, inner, sign, rid, owl, parents):
    code, master = inner["master_id"], outer["master_id"]
    aliases = [0, 1, 2, 3] if sign == 1 else [0, 2, 1, 3]
    proof = dict(source=code, master=master, generic_equation=outer["equation"], source_equation=inner["equation"],
                 sign=sign, direction_links=[[inner["direction_aliases"][i], outer["direction_aliases"][j]]
                                             for i, j in enumerate(aliases)],
                 ec=None, protein_inferred=False, substrate_direction=None, source_synonym=False,
                 flux_transfer=False, fingerprint=direct._RDF_SHA)
    for row in (outer, inner):
        node, packet = paths._master(db, row, [], {})
        if node["issues"]:
            return node["issues"][0], proof
        if packet["classification"] or row["ec"]:
            return "source_has_classification", proof
        if missing := paths._drawings(db, row, owl):
            return "unverified_drawing", dict(proof, missing=missing)
    if not inner["complete_structure"]:
        return "nonconcrete_source", proof
    terms, issue = primary._terms(db, inner, owl, {})
    if issue:
        return "source_identity_gap", dict(proof, issue=issue)
    target = direct._cols(db, rid)
    if (any(t["role"] for t in target["terms"]) or target["partition"] != "metabolic"
            or len({t["graph"] for t in target["terms"]}) != len(target["terms"])):
        return "requires_separate_topology", proof
    if len(terms) != len(target["terms"]):
        identity = paths._single_proton(terms, target["terms"])
        if not identity:
            return "different_registered_stoichiometry", proof
        sense = identity["forward"]["scale"]
    else:
        try:
            sense, identity = primary.classes._identity(terms, target, owl, db)
        except ValueError as exc:
            return "different_registered_identity", dict(proof, issue=str(exc))
    result = paths._chemistry(db, outer, inner, sign, parents)
    return result["state"], dict(proof, identity=identity, registered_sign=sense, chemistry=result["proof"])


def add_paths(root, db):
    db.execute("""CREATE TABLE unlabelled_review(
        member TEXT NOT NULL,source TEXT NOT NULL,master TEXT NOT NULL,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(member,source,master)) WITHOUT ROWID""")
    missing = dict(db.execute("""SELECT s.accession,o.id FROM annotation_source s JOIN acid_outcome o
        ON o.id=s.equation_id WHERE s.source='Rhea' AND o.ec='' AND o.strict_structure"""))
    rows = [(p, c, s, missing[c["master_id"]]) for p, c, s in primary.parent._edges(root)
            if c["master_id"] in missing and not p["ec"] and not c["ec"]]
    ids = {t["accession"] for p, c, _, _ in rows for item in (p, c) for t in item["participants"]
           if t["accession"].startswith("CHEBI:")}
    owl = primary.classes._ontology(root, ids)
    parents, _ = primary.substitution._ontology(Path(root) / direct._CHEBI, ids)
    counts = Counter()
    with rdBase.BlockLogs():
        for outer, inner, sign, rid in rows:
            code, master = inner["master_id"], outer["master_id"]
            state, detail = _review(db, outer, inner, sign, rid, owl, parents)
            counts[state] += 1
            db.execute("INSERT INTO unlabelled_review VALUES(?,?,?,?,?)", (rid, code, master, state, dump(detail)))
            if state != "verified":
                continue
            existing = db.execute("SELECT detail FROM unlabelled_family WHERE master=? AND member=?",
                                  (master, rid)).fetchone()
            if existing:
                item = json.loads(existing[0])
                if "direct_evidence" in item:
                    raise ValueError("Duplicate primary witness")
                item.update(direct_evidence=detail)
                db.execute("UPDATE unlabelled_family SET detail=? WHERE master=? AND member=?",
                           (dump(item), master, rid))
            else:
                db.execute("INSERT INTO unlabelled_family VALUES(?,?,?,?)",
                           (rid, master, "direct_chemical_subclass", dump(detail)))
    return dict(counts)
