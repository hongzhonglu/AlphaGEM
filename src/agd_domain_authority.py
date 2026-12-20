"""R16 authority lag: independently registered classes with exact KEGG members.

Only linked original records on unlabelled R15 equations enter this review.
The registered class and its publisher-listed concrete equation are separate
claims. No assay, activity, transfer to a gene, direction or flux is inferred.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from html import unescape
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_domain_references import _labels
from .agd_ec_coverage import _definitions, _PINS
from .agd_expand_ec import _ENZYME
from .agd_expand_stereo import checked
from .agd_ez_catalogue import _read
from .agd_formula_join import balance, signature
from .agd_replay_ec import _NEGATIVE
from .agd_union_catalogue import _encode_key
from .agd_union_external import _parse
from .agd_union_prepare import dump


_FOLDER = Path("outputs/agd-structure-domains-20261220/source-audit")
_PIN = "26b2a5a3fcfdeed28b2fe0262d1f5c5c79934d973379c8bf08f7d387f47714fa"
_KEGG = "https://rest.kegg.jp/get/"
_SCHEMA = (
    """CREATE TABLE domain_authority(equation_id TEXT REFERENCES annotation_equation,
        source TEXT,accession TEXT,raw_ec TEXT,decision TEXT NOT NULL,
        detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(equation_id,source,accession,raw_ec),
        FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID""",
    """CREATE TABLE domain_supplement(equation_id TEXT REFERENCES annotation_equation,
        ec TEXT,definition TEXT NOT NULL,decision TEXT NOT NULL CHECK(decision='current_class_member'),
        detail TEXT NOT NULL CHECK(json_valid(detail)),PRIMARY KEY(equation_id,ec)) WITHOUT ROWID""",
)


def _snapshots(root):
    """A fixed manifest pins receipts, which pin the entire response bodies."""
    folder = root / _FOLDER
    for bundle in json.loads(_read(folder, "authority_manifest.json", _PIN)):
        texts, receipts = {}, {}
        for path, digest in bundle.items():
            name = Path(path).name
            record = json.loads(_read(folder, path + ".json", digest))
            if (name in receipts or record["final"] != record["url"] or not record["date"]
                    or record.get("kept_prefix_before_genes")):
                raise ValueError("Incomplete or redirected primary: " + path)
            raw = _read(folder, path + ".txt", record["sha256"])
            receipts[name] = dict(record, receipt_sha256=digest, file=str(_FOLDER / (path + ".txt")))
            texts[name] = raw.decode("latin1" if name in {"explorenz", "iubmb"} else "utf8")
        yield texts, receipts


def _registration(page):
    text = " ".join(unescape(re.sub(r"<[^>]*>", "", page)).split())
    header = re.findall(r"\bEC ([1-7](?:\.\d+){3}) Accepted name: (.+?) Reaction: (.+?) "
                        r"(?:Other name\(s\)|Systematic name|Comments):", text)
    if len(header) != 1:
        raise ValueError("Ambiguous authority entry")
    ec, name, equation = header[0]
    notes = text.partition("Comments: ")[2].partition(" Links to other databases:")[0]
    history = re.findall(r"\[EC " + re.escape(ec) + r" created (\d{4})\]", text)
    if (len(history) != 1 or not notes or _NEGATIVE.search(notes)
            or re.search(r"\b(?:deleted|transferred|obsolete|withdrawn)\b", text, re.I)):
        raise ValueError("Noncurrent or adverse registration: " + ec)
    return dict(ec=ec, name=name, equation=equation, comments=notes, created=history[0])


def _fields(text):
    """Read complete KEGG records, keeping continuation lines in their field."""
    if not text.rstrip().endswith("///"):
        raise ValueError("Incomplete KEGG record")
    for block in text.split("///")[:-1]:
        fields = defaultdict(list)
        key = None
        for line in block.strip("\n").splitlines():
            if line[:12].strip():
                key = line[:12].strip()
            if not key:
                raise ValueError("Missing KEGG field name")
            fields[key].append(line[12:].strip())
        yield {key: " ".join(parts) for key, parts in fields.items()}


def _references(texts, receipts):
    registration = _registration(texts["iubmb"])
    if registration != _registration(texts["explorenz"]):
        raise ValueError("Inconsistent IUBMB publication")
    ec = registration["ec"]
    enzyme, = _fields(texts["keggec_full"])
    reaction, = _fields(texts["keggr"])
    code = reaction["ENTRY"].split()[0]
    terms, issue = _parse(reaction["EQUATION"], "rest")
    ids = [cid for cid, _, _ in terms]
    if (issue or not re.fullmatch(r"R\d{5}", code)
            or any(role != "0" for _, role, _ in terms)
            or reaction["ENTRY"].split() != [code, "Reaction"]
            or enzyme["ENTRY"].split() != ["EC", ec, "Enzyme"]
            or enzyme["NAME"].split(";")[0] != registration["name"]
            or enzyme["REACTION"] != registration["equation"] + " [RN:" + code + "]"
            or enzyme["ALL_REAC"] != code or ec not in reaction["ENZYME"].split()
            or _NEGATIVE.search(enzyme.get("COMMENT", "") + " " + reaction.get("COMMENT", ""))):
        raise ValueError("Class and concrete KEGG original do not agree")
    for key, sign in (("SUBSTRATE", -1), ("PRODUCT", 1)):
        members = re.findall(r"\[CPD:(C\d{5})\]", enzyme[key])
        if members != [cid for cid, _, q in terms if sign * Fraction(q) > 0]:
            raise ValueError("Conflicting KEGG member roles")
    urls = dict(iubmb="https://iubmb.qmul.ac.uk/enzyme/EC" + ec.replace(".", "/") + ".html",
                explorenz="https://www.enzyme-database.org/query.php?ec=" + ec,
                keggec_full=_KEGG + "ec:" + ec, keggr=_KEGG + "rn:" + code,
                keggc=_KEGG + "+".join("cpd:" + cid for cid in ids))
    urls.update({cid: _KEGG + "cpd:" + cid + "/mol" for cid in ids})
    if urls != {name: r["url"] for name, r in receipts.items()}:
        raise ValueError("Wrong publisher or identifier")
    compounds = {}
    for row in _fields(texts["keggc"]):
        cid, kind = row["ENTRY"].split()
        if cid in compounds or kind != "Compound" or code not in row["REACTION"].split():
            raise ValueError("Unconfirmed compound link: " + cid)
        mol = Chem.MolFromMolBlock(texts[cid])
        if mol is None:
            raise ValueError("Unreadable KEGG MOL: " + cid)
        compounds[cid] = dict(name=row["NAME"].split(";")[0], formula=row["FORMULA"],
                              graph=Chem.MolToSmiles(mol), charge=Chem.GetFormalCharge(mol),
                              inchikey=Chem.MolToInchiKey(mol))
    if set(ids) != compounds.keys():
        raise ValueError("Incomplete KEGG compound set")
    return dict(registration=registration, accession=code, source="KEGG", originals=receipts,
                equation=reaction["EQUATION"], member=reaction["DEFINITION"],
                source_terms=terms, compounds=compounds)


def _verify(db, rid, ec, packet, ref):
    if (packet.get("source") != ref["source"] or packet.get("id") != ref["accession"]
            or ec not in packet.get("ec", ()) or ec != ref["registration"]["ec"]
            or packet.get("issue") or packet.get("projection") or packet.get("selected") != "rest"
            or not packet.get("receipt") or packet.get("equation") != ref["equation"]
            or packet.get("source_equations", {}).get("rest") != ref["equation"]
            or packet.get("terms") != ref["source_terms"]
            or any(ec not in packet.get("ec_evidence", {}).get(k, ()) for k in ("rest", "kegg_link"))):
        return "conflicting_original", {}
    if db.execute("""SELECT reason FROM r7_ec_exception WHERE equation_id=? AND ec=?
            UNION SELECT decision FROM reconcile_ec WHERE equation_id=? AND ec=?
            AND decision IN ('contradicted','disputed_primary','different_principal_equation')""",
                  (rid, ec, rid, ec)).fetchone():
        return "prior_counterevidence", {}
    part, strict, raw, key = db.execute("""SELECT partition,strict_structure,terms,chemical_key
        FROM replay_equation WHERE id=?""", (rid,)).fetchone()
    if not strict or part != "metabolic" or ec.startswith("7."):
        return "not_strict_metabolic", {}
    items = {}
    for cid, _, q in ref["source_terms"]:
        row = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
            WHERE source='KEGG' AND accession=?""", (cid,)).fetchone()
        if not row or row[2]:
            return "unverified_molecule", dict(cid=cid)
        old, mol = json.loads(row[0]), ref["compounds"][cid]
        g, f, z = mol["graph"], mol["formula"], mol["charge"]
        if (old.get("source") != "KEGG" or old.get("id") != cid or old.get("obsolete")
                or (row[1], old.get("formula"), old.get("charge")) != (g, f, z)
                or checked(old.get("smiles"), f, z) != g
                or not mol["inchikey"] or g in items):
            return "changed_molecule", dict(cid=cid)
        items[g] = (f, z, Fraction(q))
    ledger, drawings = [], []
    for mid, k, q in json.loads(raw):
        graph, formula, charge = db.execute("SELECT smiles,formula,charge FROM witness_compound WHERE id=?",
                                            (mid,)).fetchone()
        if (k != 0 or checked(graph, formula, charge) != graph
                or items.pop(graph, None) != (formula, charge, Fraction(q))):
            return "different_column", dict(mid=mid)
        ledger.append((formula, charge, Fraction(q)))
        drawings.append([mid, k, q, graph])
    column = signature([(g, k, Fraction(q)) for m, k, q, g in drawings])
    if items or balance(ledger) or not column or key != _encode_key(column):
        return "incomplete_or_unbalanced", {}
    sides = dict(db.execute("SELECT side,status FROM boundary_active_side WHERE equation_id=?", (rid,)))
    if sides.keys() != {"positive", "negative"}:
        raise ValueError("Missing R15 assay material check: " + rid)
    detail = dict(ref, classification="IUBMB", definition=ref["registration"]["name"],
                  terms=drawings, chemical_key=key, sides=sides, manifest_sha256=_PIN,
                  assay_evidence=False, direction=None, flux_transfer=False)
    return "current_class_member", detail


def audit(root, db):
    """One check for every raw label on an original linked to an R15 EC gap."""
    root = Path(root)
    definitions = _definitions(_read(root, _ENZYME, _PINS["enzyme.dat"]).decode())
    references = {}
    for texts, receipts in _snapshots(root):
        ref = _references(texts, receipts)
        key = (ref["source"], ref["accession"], ref["registration"]["ec"])
        if key in references:
            raise ValueError("Duplicate authority snapshot")
        references[key] = ref
    for sql in _SCHEMA:
        db.execute(sql)
    counts, labels, by_source = Counter(), Counter(), Counter()
    total, seen, additions = 0, set(), {}
    with rdBase.BlockLogs():
        for rid, reason, source, sid, linkage, raw in db.execute("""
                SELECT w.id,w.ec_decision,s.source,s.accession,s.decision,s.packet
                FROM witness_outcome w JOIN annotation_source s ON s.equation_id=w.id
                WHERE w.ec='' AND s.decision IN ('exact','verified_form','new_closed')
                ORDER BY 1,3,4"""):
            total += 1
            record = json.loads(raw)
            if (record["source"], record["id"]) != (source, sid):
                raise ValueError("Source identity mismatch: " + sid)
            for ec in record.get("ec", ()):
                status, target = _labels([ec], definitions)
                verdict, checks = status, {}
                ref = references.get((source, sid, ec))
                if status == "unlisted":
                    if ref is None:
                        verdict = "no_verified_registration"
                    else:
                        verdict, checks = _verify(db, rid, ec, record, ref)
                elif status == "transferred":
                    verdict = "transfer_" + reason
                info = dict(legacy_reason=reason, linkage=linkage, expasy=status,
                            transfer_target=target, checks=checks)
                db.execute("INSERT INTO domain_authority VALUES(?,?,?,?,?,?)",
                           (rid, source, sid, ec, verdict, dump(info)))
                labels[status] += 1
                counts[verdict] += 1
                by_source[source] += 1
                seen.add(rid)
                if verdict == "current_class_member":
                    additions.setdefault((rid, ec), []).append(checks)
    for (rid, ec), records in additions.items():
        proof = records[0]
        if len(records) > 1:
            proof["additional_originals"] = records[1:]
        db.execute("INSERT INTO domain_supplement VALUES(?,?,?,?,?)",
                   (rid, ec, proof["definition"], "current_class_member", dump(proof)))
    return dict(originals=total, labelled_equations=len(seen), raw_labels=sum(labels.values()),
                expasy=dict(labels), decisions=dict(counts), sources=dict(by_source),
                accepted=len(additions), manifest_sha256=_PIN, enzyme_sha256=_PINS["enzyme.dat"])
