"""R11: audit missing equation labels against current, independent originals.

The locator is never evidence. An EC on a registered parent class is not a
direct label of a particular stereoisomer, nor a claim about specificity.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import re

from rdkit import Chem, rdBase

from .agd_ec_coverage import _PINS, _definitions, _resolve
from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_expand_ec import _ENZYME
from .agd_ez_catalogue import _read
from .agd_ez_index import _composition
from .agd_formula_join import balance
from .agd_formula_trace import _check
from .agd_ionic_columns import coarse, match
from .agd_ionic_sites import prove
from .agd_reconcile_ec import _BROAD, _direct, _notes, _profiles
from .agd_replay_descriptors import conflict
from .agd_union_catalogue import _scope, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_variant_cofactors import _authorities, _clauses
from .agd_variant_ec import _links
from .agd_variant_sources import _ontology


_SCHEMA = """
CREATE TABLE replay_ec(equation_id TEXT REFERENCES annotation_equation,ec TEXT,source_id TEXT,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,ec,source_id)) WITHOUT ROWID;
CREATE TABLE replay_ec_gap(equation_id TEXT PRIMARY KEY REFERENCES annotation_equation,
    decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
CREATE TABLE replay_ec_source(source_id TEXT PRIMARY KEY,decision TEXT NOT NULL,
    detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID;
"""
_NEGATIVE = re.compile(r"\b(?:no activity|does not|inactive|cannot|not accepted|"
                       r"not (?:a |an )?substrate|not act|not oxidiz|not hydrolyz)", re.I)
_MARKED = re.compile(r"\b(?:label(?:l)?ed|deuterated|tritiated|racemic|racemate|mixture|DL)\b|"
                     r"(?:\b|\()1[34578]\)?(?:C|N|O)\b|\bD\d+\b|±", re.I)
_PROTON = {"Rhea": "CHEBI:15378", "KEGG": "C00080"}


@lru_cache(32768)
def _key(graph):
    mol = Chem.MolFromSmiles(graph)
    return Chem.MolToInchiKey(mol) if mol else ""


def _member(record, parent, child, graph, entries):
    """Require exact graph, formula, charge and full key on both OWL nodes."""
    for cid, smiles in ((parent, record["smiles"]), (child, graph)):
        raw = entries.get(cid, {})
        if (not raw.get("smiles_string") or not raw.get("inchi_key_string")
                or raw["inchi_key_string"] != _key(smiles)
                or str(raw.get("charge")) != str(record["charge"])
                or _composition(raw.get("generalized_empirical_formula")) != _composition(record["formula"])):
            return False
        mol = Chem.MolFromSmiles(raw["smiles_string"])
        if not mol or Chem.MolToSmiles(mol) != Chem.MolToSmiles(Chem.MolFromSmiles(smiles)):
            return False
    return True


def _free_center(graph, sites):
    """The single unresolved carbon must be a cyclic hemiacetal or hemiketal."""
    if len(sites) != 1 or len(sites[0]["source"]) != 1:
        return False
    mol = Chem.MolFromSmiles(graph)
    c = mol.GetAtomWithIdx(sites[0]["source"][0])
    if (c.GetAtomicNum() != 6 or c.GetFormalCharge() or not (c.IsInRingSize(5) or c.IsInRingSize(6))
            or c.GetHybridization() != Chem.HybridizationType.SP3):
        return False
    oxygens = [o for o in c.GetNeighbors() if o.GetAtomicNum() == 8 and not o.GetFormalCharge()]
    return (len(oxygens) == 2 and any(o.GetDegree() == 1 and o.GetTotalNumHs() == 1 for o in oxygens)
            and any(o.GetDegree() == 2 and mol.GetBondBetweenAtoms(c.GetIdx(), o.GetIdx()).IsInRing()
                    for o in oxygens))


def _membership(source, slots, nodes, entries, children):
    variable = [r for r in slots if r["evidence"]["stereo"]]
    if not variable:
        return "r11_current", {}
    # Two independent class memberships do not establish their combination
    # or permit an unnoticed alpha/beta switch across a phosphorylation.
    if source != "Rhea" or len(variable) != 1:
        return "no_joint_class_evidence", {}
    row, = variable
    parent, proof = row["mid"], row["evidence"]
    packet = nodes[parent]
    if (abs(Fraction(row["coefficient"])) != 1 or proof["forward"]
            or not _free_center(packet["smiles"], proof["stereo"])):
        return "unresolved_configuration", {}
    found = [cid for cid in sorted(children.get(parent, ()))
             if _member(packet, parent, cid, proof["projected"], entries)]
    if len(found) != 1:
        return "no_unique_registered_member", dict(children=found)
    return "r11_member", dict(parent=parent, child=found[0], relation="rdfs:subClassOf")


def _eligibility(source, code, row, ec, definitions, links, versions):
    _, reason = _resolve(definitions, ec)
    if reason != "current":
        return reason
    if not _direct(source, code, row, ec, links, versions):
        return "no_current_primary"
    if ec.startswith("7.") or row.get("transport") or any(str(k) != "0" for _, k, _ in row["terms"]):
        return "requires_topology"
    if source == "Rhea":
        return "" if ec in row.get("classification", ()) else "no_primary_classification"
    terms, issue = _parse(row["equation"], "rest")
    if (issue or not row.get("receipt") or row.get("selected") != "rest" or terms != row["terms"]
            or row.get("source_equations", {}).get("rest") != row["equation"]
            or ec not in row.get("ec_evidence", {}).get("rest", ())):
        return "no_independent_rest_equation"
    return ""


def _scope_check(source, row, ec, clauses, notes, authorities):
    """Check current catalytic scope independently of the stored reaction ID."""
    comments = notes.get(ec, "")
    if _NEGATIVE.search(comments):
        return "negative_publisher_note"
    if source == "Rhea":
        return "" if row["equation"] in clauses.get(ec, ()) else "not_current_main_clause"
    # A nominated alternative requires both the current KEGG original
    # and an explicit alternative scope with the same redox pair in ENZYME.
    required = {tuple(sorted(_profiles(terms))) for _, _, terms in authorities.get(ec, ())}
    labels = {"C00003": "CHEBI:57540", "C00004": "CHEBI:57945",
              "C00006": "CHEBI:58349", "C00005": "CHEBI:57783"}
    observed = _profiles([(labels.get(m, m), k, Fraction(q)) for m, k, q in row["terms"]])
    if not observed or tuple(sorted(observed)) not in required:
        return "unverified_or_different_redox_pair"
    if not _BROAD.search(comments):
        return "alternate_scope_not_explicit"
    return ""


def _register(db, source, graphs, names):
    nodes = {}
    for code, raw, graph in db.execute("""SELECT accession,packet,graph FROM annotation_molecule
            WHERE source=? AND issue IN ('','graph_formula_charge_or_stereo')""", (source,)):
        row = json.loads(raw)
        if (row.get("obsolete") or row.get("id") != code or row.get("source") != source
                or not row.get("smiles") or row.get("charge") is None or not _composition(row.get("formula"))):
            continue
        g = graph or row["smiles"]
        if (g == "[H+]") != (code == _PROTON[source]):
            continue
        if g == "[H+]" and (row["formula"] != "H" or row["charge"] != 1
                            or _key(row["smiles"]) != _key(g)):
            continue
        if code in graphs:
            raise ValueError("Non-independent molecule namespace: " + code)
        nodes[code] = row
        graphs[code] = g, row["formula"], int(row["charge"])
        names[code] = row.get("name") or ""
    return nodes


def _check_slots(source, slots, nodes, graphs, names):
    for item in slots:
        code, mid, evidence = item["mid"], item["target"], item["evidence"]
        raw, target = nodes[code], graphs[mid][0]
        if (_MARKED.search(names[mid]) or _MARKED.search(names[code])
                or conflict(names[code], raw["smiles"], evidence["projected"])
                or conflict(names[mid], target, target)):
            return "descriptor_conflict"
        if source == "Rhea":
            key = raw.get("inchikey")
            if not key or _key(raw["smiles"]) != key or _key(graphs[code][0]) != key:
                return "unconfirmed_publisher_key"
        else:
            # Historical molecule keys identify the target drawn at its own
            # charge. They may not replace a current reaction record.
            key = raw.get("historical_inchikey")
            if (not key or _key(target) != key or _key(raw["smiles"])[:-2] != key[:-2]
                    or _key(graphs[code][0])[:-2] != key[:-2]):
                return "unconfirmed_archive_key"
    return ""


def _review(root, db, targets, graphs, names, verdicts):
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    authorities = _authorities(db, set(clauses), clauses)
    links = _links(root)
    versions = dict(db.execute("SELECT accession,decision FROM variant_kegg"))
    opposed = set(db.execute("""WITH adverse AS (
        SELECT equation_id,ec FROM reconcile_ec
        WHERE decision IN ('contradicted','disputed_primary','different_principal_equation')
        UNION SELECT equation_id,ec FROM r7_ec_exception)
        SELECT * FROM adverse UNION SELECT x.child,a.ec FROM expansion_instance x
        JOIN adverse a ON a.equation_id=x.parent"""))
    nodes = {source: _register(db, source, graphs, names) for source in ("Rhea", "KEGG")}
    entries, children = _ontology(_check(root / _CHEBI, _CHEBI_SHA), set(nodes["Rhea"]))

    @lru_cache(None)
    def witness(mid, target):
        return prove(names[mid], graphs[mid], graphs[target])

    for source, code, raw in db.execute("""SELECT source,accession,packet FROM annotation_source
            WHERE source IN ('Rhea','KEGG') AND json_array_length(packet,'$.ec')>0 ORDER BY 1,2"""):
        sid = source + ":" + code
        row = json.loads(raw)
        issues = {ec: _eligibility(source, code, row, ec, definitions, links, versions) for ec in row["ec"]}
        eligible = [ec for ec, issue in issues.items() if not issue]
        issue, terms = _typed_terms(row)
        reason = _scope(row) or issue
        matches = []
        if not reason:
            if not eligible:
                reason = "no_current_label"
            elif any(m not in nodes[source] for m, k, q in terms):
                reason = "missing_molecule"
            elif balance([(*graphs[m][1:], q) for m, k, q in terms]):
                reason = "unbalanced_source"
            else:
                matches = targets.get(coarse(terms, graphs), ())
                reason = "compared" if matches else "no_gap_with_same_column"
        db.execute("INSERT INTO replay_ec_source VALUES(?,?,?)",
                   (sid, reason, dump(dict(labels=issues, targets=len(matches)))))
        for rid, target in matches:
            result, proof = match(terms, target, graphs, witness)
            if result == "verified_column":
                result = _check_slots(source, proof["slots"], nodes[source], graphs, names)
                if not result:
                    result, proof["member"] = _membership(source, proof["slots"], nodes[source], entries, children)
            for ec in sorted(eligible):
                status = result
                if (rid, ec) in opposed:
                    status = "prior_counterevidence"
                elif status in {"r11_current", "r11_member"}:
                    status = _scope_check(source, row, ec, clauses, notes, authorities) or status
                detail = dict(proof=proof, equation=row["equation"], receipt=row.get("receipt"),
                              clauses=sorted(clauses.get(ec, ())), comments=notes.get(ec, ""))
                db.execute("INSERT INTO replay_ec VALUES(?,?,?,?,?)", (rid, ec, sid, status, dump(detail)))
                verdicts[rid][status] += 1


def audit(root, db):
    """Run once on an R10 copy. Audit every gap, including unsupported topologies."""
    db.executescript(_SCHEMA)
    graphs, names = {}, {}
    for mid, name, f, z, g in db.execute("SELECT * FROM annotation_compound"):
        graphs[mid], names[mid] = (g, f, z), name
    targets, gaps, verdicts = defaultdict(list), {}, defaultdict(Counter)
    with rdBase.BlockLogs():
        for rid, p, strict, labels, raw in db.execute("""SELECT id,partition,strict_structure,lookup_ec,terms
                FROM annotation_inventory WHERE verified_scope_ec='' ORDER BY id"""):
            if labels:
                gaps[rid] = "previous_scope_or_number_conflict"
            elif not strict:
                gaps[rid] = "incomplete_structure"
            elif p != "metabolic":
                gaps[rid] = "requires_topology"
            else:
                terms = [(m, k, Fraction(q)) for m, k, q in json.loads(raw)]
                if balance([(*graphs[m][1:], q) for m, k, q in terms]):
                    raise ValueError("Unbalanced registered equation: " + rid)
                key = coarse(terms, graphs)
                if key:
                    targets[key].append((rid, terms))
                gaps[rid] = "no_matching_primary_column" if key else "unresolved_locator"
        _review(root, db, targets, graphs, names, verdicts)
    for rid, counts in verdicts.items():
        gaps[rid] = ("current" if counts["r11_current"] else "member" if counts["r11_member"]
                     else "comparisons_rejected")
    db.executemany("INSERT INTO replay_ec_gap VALUES(?,?,?)",
                   ((rid, label, dump(dict(verdicts[rid]))) for rid, label in gaps.items()))
    db.execute("""INSERT INTO annotation_ec
        SELECT equation_id,ec,decision,source_id,ec,'current' FROM replay_ec
        WHERE decision IN ('r11_current','r11_member')""")
    return dict(reviewed=len(gaps), decisions=dict(Counter(gaps.values())),
                sources=dict(db.execute("SELECT decision,count(*) FROM replay_ec_source GROUP BY 1")),
                trials=dict(db.execute("SELECT decision,count(*) FROM replay_ec GROUP BY 1")),
                pairs=db.execute("""SELECT count(*) FROM (SELECT DISTINCT equation_id,ec FROM replay_ec
                        WHERE decision IN ('r11_current','r11_member'))""").fetchone()[0],
                enzyme_sha256=_PINS["enzyme.dat"], kegg_sha256=_PINS["kegg-ec-reaction.tsv"],
                chebi_sha256=_CHEBI_SHA)
