"""Explicit, chemistry-only lookup for equations without an in-scope EC."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from rdkit import rdBase

from . import agd_acyl_members as acyl
from . import agd_direct_scope as direct
from . import agd_ontology_context as context
from .agd_unlabelled_paths import add_paths
from .agd_union_prepare import dump


_SCHEMA = (
    """CREATE TABLE unlabelled_route(
       origin TEXT NOT NULL, member TEXT NOT NULL, partition TEXT NOT NULL, relation TEXT NOT NULL,
       PRIMARY KEY(origin,member)) WITHOUT ROWID""",
    """CREATE INDEX unlabelled_member ON unlabelled_route(member,origin)""",
    """CREATE TABLE unlabelled_term(
       member TEXT NOT NULL, mid TEXT NOT NULL, role INTEGER NOT NULL, coefficient TEXT NOT NULL,
       smiles TEXT NOT NULL CHECK(length(smiles)>0), PRIMARY KEY(member,mid,role)) WITHOUT ROWID""",
    """CREATE INDEX unlabelled_mid ON unlabelled_term(mid,member)""",
    """CREATE INDEX unlabelled_graph ON unlabelled_term(smiles,member)""",
    """CREATE TABLE unlabelled_family(
       member TEXT NOT NULL, master TEXT NOT NULL, family TEXT NOT NULL,
       detail TEXT NOT NULL CHECK(json_valid(detail)), PRIMARY KEY(master,member)) WITHOUT ROWID""",
    """CREATE INDEX unlabelled_family_member ON unlabelled_family(member,master)""",
)


def _templates(root, db):
    for k, fingerprint in context._PINS.items():
        if k != context._RECEIPT:
            direct._check(Path(root) / k, fingerprint)
    graph, _ = context.rhea._rhea_index(Path(root))
    templates = {}
    for code, row in graph.items():
        if (row["ec"] or row["complete_structure"] or row["replacement_links"]
                or len(row["participants"]) != 5
                or not all(t["signed_coefficient"] for t in row["participants"])
                or not any("acyl-coa" in t["name"].casefold() for t in row["participants"])):
            continue
        broad = acyl.shared._column(db, row, 1, True)
        if not broad or not (family := acyl._template(db, row, broad)):
            continue
        packet = context.primary.parent._packet(db, code, row)
        if packet != direct._rhea_record(row, packet["raw_refs"]) or packet["classification"]:
            raise ValueError("Different generic source: " + code)
        if family in templates:
            raise ValueError("Repeated broad class: " + family)
        templates[family] = code, row, broad
    if templates.keys() != acyl._TEMPLATES.keys():
        raise ValueError("Missing generic reaction")
    return templates


def _align(family, broad, terms):
    """A signed exact graph is required for every fixed term, including H+."""
    if len(terms) != 5 or len({t["graph"] for t in terms}) != 5 or any(t["role"] for t in terms):
        return
    fixed = {g: (k, q) for k, (q, g, variable) in broad.items() if not variable}
    if not fixed.keys() <= {t["graph"] for t in terms}:
        return
    results = []
    for sign in (1, -1):
        aligned, bindings = {}, {}
        for v in terms:
            q = sign * Fraction(v["q"])
            graph = v["graph"]
            mid, required = fixed.get(graph, (v["mid"], q))
            if q != required or mid in aligned:
                break
            bindings[mid] = v["mid"]
            aligned[mid] = q, graph, False
        else:
            if proof := acyl.compare(family, broad, aligned, sign):
                results.append(dict(proof, bindings=bindings))
    return results[0] if len(results) == 1 else None


def _members(root, db):
    with rdBase.BlockLogs():
        templates = _templates(root, db)
        items = defaultdict(list)
        for rid, mid, role, q, graph, f, z in db.execute("""
            SELECT t.member,t.mid,t.role,t.coefficient,t.smiles,m.formula,m.charge FROM unlabelled_term t
            JOIN acid_active_compound m ON t.mid=m.id JOIN acid_outcome o ON o.id=t.member
            WHERE o.ec='' AND o.partition='metabolic' ORDER BY t.member,t.mid,t.role"""):
            items[rid].append(dict(mid=mid, role=role, q=q, graph=graph, formula=f, charge=z))
        for rid, terms in items.items():
            for family, (code, row, broad) in templates.items():
                proof = _align(family, broad, terms)
                if not proof:
                    continue
                if (direct.balance([(v["formula"], v["charge"], Fraction(v["q"])) for v in terms])
                        or any(direct._strict(v["graph"], v["formula"], v["charge"]) != v["graph"] for v in terms)):
                    raise ValueError("Unverified full column: " + rid)
                proof.update(master=code, generic_equation=row["equation"], terms=terms, ec=None,
                             substrate_direction=None, protein_inferred=False, source_synonym=False,
                             fingerprint=direct._AUDIT_SHA)
                db.execute("INSERT INTO unlabelled_family VALUES(?,?,?,?)", (rid, code, family, dump(proof)))
    return len(items)


def materialize(root, db, report):
    for sql in _SCHEMA:
        db.execute(sql)
    db.execute("""INSERT INTO unlabelled_route
        SELECT id,id,partition,'original' FROM acid_outcome WHERE ec='' AND strict_structure
        UNION SELECT o.id,x.child,o.partition,'verified_instance' FROM acid_outcome o
         JOIN replay_active_instance x ON x.parent=o.id JOIN acid_outcome c ON c.id=x.child
         WHERE o.ec='' AND NOT o.strict_structure AND c.strict_structure AND o.partition=c.partition
        UNION SELECT id,'',partition,'no_verified_structure' FROM acid_outcome
         WHERE ec='' AND NOT strict_structure AND children=0""")
    db.execute("""INSERT INTO unlabelled_term
        SELECT t.equation_id,c.id,t.role,t.q,coalesce(b.graph,c.smiles)
        FROM acid_active_term t JOIN acid_active_compound c ON c.id=t.mid
        LEFT JOIN broad_active_repair b ON b.equation_id=t.equation_id AND b.mid=t.mid
        WHERE t.equation_id IN (SELECT member FROM unlabelled_route WHERE member!='')""")
    verify_columns(db)
    inspected = _members(root, db)
    paths = add_paths(root, db)
    routes = {k: dict(origins=n, links=m) for k, n, m in db.execute("""
        SELECT relation,count(DISTINCT origin),count(*) FROM unlabelled_route GROUP BY 1""")}
    families = dict(db.execute("SELECT family,count(*) FROM unlabelled_family GROUP BY family"))
    report.update(delta=dict(newly_labelled=0, pairs=0, structural_members=sum(families.values())),
                  unlabelled=dict(routes=routes, families=families, direct_review=paths, compared_metabolic=inspected,
                    distinct_members=db.execute("SELECT count(DISTINCT member) FROM unlabelled_term").fetchone()[0],
                    terms=db.execute("SELECT count(*) FROM unlabelled_term").fetchone()[0]))


def verify_columns(db):
    graphs = defaultdict(list)
    for rid, g, role, q in db.execute("SELECT member,smiles,role,coefficient FROM unlabelled_term"):
        graphs[rid].append((g, role, Fraction(q)))
    for rid, key in db.execute("""SELECT id,chemical_key FROM replay_equation WHERE strict_structure
            AND id IN (SELECT member FROM unlabelled_route WHERE member!='')"""):
        if rid not in graphs or direct._encode_key(direct.signature(graphs.pop(rid))) != key:
            raise ValueError("Unverified structural index column: " + rid)
    if graphs:
        raise ValueError("Unexpected non-strict member")
