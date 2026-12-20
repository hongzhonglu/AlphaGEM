"""R20: recover labels by current *whole* equations, not old rejected IDs.

Scope is a database assertion only. Never manufacture a molecule, open a
bound, choose a substrate direction or infer activity from an EC number.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_domain_references import _originals
from .agd_ec_evidence import _RDF_FILE, _RDF_SHA
from .agd_ez_catalogue import _SPROT, _SPROT_SHA
from .agd_expand_witness import _strict
from .agd_formula_join import balance, signature
from .agd_formula_residual import _edit
from .agd_reconcile_stereo import _graph, _protons
from .agd_replay_ec import (
    _CHEBI, _CHEBI_SHA, _ENZYME, _NEGATIVE, _PINS, _check, _clauses, _composition,
    _definitions, _eligibility, _free_center, _key, _links, _member, _notes, _ontology,
    _read, _resolve,
)
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA
from .agd_union_catalogue import _encode_key, _tautomer
from .agd_union_mnx import _rhea_record
from .agd_union_prepare import dump
from .agd_variant_ec import _KEGG, _SHA
from .agd_witness_labels import _same_owl


_DIR = "outputs/agd-direct-scope-20261221/"
_PINS_EXTRA = {_DIR + "receipt.json": "7a49b24603394ae0cf5bbdb8a75d32fdf8a4d20aaab7c16663f5724520e74c57",
               _CHEBI: _CHEBI_SHA, _ENZYME: _PINS["enzyme.dat"], _RDF_FILE: _RDF_SHA,
               _AUDIT_FILE: _AUDIT_SHA, _SPROT: _SPROT_SHA, _KEGG: _SHA}
_SCHEMA = """CREATE TABLE direct_scope(
    equation_id TEXT REFERENCES annotation_equation,source TEXT,accession TEXT,raw_ec TEXT,
    ec TEXT NOT NULL,decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
    PRIMARY KEY(equation_id,source,accession,raw_ec),
    FOREIGN KEY(source,accession) REFERENCES annotation_source) WITHOUT ROWID"""


def _aliases(db, definitions):
    rows = {}
    for s, a, verdict, rid, part, strict, raw, basis in db.execute("""
        SELECT s.source,s.accession,s.decision,o.id,o.partition,o.strict_structure,s.packet,a.basis
        FROM annotation_origin a JOIN annotation_source s USING(source,accession)
        JOIN cross_outcome o ON a.prior_id=o.id
        WHERE o.ec='' AND s.equation_id IS NULL AND json_array_length(s.packet,'$.ec')>0
        ORDER BY 1,2,4"""):
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (s, a):
            raise ValueError("Changed old source: " + a)
        for label in packet["ec"]:
            ec, state = _resolve(definitions, label)
            rows[rid, s, a, label] = dict(prior=verdict, origin=json.loads(basis),
                                          old_equation=packet["equation"], partition=part,
                                          strict_structure=bool(strict), normalization=state, ec=ec or "")
    return rows


def _polymers(root, pins):
    """Link Rhea repeat slots back to released ChEBI classes, never by name."""
    path = _DIR + "receipt.json"
    pool = {}
    for receipt in json.loads(_read(root, path, pins[path])):
        code = receipt["id"]
        name = _DIR + str(code) + ".json"
        pins[name] = receipt["sha256"]
        record = json.loads(_read(root, name, pins[name]))
        cid = record["chebi_accession"]
        if (record["id"] != code or cid != f"CHEBI:{code}" or not record["is_released"]
                or record["modified_on"] != receipt["version"]
                or receipt["url"] != f"https://www.ebi.ac.uk/chebi/backend/api/public/compound/{code}/"):
            raise ValueError("Changed ChEBI release")
        pool[cid] = record
    records = {}
    with gzip.open(_check(root / _RDF_FILE, _RDF_SHA), "rt") as stream:
        for line in stream:
            if match := re.search(r"<rh:accession>(POLYMER:\d+)</rh:accession>", line):
                lines = []
                for line in stream:
                    if line.startswith("</rdf:Description>"):
                        break
                    lines.append(line)
                raw = "".join(lines)
                keys = re.findall(r'<rh:underlyingChebi rdf:resource="[^"]+/CHEBI_(\d+)"/>', raw)
                if len(keys) == 1 and (cid := "CHEBI:" + keys[0]) in pool:
                    if "<rh:polymerizationIndex>n</rh:polymerizationIndex>" not in raw:
                        raise ValueError("Unconfirmed repeat counter")
                    records[match[1]] = pool[cid]
    if {item["chebi_accession"] for item in records.values()} != pool.keys():
        raise ValueError("Incomplete ChEBI/Rhea polymer linkage")
    return records


def _cols(db, rid):
    raw, strict, key, part, ready, kind = db.execute("""
        SELECT terms,strict_structure,chemical_key,partition,ez_ready,kind
        FROM replay_equation WHERE id=?""", (rid,)).fetchone()
    slots = []
    for m, role, q in json.loads(raw):
        graph, f, z, name = db.execute(
            "SELECT smiles,formula,charge,name FROM finite_compound WHERE id=?", (m,)).fetchone()
        if not graph or _strict(graph, f, z) != graph:
            raise ValueError("Unverified registered molecule: " + m)
        slots.append(dict(mid=m, role=role, q=q, graph=graph, formula=f, charge=z, name=name))
    sig = signature([(v["graph"], v["role"], Fraction(v["q"])) for v in slots])
    if (not strict or not sig or _encode_key(sig) != key
            or balance([(v["formula"], v["charge"], Fraction(v["q"])) for v in slots])):
        raise ValueError("Changed complete column: " + rid)
    sides = {side: dict(status=status, **json.loads(detail)) for side, status, detail in db.execute(
        "SELECT side,status,detail FROM finite_active_side WHERE equation_id=?", (rid,))}
    return dict(terms=slots, chemical_key=key, partition=part, ez_ready=bool(ready),
                kind=kind, active_side=sides, assay_direction=None, flux_transfer=False)


@lru_cache(None)
def _ion(a, b, *, archived=False):
    """Atom-by-atom H/Q edits in both directions; only a terminal =NH may collapse."""
    if a == b:
        return dict(mode="identical")
    if not a or not b or not _key(a) or _key(a)[:-1] != _key(b)[:-1]:
        return None
    x, y = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    pending = [s for s in Chem.FindPotentialStereo(x) if s.specified != Chem.StereoSpecified.Specified]
    target = [s for s in Chem.FindPotentialStereo(y) if s.specified != Chem.StereoSpecified.Specified]
    if target or x.GetNumAtoms() != y.GetNumAtoms() or x.GetNumBonds() != y.GetNumBonds():
        return None
    # A terminal =NH2+ has no geometrical isomer. A stereocentre on carbon
    # or a nonterminal imine cannot disappear through this test.
    sites = []
    for site in pending:
        if not archived or site.type != Chem.StereoType.Bond_Double:
            return None
        bond = x.GetBondWithIdx(site.centeredOn)
        nitrogens = [n.GetIdx() for n in (bond.GetBeginAtom(), bond.GetEndAtom())
                     if n.GetAtomicNum() == 7 and n.GetDegree() == n.GetTotalNumHs() == 1]
        if len(nitrogens) != 1:
            return None
        sites.extend(nitrogens)
    query = Chem.RWMol(x)
    for atom in x.GetAtoms():
        query.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]"))
    for order in y.GetSubstructMatches(query, uniquify=False, maxMatches=0):
        if any(y.GetAtomWithIdx(order[n]).GetTotalNumHs() != 2 for n in sites):
            continue
        edits = _edit(x, y, order)
        undo = _edit(y, x, sorted(range(len(order)), key=order.__getitem__))
        if edits and undo:
            return dict(mode="atom_hq", forward=edits, reverse=undo, mapping=order, terminal_n=sites)
    return None


@lru_cache(None)
def _acid_bridge(a, b):
    """Enolate representation: replay one localized edit and reversible keto/enol shift."""
    if not _key(a) or _key(a)[:-1] != _key(b)[:-1]:
        return None
    base = Chem.MolFromSmiles(b)
    hits = []
    for oxygen, carbon, nitrogen in base.GetSubstructMatches(Chem.MolFromSmarts("[O-;D1]-[c]:[nH0]")):
        mol = Chem.RWMol(base)
        site = mol.GetAtomWithIdx(oxygen)
        site.SetFormalCharge(0)
        site.SetNumExplicitHs(1)
        Chem.SanitizeMol(mol)
        acid = Chem.MolToSmiles(mol)
        if (shift := _tautomer(a, acid)) and (edit := _protons(acid, b)):
            hits.append(dict(mode="enolate_hq", site=[oxygen, carbon, nitrogen],
                             tautomer=shift, edit=edit))
    return hits[0] if len(hits) == 1 else None


def _chemical_form(a, b):
    if proof := _ion(a, b):
        return proof
    for x, y in ((a, b), (b, a)):
        if proof := _acid_bridge(x, y):
            return proof
    return None


def _unique_pairs(left, right, compare):
    """Every non-proton signed slot must participate in one unique pairing."""
    if len(left) != len(right) or not left:
        return None
    solutions = []
    for scale in (1, -1):
        used, proofs = set(), []
        for a in left:
            matches = []
            for b in right:
                if Fraction(a["q"]) * scale != Fraction(b["q"]):
                    continue
                if proof := compare(a, b):
                    matches.append(dict(source=a["mid"], target=b["mid"], evidence=proof))
            if len(matches) != 1 or matches[0]["target"] in used:
                break
            used.add(matches[0]["target"])
            proofs.extend(matches)
        else:
            # A change in uracil representation on *one* side only is not
            # a certificate that the same moiety has been carried through.
            enol = [p for p in proofs if p["evidence"]["mode"] == "enolate_hq"]
            if enol and (len(enol) != 2 or sum(Fraction(b["q"]) for b in right
                          if any(p["target"] == b["mid"] for p in enol)) != 0):
                continue
            solutions.append(dict(scale=scale, slots=proofs))
    return solutions[0] if len(solutions) == 1 else None


def _nonproton(terms):
    return [v for v in terms if v["graph"] != "[H+]"]


@lru_cache(None)
def _guanidinium(neutral, charged):
    """Collision proof only. Preserve an existing C=N descriptor on the
    localized resonance contributor; never infer it from the NH2+ drawing.
    """
    if not _key(neutral) or _key(neutral)[:-1] != _key(charged)[:-1]:
        return None
    a, b = Chem.MolFromSmiles(neutral), Chem.MolFromSmiles(charged)
    guanidine = Chem.MolFromSmarts("[NH2;+0]-[C;X3](-[N])=[N;H0;+0]-[#6]")
    guanidinium = Chem.MolFromSmarts("[NH2+]=[C;X3](-[N])-[NH;+0]-[#6]")
    if not a.HasSubstructMatch(guanidine) or not b.HasSubstructMatch(guanidinium):
        return None
    sites = {a.GetBondBetweenAtoms(t[1], t[3]).GetIdx() for t in a.GetSubstructMatches(guanidine)}
    if len(sites) != 1:
        return None
    imine = a.GetBondWithIdx(sites.pop())
    if imine.GetStereo() not in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ):
        return None
    query = Chem.MolFromSmarts("[NH2;+0]-[C;X3](-[N])=[NH+]-[#6]")
    hits = {}
    def contributors(mol):
        # Reparse each resonance form to clear the supplier's cached atom ranks.
        return {Chem.MolToSmiles(Chem.MolFromSmiles(Chem.MolToSmiles(x)))
                for x in Chem.ResonanceMolSupplier(mol)}

    for smiles in sorted(contributors(b)):
        ref = Chem.MolFromSmiles(smiles)
        for n, c, other, nh, chain in ref.GetSubstructMatches(query):
            projection = Chem.RWMol(ref)
            bond = projection.GetBondBetweenAtoms(c, nh)
            if bond.GetStereo() != Chem.BondStereo.STEREONONE:
                continue
            bond.SetStereoAtoms(*([other, chain] if bond.GetBeginAtomIdx() == c else [chain, other]))
            bond.SetStereo(imine.GetStereo())
            Chem.SetDoubleBondNeighborDirections(projection)
            projected = Chem.MolToSmiles(projection)
            edit = _ion(neutral, projected)
            if not edit or edit["mode"] != "atom_hq" or charged not in contributors(projection):
                continue
            hits[projected] = dict(mode="guanidinium_resonance", original=neutral,
                                   original_stereo=str(imine.GetStereo()), charged=charged,
                                   contributor=smiles, projected=projected, reversible=edit,
                                   duplicate_screen_only=True)
    return next(iter(hits.values())) if len(hits) == 1 else None


def _equivalents(db, ec, target):
    """Additional ionic drawings neither create a new EC nor a new handoff."""
    matches = {}
    for rid, in db.execute("""SELECT id FROM cross_outcome WHERE strict_structure AND handoff
            AND partition='metabolic' AND EXISTS(
                SELECT 1 FROM json_each(detail,'$.handoff_ec') WHERE value=?) ORDER BY 1""", (ec,)):
        cols = _cols(db, rid)
        if any(v["role"] for v in cols["terms"]):
            continue
        proof = _unique_pairs(_nonproton(cols["terms"]), _nonproton(target["terms"]),
                              lambda a, b: _chemical_form(a["graph"], b["graph"])
                              or _guanidinium(a["graph"], b["graph"])
                              or _guanidinium(b["graph"], a["graph"]))
        if proof:
            matches[rid] = dict(terms=cols["terms"], proof=proof)
    return matches


def _expand(graph, unit, n):
    """Replay only an unbranched interior methylene or a linear all-trans prenyl tail."""
    mol = Chem.MolFromSmiles(graph)
    if n < 1:
        return None
    if unit == "CH2":
        candidates = set()
        for i, j in mol.GetSubstructMatches(Chem.MolFromSmarts("[CH2;!R]-[CH2;!R]")):
            obj = Chem.RWMol(mol)
            obj.RemoveBond(i, j)
            for _ in range(n - 1):
                k = obj.AddAtom(Chem.Atom(6))
                obj.AddBond(i, k, Chem.BondType.SINGLE)
                i = k
            obj.AddBond(i, j, Chem.BondType.SINGLE)
            Chem.SanitizeMol(obj)
            candidates.add(Chem.MolToSmiles(obj))
        return candidates.pop() if len(candidates) == 1 else None
    if unit == "C5H8":
        core = "CC=C(C)C"
        # Exactly one prenyl tail in the released one-repeat drawing.
        if graph.count(core) != 1:
            return None
        chain = "C/C=C(\\C)C" * (n - 1) + core
        return Chem.MolToSmiles(Chem.MolFromSmiles(graph.replace(core, chain)))
    return None


def _repeat(row, record, owl, children, comments):
    cid = record["chebi_accession"]
    entry = owl[cid]
    chem, ref = record["chemical_data"], record["default_structure"]
    match = re.fullmatch(r"([A-Za-z0-9]+)\((CH2|C5H8)\)<i><sub>n</sub></i>", row["formula"])
    if not match:
        return None
    base, unit = match.groups()
    charge = int(chem["charge"])
    forms = {f"({unit})n.{base}", f"({unit})n{base}", f"{base}({unit})n"}
    if (chem["formula"] not in forms or entry["generalized_empirical_formula"] not in forms
            or row["charge"] != f"({charge})(0)<i><sub>n</sub></i>" or charge != int(entry["charge"])
            or record["ascii_name"] not in entry["names"]):
        raise ValueError("Polymer metadata conflict: " + cid)
    exemplar = _strict(ref["smiles"], base + unit, charge, ref["standard_inchi_key"])
    if not exemplar or _expand(exemplar, unit, 1) != exemplar:
        raise ValueError("Nonunique one-unit repeat: " + cid)
    if unit == "CH2":
        if not all(token in record["ascii_name"] for token in ("(Z)", "omega", "methylsulfanyl", "alkyl")):
            return None
    if unit == "C5H8":
        if ("all-trans-polyprenyl" not in record["ascii_name"]
                or "accepts tails of various lengths" not in comments):
            return None
        # Confirm the expansion rule against every ChEBI child, not just n=1.
        checks = {}
        for member in sorted(children[cid]):
            item = owl[member]
            f = item["generalized_empirical_formula"]
            n = (_composition(f)["C"] - _composition(base)["C"]) // 5
            graph = _strict(item["smiles_string"], f, charge, item["inchi_key_string"])
            if not graph or graph != _expand(exemplar, unit, n):
                return None
            checks[member] = n
        if len(set(checks.values())) < 2:
            return None
    return dict(cid=cid, unit=unit, base=base, charge=charge, graph=exemplar,
                reference=ref, children=checks if unit == "C5H8" else {})


def _repeat_match(model, item):
    base, unit = model["base"], model["unit"]
    count = _composition(item["formula"])["C"] - _composition(base)["C"]
    n, rem = divmod(count, _composition(unit)["C"])
    if n < 1 or rem or (unit == "C5H8" and n < 2):
        return None
    graph = _expand(model["graph"], unit, n)
    f = base + unit * n
    if not graph or _strict(graph, f, model["charge"]) != graph:
        return None
    if form := _ion(graph, item["graph"]):
        return dict(mode="repeat", n=n, unit=unit, graph=graph, formula=f, charge=model["charge"],
                    class_data=model, form=form)


def _material(db, source, m):
    raw, = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                      (source, m)).fetchone()
    row = json.loads(raw)
    if row["id"] != m or row["source"] != source:
        raise ValueError("Changed material identity")
    return row


def _kegg(db, packet, ec, target, context):
    """Independent whole-equation corroboration, including resolved carbon centres."""
    matches = []
    for code in packet["refs"].get("KEGG", []):
        item = db.execute("SELECT packet FROM annotation_source WHERE source='KEGG' AND accession=?",
                          (code,)).fetchone()
        if not item:
            continue
        row = json.loads(item[0])
        if (_eligibility("KEGG", code, row, ec, *context)
                or not set(packet["direction_aliases"]).intersection(row["refs"].get("Rhea", ()))):
            continue
        terms = []
        for m, _, q in row["terms"]:
            node = _material(db, "KEGG", m)
            g = _graph(node.get("smiles"), node.get("formula"), node.get("charge"))
            if not g or not node.get("historical_inchikey") or node.get("origin") != "structure_archive":
                break
            terms.append(dict(mid=m, graph=g, q=q, node=node))
        else:
            if balance([(t["node"]["formula"], t["node"]["charge"], Fraction(t["q"])) for t in terms]):
                continue
            proof = _unique_pairs(terms, target["terms"], lambda a, b: (
                _ion(a["graph"], b["graph"], archived=True)
                if a["node"]["historical_inchikey"] == _key(b["graph"]) else None))
            if proof:
                matches.append(dict(code=code, receipt=row["receipt"], terms=terms, **proof))
    return matches


def _slot(a, b, ontology, independent):
    if a.get("repeat"):
        return _repeat_match(a["repeat"], b)
    old, new = a["graph"], b["graph"]
    if proof := _chemical_form(old, new) or _ion(old, new, archived=True):
        return proof
    if a["charge"] != b["charge"] or _composition(a["formula"]) != _composition(b["formula"]):
        return None
    x, y = Chem.MolFromSmiles(old), Chem.MolFromSmiles(new)
    if (x.GetNumAtoms() != y.GetNumAtoms() or x.GetNumBonds() != y.GetNumBonds()
            or not y.HasSubstructMatch(x, useChirality=True)):
        return None
    sites = [s for s in Chem.FindPotentialStereo(x) if s.specified != Chem.StereoSpecified.Specified]
    if len(sites) != 1 or sites[0].type != Chem.StereoType.Atom_Tetrahedral:
        return None
    idx = sites[0].centeredOn
    if x.GetAtomWithIdx(idx).GetAtomicNum() != 6:
        return None
    owl, children = ontology
    if _free_center(old, [dict(source=[idx])]):
        matches = [cid for cid in sorted(children.get(a["mid"], ()))
                   if _member(a["record"], a["mid"], cid, new, owl)]
        if len(matches) == 1:
            return dict(mode="anomer", child=matches[0], parent=a["mid"], atom=idx)
    elif len(independent) == 1:
        return dict(mode="independent_stereo", atom=idx, source=independent[0]["code"])
    return None


def _class_basis(proof, rows):
    repeats = [v for v in proof["slots"] if v["evidence"]["mode"] == "repeat"]
    variable = [v for v in proof["slots"] if v["evidence"]["mode"] in ("anomer", "independent_stereo")]
    if repeats:
        if (len(repeats) != 2 or variable
                or len({(v["evidence"]["unit"], v["evidence"]["n"]) for v in repeats}) != 1
                or {Fraction(r["q"]) for r in rows if "repeat" in r} != {-1, 1}):
            return None
        return "polymer_member"
    if len(variable) > 1:
        return None
    return "anomer_member" if variable and variable[0]["evidence"]["mode"] == "anomer" else "direct_main_clause"


def _negative_scope(comments):
    """A clause affirming chain-length independence is not a substrate veto."""
    allowed = re.compile(r"The enzyme does not have any specificity concerning the length of the "
                         r"polyprenyl tail, and accepts tails of various lengths with similar efficiency\.")
    return any(_NEGATIVE.search(block) and not allowed.fullmatch(block.strip())
               for block in comments.split("-!-"))


def _review(db, row, ec, target, records, detail):
    ontology, polymers, comments, context = records
    code = row["master_id"]
    packet = json.loads(db.execute("SELECT packet FROM annotation_source WHERE source='Rhea' AND accession=?",
                                   (code,)).fetchone()[0])
    if packet != _rhea_record(row, packet["raw_refs"]):
        raise ValueError("Changed Rhea assertion: " + code)
    if row["source_transport"]:
        if target["partition"] != "transport":
            return "missing_transport_roles"
        cargo = {p["formula"] for p in row["participants"] if p["location"]}
        moved = [v for v in target["terms"] if sum(t["mid"] == v["mid"] for t in target["terms"]) > 1]
        detail.update(expected_cargo=sorted(cargo), recorded_cargo=sorted({v["mid"] for v in moved}))
        return "cargo_identity_differs" if any(v["formula"] in cargo for v in moved) else "cargo_formula_differs"
    if (target["partition"] != "metabolic" or any(t["role"] for t in target["terms"])
            or _eligibility("Rhea", code, packet, ec, *context) or packet["replacements"]):
        return "out_of_scope"
    if _negative_scope(comments):
        return "negative_scope_note"
    rows = []
    for slot in row["participants"]:
        m = slot["accession"]
        if not slot.get("formula") or slot.get("charge") is None:
            return "unsupported_chemical_composition"
        item = dict(mid=m, q=slot["signed_coefficient"], formula=slot["formula"])
        if m.startswith("POLYMER:"):
            if m not in polymers or not (model := _repeat(slot, polymers[m], *ontology, comments)):
                return "unsupported_repeat"
            item.update(repeat=model, graph=None, charge=model["charge"])
        elif not m.startswith("CHEBI:"):
            return "non_specific_publisher_class"
        else:
            node = _material(db, "Rhea", m)
            charge, key = node.get("charge"), node["inchikey"]
            g = _graph(node["smiles"], node["formula"], charge)
            if (not g or not key or key != slot["inchikey"] or _key(g) != key
                    or str(charge) != slot["charge"] or node["formula"] != slot["formula"]
                    or not _same_owl(ontology[0].get(m, {}), g, node["formula"], charge, key)):
                detail["conflicting_node"] = m
                return "unverified_publisher_identity"
            item.update(record=node, graph=g, charge=charge)
        rows.append(item)
    independent = _kegg(db, packet, ec, target, context)
    detail.update(independent=independent, source_terms=rows)
    proof = _unique_pairs(_nonproton(rows), _nonproton(target["terms"]),
                          lambda a, b: _slot(a, b, ontology, independent))
    if not proof:
        return "different_complete_column"
    basis = _class_basis(proof, rows)
    if not basis:
        return "incompatible_joint_scope"
    # Restore the publisher protonation on its original signed side; both
    # whole equations must independently balance, including explicit H+.
    coeffs = {s["source"]: s["evidence"] for s in proof["slots"]}
    projected = [(coeffs[v["mid"]]["formula"] if "repeat" in v else v["formula"],
                  v["charge"], Fraction(v["q"])) for v in rows]
    if balance(projected):
        return "unbalanced_instantiation"
    for pair in proof["slots"]:
        evidence = pair["evidence"]
        if evidence.get("unit") == "C5H8":
            # For shorter registered chains, also require the exact, separately
            # deposited ChEBI drawing of the actual species, not just the class.
            m = pair["target"]
            refs = json.loads(db.execute("SELECT annotations FROM metabolite WHERE id=?",
                                         (m,)).fetchone()[0])["cross_references"]
            item, = [v for v in target["terms"] if v["mid"] == m]
            graph = item["graph"]
            codes = [cid for cid in refs.get("chebi", ()) if _same_owl(
                ontology[0].get(cid, {}), graph, item["formula"], item["charge"], _key(graph))]
            if len(codes) != 1:
                return "unconfirmed_explicit_chain"
            evidence["concrete_chebi"] = codes[0]
    detail.update(proof=proof, basis=basis)
    return "registered"


def audit(root, db):
    root, pins = Path(root), dict(_PINS_EXTRA)
    text = _read(root, _ENZYME, _PINS["enzyme.dat"]).decode()
    definitions, clauses, notes = _definitions(text), _clauses(text), dict(_notes(text))
    rows = _aliases(db, definitions)
    old = {k[:3] for k in rows}
    current = {k[:3] for k, v in rows.items() if v["ec"]}
    strict = {k[:3] for k, v in rows.items() if v["ec"] and v["strict_structure"]}
    if (len(old), len(current), len(strict), len({k[0] for k in strict})) != (2768, 115, 52, 51):
        raise ValueError("Changed R19 alias cohort")
    wanted = {v["ec"] for v in rows.values() if v["ec"] and v["strict_structure"]}
    linked = defaultdict(list)
    for a, raw in db.execute("""SELECT accession,packet FROM annotation_source WHERE source='Rhea'
            AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        packet = json.loads(raw)
        for ec in sorted(wanted.intersection(packet["ec"])):
            if packet["status"] == "Approved" and packet["equation"] in clauses.get(ec, ()):
                linked[ec].append(a)
    primary, _ = _originals(root, db, {a for ids in linked.values() for a in ids})
    polymers = _polymers(root, pins)
    codes = {p["accession"] for item in primary.values() for p in item["participants"]}
    codes.update(item["chebi_accession"] for item in polymers.values())
    for rid in sorted({k[0] for k in strict}):
        for raw, in db.execute("""SELECT annotations FROM metabolite WHERE id IN (
                SELECT mid FROM annotation_term WHERE equation_id=?)""", (rid,)):
            codes.update(json.loads(raw)["cross_references"].get("chebi", ()))
    ontology = _ontology(_check(root / _CHEBI, _CHEBI_SHA), codes)
    context = definitions, _links(root), dict(db.execute("SELECT accession,decision FROM variant_kegg"))
    accepted, output = set(), []
    adverse = set(map(tuple, db.execute("""SELECT equation_id,ec FROM reconcile_ec
        WHERE decision IN ('contradicted','disputed_primary','different_principal_equation')
        UNION SELECT equation_id,ec FROM r7_ec_exception""")))
    with rdBase.BlockLogs():
        for (rid, s, a, label), info in sorted(rows.items()):
            ec = info["ec"]
            if not ec:
                verdict = "no_unique_current_label"
            elif not info["strict_structure"]:
                verdict = "non_strict_target"
            elif info["prior"] in {"obsolete", "historical_only_id"}:
                verdict = info["prior"]
            elif (rid, ec) in adverse:
                verdict = "prior_counterevidence"
            elif not linked[ec]:
                verdict = "no_primary_equation"
            else:
                target = _cols(db, rid)
                checks, approvals = [], []
                comments = notes.get(ec, "")
                for code in linked[ec]:
                    row = primary[code]
                    detail = dict(accession=code, equation=row["equation"])
                    detail["decision"] = _review(db, row, ec, target, (ontology, polymers, comments, context), detail)
                    checks.append(detail)
                    if detail["decision"] == "registered":
                        approvals.append(detail)
                info.update(target=target, checks=checks, notes=comments)
                if len(approvals) == 1:
                    verdict = "registered"
                    eq = _equivalents(db, ec, target)
                    info.update(represented_by=sorted(eq), equivalence_proof=eq, basis=approvals[0]["basis"],
                                active_side=target["active_side"], primary=approvals[0]["accession"])
                    accepted.add((rid, ec))
                elif approvals:
                    verdict = "competing_primaries"
                else:
                    verdict = checks[0]["decision"] if len(checks) == 1 else "no_supported_primary"
            output.append((rid, s, a, label, ec, verdict, dump(info)))
    db.execute(_SCHEMA)
    db.executemany("INSERT INTO direct_scope VALUES(?,?,?,?,?,?,?)", output)
    return dict(aliases=len(old), current=len(current), strict=len(strict), labels=len(output),
                registered=len(accepted), registered_equations=len({r for r, ec in accepted}),
                decisions=dict(Counter(r[5] for r in output)), sha256=pins)
