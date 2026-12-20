"""R26: chemical evidence for alternative forms in unconfirmed SABIO-RK rows.

Read the accession on the original record, not its display name. A parsed
abstract is never an authority. This module does not edit the AGD, assign
an enzyme, choose an active side or grant an EZSpecificity/flux transfer.
"""
from collections import Counter
import csv
from fractions import Fraction
from io import BytesIO
from itertools import product
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_broad_scope import _adverse
from .agd_direct_scope import _ENZYME, _PINS_EXTRA, _clauses, _notes
from .agd_domain_terminals import _classify
from .agd_formula_join import balance, signature
from .agd_formula_residual import _edit
from .agd_formula_trace import _check
from .agd_union_catalogue import _encode_key


_DIR = "outputs/agd-global-forms-20261221/sabio/"
_PIN = "84f9e54b7b8ccf7a65719d8ef58ba7ebe2e50733bc11f78121dc6892df3d3990"
_SABIO = "https://sabiork.h-its.org/api/sabio/"
_PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
_SIGNS = {"Substrate": -1, "Product": 1}


def _archive(root):
    folder = root / _DIR
    files = json.loads(_check(folder / "manifest.json", _PIN).read_bytes())
    data = {}
    for name, ref in files.items():
        if (Path(name).name != name or ref["status"] != 200 or ref["url"] != ref["final"]
                or not ref["date"] or not ref["utc"] or not ref["content_type"]):
            raise ValueError("Invalid chemical receipt: " + name)
        data[name] = _check(folder / name, ref["sha256"]).read_bytes()

    def read(name, url):
        if files[name]["url"] != url:
            raise ValueError("Mismatched source URL: " + name)
        return data[name]

    return files, data, read


def _record(read, kind, code):
    if not re.fullmatch("[1-9][0-9]*", str(code)):
        raise ValueError("Invalid SABIO accession")
    item = json.loads(read(f"{kind}-{code}.json", f"{_SABIO}{kind}/{code}/entity-website"))["data"]
    if str(item["id"]) != str(code) or item.get("redirect_id") is not None:
        raise ValueError("Changed SABIO identity")
    return item


def _links(record, key):
    return {r["ext_id"] for r in record["external_links"] if r["ext_name"] == key}


def _terms(record, entries):
    """Independently confirm every sign and coefficient against the printed equation."""
    terms = {}
    for row in record["compound_in_reaction"]:
        mid, q = row["compound_id"], row["stoch_value"]
        if (mid in terms or row["compound_name"] != entries[mid]["name"]
                or not re.fullmatch("[1-9][0-9]*", q) or row["role"] not in _SIGNS):
            raise ValueError("Malformed SABIO reaction term")
        terms[mid] = _SIGNS[row["role"]] * int(q)
    parts = record["reaction_equation"].split(" = ")
    if len(parts) != 2:
        raise ValueError("Malformed printed SABIO equation")
    for sign, side in zip((-1, 1), parts):
        expected = Counter(("" if abs(q) == 1 else str(abs(q)) + " ") + entries[m]["name"]
                           for m, q in terms.items() if q * sign > 0)
        if Counter(side.split(" + ")) != expected:
            raise ValueError("SABIO equation and signed participants disagree")
    return terms


def _bridge(a, b):
    """Only bidirectional edits at the same N/O atoms; never repair an isomer.

    R16 verifies the target's identical nitrogen arms/linear terminal bonds.
    Demand its exact graph in both directions even for localized P=O drawings.
    """
    x, y = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if (not x or not y or x.GetNumAtoms() != y.GetNumAtoms()
            or x.GetNumBonds() != y.GetNumBonds() or not Chem.MolToInchiKey(x)
            or Chem.MolToInchiKey(x)[:-1] != Chem.MolToInchiKey(y)[:-1]):
        return None
    delta = Chem.GetFormalCharge(y) - Chem.GetFormalCharge(x)
    query = Chem.RWMol(x)
    for atom in x.GetAtoms():
        query.ReplaceAtom(atom.GetIdx(), Chem.AtomFromSmarts(f"[#{atom.GetAtomicNum()}]"))
    for order in y.GetSubstructMatches(query, uniquify=False, maxMatches=1024):
        forward = _edit(x, y, order)
        reverse = _edit(y, x, sorted(range(len(order)), key=order.__getitem__))
        if (forward is not None and reverse is not None and sum(v[-1] for v in forward) == delta
                and sum(v[-1] for v in reverse) == -delta
                and all(v[-2] in {"O", "N"} and v[-1] * delta > 0 for v in forward)):
            return dict(mapping=list(order), forward=forward, reverse=reverse, delta=delta)
    return None


def _sdf(read, cid):
    raw = read(f"cid-{cid}.sdf", f"{_PUG}cid/{cid}/SDF?record_type=2d")
    records = list(Chem.ForwardSDMolSupplier(BytesIO(raw), strictParsing=True))
    if len(records) != 1 or not records[0] or raw.rstrip().splitlines().count(b"$$$$") != 1:
        return None
    mol, = records
    if (len(Chem.GetMolFrags(mol)) != 1 or any(not a.GetAtomicNum() or a.GetNumRadicalElectrons()
            or a.GetIsotope() or a.GetAtomMapNum() for a in mol.GetAtoms())):
        return None
    g, key, inchi = Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol), Chem.MolToInchi(mol)
    z, f = Chem.GetFormalCharge(mol), CalcMolFormula(mol)
    fields = dict(COMPOUND_CID=str(cid), IUPAC_INCHIKEY=key, IUPAC_INCHI=inchi,
                  MOLECULAR_FORMULA=f, TOTAL_CHARGE=str(z), COMPONENT_COUNT="1",
                  ATOM_UDEF_STEREO_COUNT="0", BOND_UDEF_STEREO_COUNT="0")
    if (not key or not inchi or mol.GetProp("_Name") != str(cid)
            or any(not mol.HasProp("PUBCHEM_" + k) or mol.GetProp("PUBCHEM_" + k) != v
                   for k, v in fields.items())):
        return None
    smiles = mol.GetProp("PUBCHEM_SMILES")
    if not (other := Chem.MolFromSmiles(smiles)) or Chem.MolToSmiles(other) != g:
        return None
    return dict(cid=str(cid), graph=g, formula=re.sub(r"[+-]\d*$", "", f), charge=z,
                inchikey=key, inchi=inchi, deposited_smiles=smiles)


def _query(read, filename, key):
    url = f"{_PUG}inchikey/{key}/property/InChIKey,MolecularFormula,SMILES,Title/JSON"
    values = json.loads(read(filename, url))["PropertyTable"]["Properties"]
    if len(values) == 1 and values[0]["InChIKey"] == key:
        row = values[0]
        mol = _sdf(read, row["CID"])
        if mol and mol["inchikey"] == key and row["SMILES"] == mol["deposited_smiles"]:
            return mol


def _forms(entry, files, read):
    """Use the linked CID or a unique full-key record, never a graph from InChI."""
    mid = entry["id"]
    if len(entry["inchi"]) != 1 or not entry["inchi"][0].startswith("InChI=1S/"):
        return [], "no_unique_standard_identifier"
    inchi, = entry["inchi"]
    key = Chem.InchiToInchiKey(inchi)
    linked = _links(entry, "pubchem_compound")
    if len(linked) > 1:
        return [], "ambiguous_cid"
    first = _sdf(read, next(iter(linked))) if linked else _query(read, f"pug-{mid}.json", key)
    if not first:
        return [], "cid_disconnected_or_incomplete" if linked else "no_unique_graph"
    forms = [dict(first, basis="linked_cid" if linked else "unique_full_key")]
    exact = first
    if first["inchi"] != inchi:
        name = f"pug-{mid}.json"
        exact = _query(read, name, key) if name in files else None
        if not exact or exact["inchi"] != inchi or not (edits := _bridge(exact["graph"], first["graph"])):
            return [], "incompatible_linked_drawing"
        forms[0]["from_standard"] = edits
        forms.append(dict(exact, basis="unique_full_key"))
    if entry["inchi_key"] and not set(entry["inchi_key"]) <= {v["inchikey"] for v in forms}:
        return [], "source_inchikey_conflict"
    if entry["smiles"]:
        if len(entry["smiles"]) != 1:
            return [], "ambiguous_source_drawing"
        probe = Chem.MolFromSmiles(entry["smiles"][0])
        # Many SABIO drawings omit stereo. Never let one contradict the SDF.
        if not probe or not any(
                obj.HasSubstructMatch(probe, useChirality=True) and probe.GetNumAtoms() == obj.GetNumAtoms()
                and probe.GetNumBonds() == obj.GetNumBonds()
                for obj in (Chem.MolFromSmiles(v["graph"]) for v in forms)):
            return [], "different_sabio_smiles"
    alt = f"alt-{mid}.json"
    if alt in files and exact["charge"] == 0:
        # A verified amine conjugate acid is eligible only when the matched
        # source requires RH and its independent molecule has an actual N-H.
        alternative = _query(read, alt, key[:-1] + "O")
        if alternative and (proof := _bridge(exact["graph"], alternative["graph"])):
            if len(proof["forward"]) == 1 and proof["forward"][0][2:] == ["N", 1]:
                forms.append(dict(alternative, basis="protonated_amine", from_standard=proof))
    return forms, ""


def _target(db, rid):
    raw, key, ready = db.execute("""SELECT terms,chemical_key,ez_ready FROM replay_equation
        WHERE id=? AND strict_structure AND partition='metabolic'""", (rid,)).fetchone()
    terms = []
    for m, role, q in json.loads(raw):
        g, f, z, name = db.execute(
            "SELECT smiles,formula,charge,name FROM finite_compound WHERE id=?", (m,)).fetchone()
        if role or not g:
            raise ValueError("Invalid metabolic target: " + rid)
        status, proof = _classify(g, f, z)
        terms.append(dict(mid=m, name=name, q=q, formula=f, charge=z, graph=g,
                          classification=status, stereo=proof))
    sig = signature([(t["graph"], 0, Fraction(t["q"])) for t in terms])
    if (not sig or _encode_key(sig) != key or balance([
            (t["formula"], t["charge"], Fraction(t["q"])) for t in terms])):
        raise ValueError("Changed signed target or unbalanced column: " + rid)
    return dict(terms=terms, chemical_key=key, historical_ez_ready=bool(ready))


def _column(terms, forms, target):
    """No free proton adjustment. Require a unique published balanced source."""
    ordinary = [t for t in target if t["graph"] != "[H+]"]
    protons = sum(Fraction(t["q"]) for t in target if t["graph"] == "[H+]")
    slots, errors = {}, {}
    for mid, q in terms.items():
        molecules, error = forms[mid]
        if error:
            errors[str(mid)] = error
            continue
        slots[mid] = []
        for ref in molecules:
            for t in target:
                if t["classification"] not in ("verified", "no_exception"):
                    continue
                if proof := _bridge(ref["graph"], t["graph"]):
                    slots[mid].append(dict(pubchem=ref, q=q, sabio=mid, agd=t["mid"],
                                           proof=proof, graph=t["graph"], agd_q=t["q"]))
        if not slots[mid]:
            errors[str(mid)] = "no_reversible_graph_match"
    evidence = dict(issues=errors, matched={str(k): len(v) for k, v in slots.items()}, checks=[])
    if errors:
        return "source_graph_incomplete", evidence
    valid = []
    for choices in product(*slots.values()):
        other = [c for c in choices if c["graph"] != "[H+]"]
        if len(other) != len(ordinary) or {c["agd"] for c in other} != {t["mid"] for t in ordinary}:
            continue
        scales = {Fraction(c["agd_q"]) / c["q"] for c in other}
        if len(scales) != 1 or not scales <= {1, -1} or len(choices) - len(other) > 1:
            continue
        sign, = scales
        before = sum(c["q"] for c in choices if c["graph"] == "[H+]")
        change = -sum(c["q"] * c["proof"]["delta"] for c in other)
        issue = balance([(c["pubchem"]["formula"], c["pubchem"]["charge"], c["q"]) for c in choices])
        test = dict(cids=[c["pubchem"]["cid"] for c in choices], residual=issue,
                    scale=str(sign), source_h=before, proton_delta=change, target_h=str(protons))
        evidence["checks"].append(test)
        if not issue and sign * (before + change) == protons:
            valid.append(dict(test=test, pairs=list(choices)))
    if len(valid) != 1:
        return ("ambiguous_source_forms" if valid else "no_balanced_source_form"), evidence
    return "verified_column", dict(evidence, **valid[0])


def _references(db, wanted, clauses):
    refs = {}
    for code, raw in db.execute("""SELECT accession,packet FROM annotation_source
            WHERE source='Rhea' AND json_array_length(packet,'$.ec')>0 ORDER BY accession"""):
        item = json.loads(raw)
        for ec in wanted.intersection(item["ec"]):
            if (item["id"] != code or item["status"] != "Approved" or item["transport"]
                    or item["equation"] not in clauses.get(ec, ())):
                continue
            slots = []
            for cid, site, q in item["terms"]:
                if site != "0":
                    break
                data = db.execute("""SELECT packet,graph,issue FROM annotation_molecule
                    WHERE source='Rhea' AND accession=?""", (cid,)).fetchone()
                if not data:
                    break
                mol = json.loads(data[0])
                slots.append(dict(cid=cid, q=q, graph=data[1], issue=data[2],
                                  smiles=mol["smiles"], formula=mol["formula"], charge=mol["charge"]))
            else:
                refs.setdefault(ec, []).append(dict(code=code, equation=item["equation"], terms=slots))
    return refs


def _amine(substrate, product, generic):
    """R-H must actually be present. Join its R to the unmodified chiral template."""
    if generic.count("*") != 1:
        return None
    amine = Chem.RWMol(Chem.MolFromSmiles(substrate))
    sites = amine.GetSubstructMatches(Chem.MolFromSmarts("[NH+;D3;$([NH+]([#6])([#6])[#6])]"))
    if len(sites) != 1:
        return None
    i = sites[0][0]
    amine.GetAtomWithIdx(i).SetNumExplicitHs(0)
    joined, = Chem.ReplaceSubstructs(Chem.MolFromSmiles(generic), Chem.MolFromSmarts("[#0]"),
                                    amine, replacementConnectionPoint=i)
    Chem.SanitizeMol(joined)
    g = Chem.MolToSmiles(joined)
    if edit := _bridge(g, product):
        if (edit["delta"] == 1 and len(edit["forward"]) == 1
                and edit["forward"][0][2:] == ["O", 1]
                and (edit["forward"][0][0],) in _joined_sites(g)):
            return dict(amine_n=i, joined=g, ionic_form=edit)


def _joined_sites(graph):
    return Chem.MolFromSmiles(graph).GetSubstructMatches(Chem.MolFromSmarts("[O-;D1;$([O-]-C(=O))]"))


def _replace_azido(graph):
    """Check a published analog pair by undoing the same substitution on both sides."""
    mol = Chem.RWMol(Chem.MolFromSmiles(graph))
    pattern = Chem.MolFromSmarts("[C;H1]-[N;D2;+0]=[N+;D2]=[N-;D1]")
    sites = mol.GetSubstructMatches(pattern)
    if len(sites) != 1:
        return None
    _, i, j, k = sites[0]
    mol.ReplaceAtom(i, Chem.Atom(8))
    for idx in sorted((j, k), reverse=True):
        mol.RemoveAtom(idx)
    Chem.SanitizeMol(mol)
    return dict(atoms=list(sites[0]), restored=Chem.MolToSmiles(mol))


def _reviewed(data, ec, ref, entry):
    """Only submit a reviewed claim with a shared experimental citation to the auditor."""
    hits = []
    for name, raw in data.items():
        if not name.startswith("uniprot-") or not name.endswith(".tsv"):
            continue
        for rec in csv.DictReader(raw.decode().splitlines(), delimiter="\t"):
            if rec["EC number"] != ec:
                continue
            for clause in rec["Catalytic activity"].split("CATALYTIC ACTIVITY: "):
                if not (clause.startswith("Reaction=" + ref["equation"] + ";")
                        and "Xref=Rhea:RHEA:" + ref["code"] + "," in clause
                        and "; EC=" + ec + ";" in clause):
                    continue
                accepted = set(re.findall(r"ECO:0000269\|PubMed:(\d+)", clause))
                for line in rec["Function [CC]"].split(". "):
                    if (not re.search(r"\bactivation of\b[^.]*\bsuch as\b", line, re.I)
                            or re.search(r"\b(?:not|no|never|may|might|fail\w*|inhibit\w*|inactive)\b",
                                         line, re.I)):
                        continue
                    refs = accepted.intersection(re.findall(r"PubMed:(\d+)", line))
                    aliases = [s for s in [entry["name"], *entry["synonyms"]]
                               if len(s) >= 3 and re.search(r"(?<!\w)" + re.escape(s) + r"(?!\w)", line)]
                    if refs and aliases:
                        hits.append(dict(accession=rec["Entry"], statement=line, aliases=aliases,
                                         pmids=sorted(refs), source_file=name))
    return hits


def _scope(column, references, ec, notes, data, entries):
    tested = []
    for ref in references:
        pairs = column["pairs"]
        if any(abs(c["q"]) != 1 for c in pairs):
            continue
        actual = {(v["q"], v["graph"]): v for v in pairs}
        non_h = [s for s in ref["terms"] if s["graph"] != "[H+]"]
        h = sum(Fraction(s["q"]) for s in ref["terms"] if s["graph"] == "[H+]")
        if len(actual) != len(non_h) or h != 1:
            continue
        unmatched = {}
        fixed = []
        for s in non_h:
            q = Fraction(s["q"])
            if (q, s["graph"]) in actual and s["graph"] and not s["issue"]:
                fixed.append(actual.pop((q, s["graph"]))["agd"])
            elif q in unmatched:
                break
            else:
                unmatched[q] = s
        else:
            if (len(fixed) != 2 or len(actual) != 2 or set(unmatched) != {-1, 1}
                    or {k[0] for k in actual} != {-1, 1}):
                continue
            left, right = unmatched[-1], unmatched[1]
            a, b = sorted(actual.values(), key=lambda t: t["q"])
            tested.append(ref["code"])
            basis = dict(reference=ref, fixed=fixed, substrate=a["agd"], product=b["agd"])
            if (left["formula"] == "HR" and left["smiles"] == "*[H]"
                    and right["formula"] == "C6H8O6R"
                    and re.search(r"\baccepting a wide range of substrates, including "
                                  r"(?:[\w-]+, )*amines(?: and [\w -]+)?\.", notes)
                    and a["pubchem"]["basis"] == "protonated_amine"
                    and a["proof"]["delta"] == -1 and b["proof"]["delta"] == 0
                    and Fraction(column["test"]["target_h"]) == -h * Fraction(column["test"]["scale"])):
                if proof := _amine(a["pubchem"]["graph"], b["graph"], right["smiles"]):
                    return "verified_amine_class", dict(basis, join=proof, enzyme_notes=notes)
            if left["graph"] and right["graph"] and not (left["issue"] or right["issue"]):
                s, t = _replace_azido(a["graph"]), _replace_azido(b["graph"])
                if (s and t and s["restored"] == left["graph"] and t["restored"] == right["graph"]
                        and Fraction(column["test"]["target_h"]) == h * Fraction(column["test"]["scale"])):
                    hits = _reviewed(data, ec, ref, entries[a["sabio"]])
                    if hits:
                        return "reviewed_analog_pair", dict(basis, left=s, right=t, reviewed=hits,
                                                            principal_equation=False)
    return "no_verified_class_relation", dict(tested=tested)


def _population(db):
    all_rows, origins = {}, {}
    for rid, ecs, detail, raw in db.execute("""
        SELECT o.id,o.ec,o.detail,r.annotations FROM acid_outcome o
        LEFT JOIN reaction r ON r.id=o.id
        WHERE json_extract(o.detail,'$.handoff_reason')='specific_scope_unconfirmed'
        ORDER BY o.id"""):
        refs = {}
        if raw:
            row = json.loads(raw)
            refs = row["source_members"][row["representative_legacy_id"]]["cross_references"]
        codes = refs.get("sabiork.reaction", [])
        if codes:
            if len(codes) != 1 or codes[0] in origins:
                raise ValueError("Ambiguous SABIO provenance: " + rid)
            origins[codes[0]] = rid
        for ec in ecs.split(";"):
            all_rows[rid, ec] = refs, json.loads(detail)
    return all_rows, origins


def collect(root, db):
    """Return one source verdict per frozen (reaction, EC); never update DB rows."""
    root = Path(root)
    files, data, read = _archive(root)
    rows, origins = _population(db)
    if {f"reaction-{code}.json" for code in origins} != {n for n in data if n.startswith("reaction-")}:
        raise ValueError("Unmatched SABIO reaction archive")
    records = {code: _record(read, "reaction", code) for code in origins}
    mids = {v["compound_id"] for r in records.values() for v in r["compound_in_reaction"]}
    if {f"compound-{mid}.json" for mid in mids} != {n for n in data if n.startswith("compound-")}:
        raise ValueError("Unmatched SABIO compound archive")
    entries = {k: _record(read, "compound", k) for k in sorted(mids)}
    text = _check(root / _ENZYME, _PINS_EXTRA[_ENZYME]).read_text()
    clauses, notes = _clauses(text), dict(_notes(text))
    references = _references(db, {ec for _, ec in rows}, clauses)
    adverse, decisions, columns = _adverse(db), {}, {}
    with rdBase.BlockLogs():
        forms = {k: _forms(entry, files, read) for k, entry in entries.items()}
        for (rid, ec), (refs, prior) in rows.items():
            locant = prior.get("locants", {}).get(ec, {})
            info = dict(prior=prior.get("scope_check", {}).get(ec), locant=locant,
                        ec_clauses=sorted(clauses.get(ec, ())), authority_granted=False,
                        flux_transfer=False, manifest_sha256=_PIN)
            if locant.get("withheld") or adverse.get((rid, ec)):
                state = "prior_counterevidence"
                info["adverse"] = sorted(adverse.get((rid, ec), ()))
            elif not refs.get("sabiork.reaction"):
                state = "no_sabio_origin"
            else:
                code, = refs["sabiork.reaction"]
                item = records[code]
                links = _links(item, "metanetx_reaction")
                if links and links != set(refs.get("metanetx.reaction", [])):
                    raise ValueError("SABIO/MNX provenance conflict: " + code)
                if rid not in columns:
                    terms = _terms(item, entries)
                    target = _target(db, rid)
                    verdict, column = _column(terms, forms, target["terms"])
                    columns[rid] = verdict, column, target
                state, column, target = columns[rid]
                sources = {}
                for v in item["compound_in_reaction"]:
                    cid = v["compound_id"]
                    entry = entries[cid]
                    sources[str(cid)] = dict(v, inchi=entry["inchi"], inchikey=entry["inchi_key"],
                                             smiles=entry["smiles"], issue=forms[cid][1],
                                             linked_cids=sorted(_links(entry, "pubchem_compound")))
                info.update(accession=code, equation=item["reaction_equation"], target=target,
                            source_slots=sources, column=column, linked_mnx=sorted(links))
                if state == "verified_column":
                    state, info["scope"] = _scope(column, references.get(ec, ()), ec,
                                                  notes.get(ec, ""), data, entries)
            decisions[rid, ec] = state, info
    pins = {_DIR + "manifest.json": _PIN, _ENZYME: _PINS_EXTRA[_ENZYME]}
    return decisions, dict(population=len({r for r, _ in rows}), labels=len(rows),
                           sabio_reactions=len(records), sabio_compounds=len(entries),
                           source_issues=dict(Counter(s for _, s in forms.values() if s)),
                           columns=dict(Counter(s for s, _, _ in columns.values())),
                           decisions=dict(Counter(s for s, _ in decisions.values())),
                           inputs=pins, sha256=pins)
