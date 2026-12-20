"""R21: link terminal-imine drawings to independently published strict columns.

A successful comparison is a structural link only. Keep the source name,
including a conflicting salt label, and never repair the parent or copy ECs.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from .agd_ec_substitution import _CHEBI, _CHEBI_SHA
from .agd_ez_index import _composition
from .agd_finite_missing import _BASE, _names
from .agd_formula_join import balance, signature
from .agd_formula_trace import _check, _SEED_MANIFEST, _snapshot
from .agd_ionic_assignments import _signature
from .agd_ionic_sites import _validated
from .agd_reconcile_inorganic import _original, _source_reader
from .agd_recovery_centres import _sites
from .agd_replay_forms import _screen
from .agd_union_catalogue import _tautomer, _typed_terms
from .agd_union_external import _parse
from .agd_union_prepare import dump
from .agd_variant_sources import _ontology
from .agd_witness_labels import _same_owl, _source_molecule


_SCHEMA = (
    """CREATE TABLE broad_form_parent(parent TEXT PRIMARY KEY REFERENCES direct_outcome,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail))) WITHOUT ROWID""",
    """CREATE TABLE broad_form(parent TEXT REFERENCES broad_form_parent,child TEXT REFERENCES direct_outcome,
        decision TEXT NOT NULL,detail TEXT NOT NULL CHECK(json_valid(detail)),
        PRIMARY KEY(parent,child),CHECK(parent<>child)) WITHOUT ROWID""",
)


def _resonance(graph):
    mol = Chem.MolFromSmiles(graph)
    supplier = Chem.ResonanceMolSupplier(mol, Chem.ResonanceFlags.ALLOW_CHARGE_SEPARATION)
    return {Chem.MolToSmiles(x) for x in supplier if x is not None}


@lru_cache(None)
def _form(source, target):
    """A complete mobile-H InChI is a filter, not proof of an allowed edit."""
    a, b = _validated(source, False), _validated(target, True)
    if not a or not b or source[1:] != target[1:] or source[0] == target[0]:
        return None
    sites, terminal = _sites(a)
    unresolved = [s for s in Chem.FindPotentialStereo(a) if s.specified != Chem.StereoSpecified.Specified]
    if not terminal or len(sites) != len(terminal) or len(unresolved) != len(terminal):
        return None
    inchi = Chem.MolToInchi(a)
    key = Chem.MolToInchiKey(a)
    if (not inchi or inchi != Chem.MolToInchi(b) or not key or key != Chem.MolToInchiKey(b)
            or Chem.MolToSmiles(a) != source[0] or Chem.MolToSmiles(b) != target[0]):
        return None
    paths = []
    for graph in sorted(_resonance(target[0])):
        if graph == source[0] or not _validated((graph, *source[1:]), True):
            continue
        tautomer = _tautomer(source[0], graph)
        if tautomer and target[0] in _resonance(graph):
            paths.append(dict(intermediate=graph, tautomer=tautomer, resonance=graph != target[0]))
    if len(paths) == 1:
        return dict(paths[0], source=source[0], target=target[0], inchikey=key, inchi=inchi, sites=sites)


def _shape(terms, specs):
    return tuple(sorted((abs(Fraction(q)), *specs[m][1:3]) for m, role, q in terms))


def _pair(left, right, changed, specs):
    """Every fixed term, proton and coefficient stays put; allow global reversal."""
    hits = []
    for sign in (1, -1):
        used, evidence, edits = set(), {}, {}
        for m, role, q in left:
            old = specs[m]
            choices = []
            for t, k, amount in right:
                new = specs[t]
                if t in used or role != k or Fraction(q) * sign != Fraction(amount) or old[1:3] != new[1:3]:
                    continue
                if m in changed:
                    proof = _form((old[3], *old[1:3]), (new[3], *new[1:3]))
                    if proof and not _screen((old[0], *old[1:3], ""), new[3], True):
                        choices.append((t, proof))
                elif old[3] == new[3]:
                    choices.append((t, None))
            if len(choices) != 1:
                break
            t, proof = choices[0]
            used.add(t)
            if proof:
                evidence[m] = dict(proof, target_id=t)
                edits[m] = specs[t][3]
        else:
            if edits.keys() == changed and len(used) == len(right):
                hits.append(dict(forms=evidence, substitutions=edits, scale=sign))
    return hits[0] if len(hits) == 1 else None


def _material(root, db, mids):
    base = root / _BASE
    receipt = json.loads(_check(base / "snapshot.json", _SEED_MANIFEST).read_bytes())
    seed = _snapshot(base, receipt, "compound",
                     ("name", "formula", "charge", "smiles", "inchikey", "aliases", "is_obsolete"))
    rxn = _snapshot(base, receipt, "reaction", ("equation", "status", "is_obsolete"))
    metadata = {m: json.loads(raw) for m, raw in db.execute("SELECT id,annotations FROM metabolite") if m in mids}
    ids = {c for data in metadata.values() for c in data["cross_references"].get("chebi", ())}
    owl, _ = _ontology(_check(root / _CHEBI, _CHEBI_SHA), ids)
    return seed, rxn, metadata, owl


def _evidence(db, mid, label, form, material):
    """Require the same accession in the linked archives and fresh publisher snapshot."""
    seed, _, metadata, owl = material
    data = metadata.get(mid, {})
    refs = data.get("cross_references", {})
    aliases = data.get("original_names", ())
    old, new, key = form["source"], form["target"], form["inchikey"]
    results = []
    for sid in refs.get("seed.compound", ()):
        if sid not in seed:
            continue
        name, f, charge, g, seed_key, names, retired = seed[sid]
        if (retired != "0" or not g or not charge or seed_key != key or not name or name not in aliases
                or not _source_molecule(g, f, int(charge), new, key)):
            continue
        z = int(charge)
        links = _names(names)
        matched = [c for c in refs.get("chebi", ()) if c.removeprefix("CHEBI:") in links["ChEBI"]
                   and _same_owl(owl.get(c, {}), old, f, z, key)]
        if len(matched) != 1:
            continue
        cid, = matched
        if name.casefold() not in {s.casefold() for s in owl[cid]["names"]}:
            continue
        evidence = defaultdict(list)
        for ns, field in (("MetaCyc", "metacyc"), ("KEGG", "kegg.compound")):
            for code in sorted(links[ns].intersection(refs.get(field, ()))):
                row = db.execute("SELECT packet FROM annotation_molecule WHERE source=? AND accession=?",
                                 (ns, code)).fetchone()
                obj = json.loads(row[0]) if row else {}
                if ((obj.get("source"), obj.get("id"), obj.get("origin")) == (ns, code, "structure_archive")
                        and (obj["formula"], obj["charge"], obj["historical_inchikey"]) == (f, z, key)
                        and obj["name"].casefold() == name.casefold()
                        and _source_molecule(obj["smiles"], f, z, old, key)):
                    evidence[ns].append(code)
        if evidence.keys() != {"KEGG", "MetaCyc"} or any(len(codes) != 1 for codes in evidence.values()):
            continue
        salt = bool(re.fullmatch(re.escape(name) + r" sul(?:f|ph)ate salt", label, re.I))
        conflict = salt and not _composition(f).get("S")
        if label.casefold() != name.casefold() and not conflict:
            continue
        results.append(dict(name=name, original_name=label, aliases=aliases, formula=f, charge=z,
                            sulfate_salt=salt, name_formula_conflict=conflict, source_salt_verified=False,
                            unused_chebi=sorted(set(refs["chebi"]) - {cid}),
                            sources=dict(KEGG=evidence["KEGG"][0], MetaCyc=evidence["MetaCyc"][0],
                                         ModelSEED=sid, ChEBI=cid)))
    return results[0] if len(results) == 1 else None


def _originals(db, parent, child, before, after, sources, material):
    """The linked MetaCyc equation and raw ModelSEED equation must both replay."""
    _, reactions, _, _ = material
    read = _source_reader(db, {g: sources[m]["sources"]["ChEBI"] for m, k, q, g in before if m in sources})
    old, new = {}, {}
    for ns, acc, eq, raw, basis in db.execute("""SELECT source,accession,equation_id,packet,basis
            FROM annotation_source JOIN annotation_origin USING(source,accession)
            WHERE prior_id=? AND source IN ('MetaCyc','ModelSEED')""", (parent,)):
        packet = json.loads(raw)
        if (packet["source"], packet["id"]) != (ns, acc) or "reaction_accession" not in json.loads(basis):
            continue
        written, issue = _parse(packet["equation"], "history")
        if issue or written != packet["terms"] or any(r["sources"][ns] not in {m for m, k, q in written}
                                                     for r in sources.values()):
            continue
        if ns == "ModelSEED":
            if eq != child or reactions.get(acc) != (packet["equation"], "OK", "0"):
                continue
            column = after
        else:
            if packet.get("selected") != "history" or packet["source_equations"]["history"] != packet["equation"]:
                continue
            column = before
        key = signature([(g, role, Fraction(q)) for m, role, q, g in column])
        if _original(packet, key, read) == "exact_column":
            _, slots = _typed_terms(packet)
            actual = sorted((read(ns, m)[0], k, q) for m, k, q in slots)
            if any(actual == sorted((g, k, sign * Fraction(q)) for m, k, q, g in column) for sign in (-1, 1)):
                (old if ns == "MetaCyc" else new)[acc] = packet
    receipts = []
    for target in new.values():
        for cid, source in old.items():
            if cid in target["refs"].get("MetaCyc", ()):
                receipts.append(dict(ModelSEED=target, MetaCyc=source))
    return receipts[0] if len(receipts) == 1 else None


def _review(db, p, child, left, right, changed, specs, material):
    proof = _pair(left, right, changed, specs)
    if not proof:
        return "no_unique_reversible_form", {}
    before = [[m, k, q, specs[m][3]] for m, k, q in left]
    terms = [[m, k, q, proof["substitutions"].get(m, g)] for m, k, q, g in before]
    key, = db.execute("SELECT chemical_key FROM replay_equation WHERE id=? AND strict_structure",
                      (child,)).fetchone()
    if (not (record := _signature(terms)) or record[1] != key
            or balance([(*specs[m][1:3], Fraction(q)) for m, k, q in left])
            or any(_screen(specs[m], specs[m][3], True) for m, k, q in right)):
        raise ValueError("Changed strict target: " + child)
    proof.update(terms=terms, original_terms=before, chemical_key=key, annotation_transfer=False,
                 parent_verified=False, flux_transfer=False, molecules={})
    for m, item in proof["forms"].items():
        checked = _evidence(db, m, specs[m][0], item, material)
        if not checked:
            return "no_joint_molecular_evidence", proof
        proof["molecules"][m] = checked
    proof["originals"] = _originals(db, p, child, before, terms, proof["molecules"], material)
    if not proof["originals"]:
        return "no_joint_column_evidence", proof
    return "registered", proof


def audit(root, db):
    """Exhaust the R20 terminal-imine cohort against every current strict column."""
    terminal = {m for m, in db.execute("SELECT mid FROM recovery_centre_site WHERE decision='terminal_imine'")}
    specs = {m: (n, f, z, g) for m, n, f, z, g in db.execute("SELECT * FROM finite_compound")}
    repairs = defaultdict(dict)
    for p, m, g in db.execute("SELECT equation_id,mid,graph FROM direct_repair"):
        repairs[p][m] = (*specs[m][:3], g)
        if m in terminal:
            raise ValueError("An unresolved form was already repaired: " + m)
    parents, targets = {}, defaultdict(list)
    for p, part, raw, terms in db.execute("""SELECT id,partition,detail,terms FROM direct_outcome
            JOIN replay_equation USING(id,partition) WHERE structure='missing_required_evidence' ORDER BY id"""):
        blockers = json.loads(raw)["blockers"]
        if terminal.intersection(blockers):
            parents[p] = part, json.loads(terms), blockers
    shapes = {_shape(rows, specs) for part, rows, blockers in parents.values()
              if part == "metabolic" and terminal.issuperset(blockers)}
    for rid, raw in db.execute("""SELECT id,terms FROM replay_equation WHERE strict_structure
            AND partition='metabolic' ORDER BY id"""):
        terms = json.loads(raw)
        if (shape := _shape(terms, specs)) in shapes:
            targets[shape].append((rid, terms))
    for sql in _SCHEMA:
        db.execute(sql)
    material = _material(Path(root), db, terminal)
    states, trials = Counter(), Counter()
    with rdBase.BlockLogs():
        for p, (part, left, blockers) in parents.items():
            rows = db.execute("SELECT mid,role,q FROM annotation_term WHERE equation_id=? ORDER BY slot", (p,))
            if [list(r) for r in rows] != left:
                raise ValueError("Changed original slots: " + p)
            results = []
            if not terminal.issuperset(blockers):
                state = "other_blockers"
            elif part != "metabolic" or any(role for m, role, q in left):
                state = "transport_excluded"
            else:
                for rid, right in targets[_shape(left, specs)]:
                    checked = specs | repairs[rid] if rid in repairs else specs
                    verdict, detail = _review(db, p, rid, left, right, set(blockers), checked, material)
                    results.append((rid, verdict, detail))
                approved = [r for r, v, _ in results if v == "registered"]
                if len(approved) > 1:
                    raise ValueError("Competing strict drawings: " + p)
                state = "registered" if approved else "rejected" if results else "no_matching_composition"
            states[state] += 1
            db.execute("INSERT INTO broad_form_parent VALUES(?,?,?)",
                       (p, state, dump(dict(blockers=blockers, comparisons=len(results)))))
            for rid, verdict, proof in results:
                trials[verdict] += 1
                db.execute("INSERT INTO broad_form VALUES(?,?,?,?)", (p, rid, verdict, dump(proof)))
    return dict(parents=len(parents), decisions=dict(states), trials=dict(trials), registered=states["registered"],
                sha256={_CHEBI: _CHEBI_SHA, _BASE + "/snapshot.json": _SEED_MANIFEST})
