"""Read-only audit of fixed R28 members and their actual ionic representatives.

Require the original full graph and a reciprocal ChEBI conjugacy to explain
a conflicting name. The same spelling, formula or standard key is not proof.
"""
from collections import defaultdict
import gzip
import html
import json
from pathlib import Path
import re

from rdkit import Chem, rdBase

from src import agd_clause_graph as graph
from src import agd_direct_scope as direct


PINS = {direct._CHEBI: direct._CHEBI_SHA}
_CLASS = re.compile(rb'<rdf:Description rdf:about="http://purl.obolibrary.org/obo/CHEBI_(\d+)">')
_LINK = re.compile(r'<chemrof:conjugate_(acid|base)_of rdf:resource="http://purl.obolibrary.org/obo/CHEBI_(\d+)"/>')
_KEY = b"<chemrof:inchi_key_string>"


def _identity(row):
    return row["graph"], row["formula"], row["charge"]


def _scope(db):
    """Use actual slots, never all registry aliases of an H+ or a similar graph."""
    nodes, uses = {}, defaultdict(set)

    def bind(mid, row, term, rid, mode):
        if mid not in nodes:
            item, = db.execute("SELECT * FROM acid_active_compound WHERE id=?", (mid,)).fetchall()
            _, name, f, z, g = item
            if not name or name.strip().casefold() == "pmf":
                raise ValueError("Pseudo-compound in a real chemical slot: " + mid)
            nodes[mid] = dict(name=name, graph=g, charge=z, formula=f)
        if _identity(nodes[mid]) != _identity(row):
            raise ValueError("Registry graph or form mismatch: " + mid)
        uses[mid].add((term["mid"], rid, mode))

    for rid, raw in db.execute("SELECT equation_id,detail FROM relative_trial ORDER BY equation_id"):
        row = json.loads(raw)
        fixed = {t["mid"]: t for t in row["terms"] if not t["parent_mid"].startswith("POLYMER:")}
        # A proton and the PMF placeholders have the same graph. Only an
        # actual chosen registry molecule can identify the displayed name.
        if rid in row["represented_by"]:
            mids = {s["mid"] for s in row["proofs"][rid]["terms"]}
        else:
            mids = {m for m, in db.execute("SELECT mid FROM relative_term WHERE equation_id=?", (rid,))}
        for cid, t in fixed.items():
            if (t["evidence"].get("chebi") != cid or t["parent_mid"] != cid
                    or direct._strict(*_identity(t), t["inchikey"]) != t["graph"]):
                raise ValueError("Unsupported fixed term: " + cid)
            mid, = mids.intersection(t["exact"])
            bind(mid, t, t, rid, "exact")
        for other in row["related_by"]:
            proof = row["proofs"][other]
            if proof["mode"] != "relative_ion":
                raise ValueError("Unexpected representative proof: " + other)
            source = {s["target"]: s["source"] for s in proof["alignment"]["slots"]}
            if not {cid for cid, t in fixed.items() if t["graph"] != "[H+]"} <= set(source.values()):
                raise ValueError("Incomplete fixed member alignment: " + other)
            for s in proof["terms"]:
                # Free protons are accounted for separately in the ion proof.
                if s["mid"] in source:
                    t = fixed.get(source[s["mid"]])
                else:
                    t, = (x for x in fixed.values() if x["graph"] == s["graph"] == "[H+]")
                if t is not None:
                    bind(s["mid"], s, t, other, "relative_ion")
    return nodes, uses


def _forms(root, nodes):
    """The key without its protonation flag is a prefilter, not an identity."""
    stems = {Chem.MolToInchiKey(Chem.MolFromSmiles(t["graph"]))[:-1].encode() for t in nodes.values()}
    rows = {}
    with gzip.open(direct._check(Path(root) / direct._CHEBI, direct._CHEBI_SHA), "rb") as stream:
        for line in stream:
            match = _CLASS.match(line)
            if not match:
                continue
            block, keep = [], False
            for line in stream:
                if line.startswith(b"</rdf:Description>"):
                    break
                if line.startswith(_KEY):
                    keep = line[len(_KEY):].partition(b"<")[0][:-1] in stems
                block.append(line)
            if not keep:
                continue
            raw, number = b"".join(block).decode(), match[1].decode()
            cid = "CHEBI:" + number
            if ("<owl:deprecated" in raw or re.findall(r"<oboInOwl:id>(\d+)</", raw) != [number]):
                continue
            fields = {key: html.unescape(value) for key, value in re.findall(
                r"<chemrof:(\w+)(?: [^>]*)?>([^<]+)</", raw)}
            if not all(fields.get(k) for k in ("smiles_string", "generalized_empirical_formula", "charge",
                                              "inchi_string", "inchi_key_string")):
                continue
            f, z, key = (fields[k] for k in ("generalized_empirical_formula", "charge", "inchi_key_string"))
            g = direct._strict(fields["smiles_string"], f, z, key)
            if not g or not direct._same_owl(fields, g, f, int(z), key):
                continue
            label, = re.findall(r"<rdfs:label>([^<]+)</", raw)
            primary = re.findall(r"<name>([^<]+)</", raw)
            aliases = [label] + primary + re.findall(r"<oboInOwl:hasSynonym>([^<]+)</", raw)
            rows[cid] = dict(chebi=cid, graph=g, formula=f, charge=int(z), inchikey=key,
                             inchi=fields["inchi_string"], label=html.unescape(label),
                             name=html.unescape(primary[0] if len(primary) == 1 else label),
                             names={html.unescape(n).casefold() for n in aliases},
                             links={"CHEBI:" + code: typ for typ, code in _LINK.findall(raw)})
    return rows


def _conjugate(a, b):
    delta = b["charge"] - a["charge"]
    kind = {1: "base", -1: "acid"}
    if (delta not in kind or a["links"].get(b["chebi"]) != kind[delta]
            or b["links"].get(a["chebi"]) != kind[-delta]):
        return None
    proof = graph.transfer(a["graph"], b["graph"])
    return proof if proof and proof["mode"] == "atom_hq" else None


def _check(node, refs, forms):
    ids = {cid for cid, _, _ in refs}
    matches = [v for v in forms.values() if _identity(v) == _identity(node)
               and all(v["chebi"] == cid or _conjugate(forms[cid], v) for cid in ids)]
    if len(matches) != 1:
        raise ValueError("No unique compatible primary identity: " + node["name"])
    current, = matches
    old = node["name"].strip().casefold()
    if old in current["names"]:
        return None
    wrong = [(forms[cid], p) for cid in current["links"] if cid in forms
             and old in forms[cid]["names"] and (p := _conjugate(forms[cid], current))]
    if not wrong:
        return None
    if len(wrong) != 1:
        raise ValueError("Ambiguous old label: " + old)
    original, edit = wrong[0]

    def evidence(form):
        return {k: v for k, v in form.items() if k not in ("names", "links")}

    proof = dict(source="ChEBI", chebi=current["chebi"], graph=current["graph"], name=current["name"],
                 before=evidence(original), after=evidence(current), old_name=node["name"],
                 relation=original["links"][current["chebi"]], reverse=current["links"][original["chebi"]],
                 edit=dict(edit, mapping=list(edit["mapping"])), owl_sha256=direct._CHEBI_SHA,
                 occurrences=[list(x) for x in sorted(refs)])
    return node["name"], current["name"], proof


def collect(root, db):
    """Return only provable name conflicts, without changing the database."""
    with rdBase.BlockLogs():
        nodes, uses = _scope(db)
        if not nodes:
            return {}
        forms = _forms(root, nodes)
        return {m: fix for m, node in sorted(nodes.items()) if (fix := _check(node, uses[m], forms))}
