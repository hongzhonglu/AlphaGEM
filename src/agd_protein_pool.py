"""Conditional protein-state equations, never an AGD formula or a flux permission.

The mean is a display proxy for one reference state of an unmodified chain.
Only independently documented differences between states enter the arithmetic.
The common unknown elemental vector and charge cancel separately in each
reaction. No chain or site identity is transferred to another reaction.
"""
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
import gzip
from hashlib import sha256
from html import unescape
import json
from pathlib import Path
import re
import sqlite3

from Bio.SeqIO.FastaIO import SimpleFastaParser
from rdkit import Chem, rdBase

from .agd_ez_index import _composition
from .agd_formula_join import balance
from .agd_formula_recovery import _export
from .agd_formula_residual import _form
from .agd_formula_sources import _FROZEN
from .agd_formula_trace import _check, _rows, _signed_slots, _SEED_MANIFEST
from .agd_rescue_authority import _R3, _aliases
from .agd_source_resolution import _AUDIT_FILE, _AUDIT_SHA, _audit_index


_R4 = "6084104b160361d638584fd27ab2f5c8ba89df778136e8a4e6c214ae5c170888"
_CATALOGUE = "3556bd87d30361ca6f6c345623808bcafdd923bd0bcb77077d28a2ddfa38fa0d"
_RDF = "rhea-143/raw/rhea.rdf.gz"
# Free, neutral amino acid minus H2O. Add one terminal water per linear chain.
_RESIDUES = {
    "A": "C3H5NO", "R": "C6H12N4O", "N": "C4H6N2O2", "D": "C4H5NO3",
    "C": "C3H5NOS", "E": "C5H7NO3", "Q": "C5H8N2O2", "G": "C2H3NO",
    "H": "C6H7N3O", "I": "C6H11NO", "L": "C6H11NO", "K": "C6H12N2O",
    "M": "C5H9NOS", "F": "C9H9NO", "P": "C5H7NO", "S": "C3H5NO2",
    "T": "C4H7NO2", "W": "C11H10N2O", "Y": "C9H9NO2", "V": "C5H9NO",
}


def _average(records):
    seen, counts = set(), Counter()
    rejected = duplicates = 0
    for title, sequence in records:
        key = sha256(sequence.encode("ascii")).hexdigest()
        if title != key:
            raise ValueError("Invalid EC protein sequence key")
        if key in seen:
            duplicates += 1
            continue
        seen.add(key)
        if not sequence or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", sequence):
            rejected += 1
            continue
        counts.update(sequence)
    n = len(seen) - rejected
    if not n:
        raise ValueError("No standard protein chains")
    sums = Counter(H=2*n, O=n)
    for code, count in counts.items():
        for element, number in _composition(_RESIDUES[code]).items():
            sums[element] += number * count
    mean = {k: str(Fraction(sums[k], n)) for k in "CHNOS"}
    display = "".join(f"{k}{round(Fraction(v))}" for k, v in mean.items() if round(Fraction(v)))
    return dict(sequences=len(seen), duplicates=duplicates, excluded_nonstandard=rejected,
                included=n, mean_residues=str(Fraction(sum(counts.values()), n)), amino_acids=dict(counts),
                neutral_chain_mean=mean, rounded_display=display,
                scope="Equal weight per distinct standard linear sequence; EC reference subset only. "
                      "No PTM, cofactor, absolute charge or species-specific protein assignment. "
                      "Round half to even for display only.")


def _parts(path):
    """Read all reactive parts, including those defined after their host."""
    hosts, parts = {}, {}
    obj = None
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("<rdf:Description "):
                obj = line.partition("http://rdf.rhea-db.org/")[2].partition('"')[0]
                if not obj.startswith("Compound_"):
                    obj = None
                record, links, peptide = {}, [], False
            elif not obj:
                continue
            elif line.startswith("</rdf:Description>"):
                if "_rp" in obj:
                    parts[obj] = record
                elif peptide and len(links) == 1:
                    hosts[record["accession"]] = (record["name"], links[0])
                obj = None
            elif "/GenericPolypeptide\"" in line and "<rdfs:subClassOf " in line:
                peptide = True
            elif line.startswith("\t<rh:"):
                key = line.partition(":")[2].partition(">")[0].split()[0]
                if key == "reactivePart":
                    links.append(line.partition("http://rdf.rhea-db.org/")[2].partition('"')[0])
                elif key in ("name", "formula", "charge", "accession", "position"):
                    record[key] = unescape(line.partition(">")[2].partition("<")[0])
                elif key == "chebi":
                    record["chebi"] = line.partition("obo/")[2].partition('"')[0]
    return {key: dict(host=name, reactive_part=link, **parts[link]) for key, (name, link) in hosts.items()}


# Closed registry of source compound pairs with an explicit state model.
# Require both the published composition difference and the expected redox
# chemistry. Missing formulas or inconsistent electron counts never pass.
_METAL = {
    ("cpd00109", "cpd00110"): "cytochrome c",
    ("cpd26784", "cpd26785"): "cytochrome c",
    ("cpd27029", "cpd27031"): "cytochrome b5",
    ("cpd27757", "cpd28082"): "ferredoxin",
    ("cpd27753", "cpd28078"): "adrenal ferredoxin",
    ("cpd27749", "cpd28073"): "putidaredoxin",
    ("cpd12711", "cpd12712"): "azurin",
    ("cpd27750", "cpd28075"): "rubredoxin",
    ("cpd27746", "cpd27884"): "plastocyanin",
    ("cpd15876", "cpd15877"): "2[4Fe-4S] ferredoxin",
}
_DITHIOL = {
    ("cpd27735", "cpd28060"): "thioredoxin",
    ("cpd11420", "cpd11421"): "thioredoxin",
    ("cpd12139", "cpd12072"): "protein disulfide",
    ("cpd15480", "cpd15481"): "glutaredoxin",
}


def _seed_pair(cids, compounds):
    for pair, family in (_METAL | _DITHIOL).items():
        if set(pair) != set(cids):
            continue
        a, b = [compounds[c][1:] for c in pair]
        x, y = _composition(a[0]), _composition(b[0])
        if not x or not y or not (x["R"] or x["X"]):
            return None
        expected = {"charge": "-1"} if pair in _METAL else {"H": "2"}
        if balance([(*a[:2], -1), (*b[:2], 1)]) != expected:
            return None
        return dict(basis="ModelSEED_state_pair", carrier=family, reference=pair[0], changed=pair[1],
                    delta=expected, source_states={c: compounds[c][:3] for c in pair})
    return None


def _typed_pair(first, second):
    """Conservative host, attachment and state compatibility, not a name search."""
    a, b = first["host"], second["host"]
    if a == b or first.get("position") != second.get("position"):
        return None
    for left, right in (("oxidized ", "reduced "), ("Fe(III)-", "Fe(II)-")):
        if a.startswith(left) and b.startswith(right) and a[len(left):] == b[len(right):]:
            carrier = a[len(left):]
            if (carrier.startswith("[") and carrier.endswith("]") and
                    not re.search(r"\bprotein\]$", carrier, re.I)):
                return carrier
    # The bracketed host and the attachment residue have to agree, including
    # any position. Do not combine modifications of different histidines.
    for residue in ("seryl", "threonyl", "lysyl", "histidyl", "tyrosyl", "arginyl", "cysteinyl"):
        if (a.startswith("L-" + residue + "-[") and a.endswith("]") and b.endswith("-" + a)
                and re.fullmatch(r"(?:O-phospho|N\((?:6|pros|tele)\)-(?:phospho|methyl|acetyl)|S-methyl)",
                                 b[:-(1+len(a))])):
            return a
    if (a == "holo-[ACP]" and b.endswith("-[ACP]") and
            all("serine residue" in x["name"] and "pantetheine" in x["name"] for x in (first, second))):
        return "[ACP]"
    return None


def _rhea_pair(gaps, evidence, source, parts):
    mapped = {}
    accessions = {t["accession"] for t in source["participants"]}
    for g in gaps:
        cid = g["compound_id"]
        matches = set(evidence[cid]["rhea"].split(";")) & accessions & parts.keys()
        if len(matches) != 1:
            return None
        mapped[cid] = matches.pop()
    if len(set(mapped.values())) != 2:
        return None
    for a, b in (list(mapped), list(reversed(mapped))):
        first, second = parts[mapped[a]], parts[mapped[b]]
        host = _typed_pair(first, second)
        if not host:
            continue
        if any(not x.get("chebi") or not _composition(x.get("formula"))
               or _composition(x["formula"]).keys() & {"R", "X"}
               or not re.fullmatch(r"-?\d+", x.get("charge", "")) for x in (first, second)):
            return None
        delta = balance([(first["formula"], first["charge"], -1), (second["formula"], second["charge"], 1)])
        if not delta or (host.startswith("[") and host != "[ACP]" and (
                delta.keys() - {"H", "charge"} or int(delta.get("H", 0)) - int(delta.get("charge", 0)) not in (1, 2))):
            return None
        return dict(basis="Rhea_143_reactive_parts", carrier=host, reference=a, changed=b,
                    delta=delta, master_id=source["master_id"], assignments=mapped,
                    source_states={a: first, b: second})
    return None


def _check_projection(source, states, slots, graphs, forms):
    """A Rhea state can only be used within its own signed source equation."""
    terms = {t["accession"]: t for t in source["participants"]}
    if (len(terms) != len(source["participants"]) or len(terms) != len(slots)
            or not source["source_balance"] or source["source_parse_issues"]
            or source["source_transport"] or source["known_source_locations"]
            or source["rhea_status"] != "Approved"):
        return "rhea_terms_or_scope"
    ratios = set()
    for mid, q, cid in slots:
        if cid in states["assignments"]:
            key = states["assignments"][cid]
        else:
            ik = Chem.MolToInchiKey(Chem.MolFromSmiles(graphs[mid]))
            f, z = forms[mid]
            matches = [k for k, t in terms.items() if k.startswith("CHEBI:") and ik and t.get("inchikey") == ik
                       and _composition(t.get("formula")) == _composition(f)
                       and t.get("charge") is not None and Fraction(t["charge"]) == z]
            if len(matches) != 1:
                return "rhea_fixed_graph_or_form"
            key = matches[0]
        ratios.add(Fraction(terms.pop(key)["signed_coefficient"]) / q)
    if len(ratios) != 1 or terms or not all(ratios):
        return "rhea_stoichiometry"
    states["scale_rhea_vs_agd"] = str(ratios.pop())
    return ""


def _estimate(mean, delta):
    """Apply the documented state delta to the chain reference for display.

    The unknown absolute charge is intentionally not set to zero. The
    reference proxy models a neutral chain, excluding native cofactors.
    """
    elements = {k: Fraction(v) + Fraction(delta.get(k, 0)) for k, v in mean.items()}
    for k in delta.keys() - mean.keys() - {"charge"}:
        elements[k] = Fraction(delta[k])
    if any(v < 0 for v in elements.values()):
        raise ValueError("Proxy cannot represent a negative atom count")
    rounded = "".join(k + (str(round(n)) if round(n) != 1 else "")
                      for k, n in sorted(elements.items()) if round(n))
    return dict(rounded_proxy=rounded, exact_proxy={k: str(v) for k, v in elements.items()},
                absolute_charge=None, relative_charge=delta.get("charge", "0"))


def _balanced(eq, mean):
    """Check the common symbolic charge AND the exact mean and state parts."""
    net = Counter()
    with_pool = Counter()
    for item in eq:
        q = Fraction(item["coefficient"])
        if "state_delta" in item:
            estimate = _estimate(mean, item["state_delta"])
            if any(item.get(k) != v for k, v in estimate.items()):
                return False
            pool = item["pool"], item.get("role", 0)
            net[pool] += q
            with_pool[pool] += q
            composition = item["state_delta"]
            for k, v in item["exact_proxy"].items():
                with_pool[k] += q * Fraction(v)
            with_pool["charge"] += q * Fraction(item["relative_charge"])
        else:
            composition = dict(_composition(item["formula"]), charge=item["charge"])
        for k, v in composition.items():
            net[k] += q * Fraction(v)
            if "state_delta" not in item:
                with_pool[k] += q * Fraction(v)
    return not any(net.values()) and not any(with_pool.values())


def _assess(pid, gaps, record, terms, compounds, evidence, source, parts, graphs, forms, mean):
    if len(gaps) != 2 or any(role for _, _, role, _ in terms):
        return "requires_distinct_sites_or_additional_participants", {}, None
    a, b = gaps
    if a["compound_id"] == b["compound_id"] or Fraction(a["coefficient"]) != -Fraction(b["coefficient"]):
        return "carrier_does_not_cancel", {}, None
    cids = [a["compound_id"], b["compound_id"]]
    states = _rhea_pair(gaps, evidence, source, parts) if source else None
    if not states:
        states = _seed_pair(cids, compounds)
    if not states:
        return "no_independent_state_pair", {}, None
    projection = _signed_slots(record, terms)
    if len(projection) != len(terms) or any(len(v) != 1 for v in projection.values()):
        return "ambiguous_projection", {}, None
    slots = [(mid, Fraction(q), projection[mid, role][0][0]) for _, mid, role, q in terms]
    if not set(cids).issubset(cid for mid, q, cid in slots):
        raise ValueError("Carrier source mismatch: " + pid)
    equation, fixed = [], []
    for mid, q, cid in slots:
        entry = dict(compound=cid, agd=mid, coefficient=str(q), role=0)
        if cid in cids:
            delta = states["delta"] if cid == states["changed"] else {}
            entry.update(pool="pool:" + pid, state_delta=delta, **_estimate(mean, delta))
        else:
            name, f, z, g = compounds[cid]
            if (mid not in graphs or not _composition(f) or z in (None, "", "null", "10000000")
                    or _composition(f).keys() & {"R", "X"}):
                return "unverified_fixed_chemistry", dict(compound=cid), None
            kind, proof = _form(g, graphs[mid], f, z)
            if kind not in ("identical", "verified_form"):
                return "unverified_fixed_form", dict(compound=cid, reason=kind), None
            fixed.append(graphs[mid])
            entry.update(formula=forms[mid][0], charge=forms[mid][1], form_evidence=proof)
        equation.append(entry)
    if not fixed or len(set(fixed)) != len(fixed):
        return "missing_or_repeated_fixed_core", {}, None
    if "master_id" in states:
        if reason := _check_projection(source, states, slots, graphs, forms):
            return reason, dict(master_id=states["master_id"]), None
    if not _balanced(equation, mean):
        return "state_difference_not_balanced", states, None
    return "conditional_protein_balance", states, equation


def build_protein(root: Path, r3: Path, r4: Path, out: Path) -> dict:
    ref = root / "data_available/ec_reference/uniprot_2026_04"
    catalogue = json.loads(_check(ref / "catalogue.json", _CATALOGUE).read_bytes())
    with _check(ref / "proteins.fasta", catalogue["files"]["proteins.fasta"]).open() as f:
        mean = _average(SimpleFastaParser(f))
    if mean["sequences"] != catalogue["counts"]["sequences"]:
        raise ValueError("EC protein sequence count mismatch")
    mean.update(release=catalogue["release"], fasta_sha256=catalogue["files"]["proteins.fasta"])
    raw = root / "var/reaction-integration"
    parts = _parts(_check(raw / _RDF, _FROZEN[_RDF]))
    seed = raw / "modelseed-2026/raw"
    snapshot = json.loads(_check(seed / "snapshot.json", _SEED_MANIFEST).read_bytes())
    refs = _aliases(seed, snapshot, "Reaction", "Rhea")
    ledger = root / _AUDIT_FILE
    info = ledger.stat()
    records = _audit_index(ledger, (info.st_ino, info.st_size, info.st_ctime_ns))
    r3_hashes = json.loads(_check(r3 / "summary.json", _R3).read_bytes())["output_sha256"]
    r4_hashes = json.loads(_check(r4 / "summary.json", _R4).read_bytes())["output_sha256"]
    for key in ("trace/missing_terms.tsv", "sources/compound_evidence.tsv", "molecules.tsv"):
        _check(r3 / key, r3_hashes[key])
    master = _check(r4 / "alphagem_master.sqlite", r4_hashes["alphagem_master.sqlite"])
    evidence = {r["compound_id"]: r for r in _rows(r3 / "sources/compound_evidence.tsv")}
    graphs = {r["metabolite_id"]: r["smiles"] for r in _rows(r3 / "molecules.tsv") if r["status"] == "ok"}
    gaps, terms = defaultdict(list), defaultdict(list)
    decisions, equations = [], []
    with closing(sqlite3.connect(master.as_uri() + "?mode=ro", uri=True)) as db, rdBase.BlockLogs():
        # An independently open alternative does not resolve the original
        # protein state. Audit all missing-composition originals, even those
        # with a previous alternative or a structural instance.
        todo = {r["reaction_id"]: r["source_id"] for r in _rows(
            _check(r3 / "trace/missing_reactions.tsv", r3_hashes["trace/missing_reactions.tsv"]))}
        for row in _rows(r3 / "trace/missing_terms.tsv"):
            if row["reaction_id"] in todo:
                gaps[row["reaction_id"]].append(row)
        if gaps.keys() != todo.keys() or len(todo) != 18062:
            raise ValueError("Incomplete protein review cohort")
        for rid, *term in db.execute("SELECT reaction_id,slot,metabolite_id,role,coefficient FROM reaction_term "
                                     "ORDER BY reaction_id,slot"):
            if rid in todo:
                terms[rid].append(term)
        compounds = {cid: (n, f, z, g) for cid, n, f, z, g in db.execute("""
            SELECT source_id,json_extract(decision,'$.original_name'),json_extract(decision,'$.source_formula'),
            json_extract(decision,'$.source_charge'),json_extract(decision,'$.source_smiles')
            FROM modelseed_compound_intake""")}
        forms = {m: (f, int(z)) for m, f, z in db.execute("SELECT id,formula,charge FROM metabolite")
                 if m in graphs and z is not None and z == int(z)}
        if forms.keys() != graphs.keys():
            raise ValueError("Invalid AGD compound charges")
        for p, sid in sorted(todo.items()):
            record = json.loads(db.execute("SELECT details FROM modelseed_annotation_intake WHERE source_id=?",
                                           (sid,)).fetchone()[0])
            masters = {records[k]["master_id"] for k in refs[sid] if k in records}
            source = records[next(iter(masters))] if len(masters) == 1 and refs[sid] <= records.keys() else None
            status, detail, eq = _assess(p, gaps[p], record, terms[p], compounds, evidence,
                                         source, parts, graphs, forms, mean["neutral_chain_mean"])
            decisions.append(dict(parent_id=p, outcome=status, detail=json.dumps(detail, sort_keys=True)))
            if eq:
                equations.append(dict(parent_id=p, source_id=sid, equation=json.dumps(eq, sort_keys=True),
                                      proof=json.dumps(detail, sort_keys=True)))
    out.mkdir(parents=True, exist_ok=True)
    (out / "mean.json").write_text(json.dumps(mean, indent=2, sort_keys=True) + "\n")
    _export(out / "decisions.tsv", ("parent_id", "outcome", "detail"), decisions)
    _export(out / "equations.tsv", ("parent_id", "source_id", "equation", "proof"), equations)
    restored = {r["parent_id"]: r for r in _rows(out / "equations.tsv")}
    if restored.keys() != {r["parent_id"] for r in decisions if r["outcome"] == "conditional_protein_balance"}:
        raise ValueError("Protein evidence link mismatch")
    for p, row in restored.items():
        if row["source_id"] != todo[p] or not _balanced(json.loads(row["equation"]), mean["neutral_chain_mean"]):
            raise ValueError("Invalid protein equation readback: " + p)
    return dict(protein_mean=mean, decisions=dict(Counter(r["outcome"] for r in decisions)),
                equations=len(equations), basis=dict(Counter(json.loads(r["proof"])["basis"] for r in equations)),
                frozen=dict(r3=_R3, r4=_R4, rhea=_FROZEN[_RDF], audit=_AUDIT_SHA, catalogue=_CATALOGUE))
