"""Replay source equations, not a join via common names, EC or MNX identity.

ModelSEED's historical provenance tables and its separate structure archive
are different snapshots. The latter supplies explicit formal charges. Retain
the original historical formula even if only a protonation state differs.
MNX records here are the source-specific stoichiometries in reac_xref, never
the normalized MNXR equation. A reference alone is not a chemical match.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from hashlib import sha1, sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import re

from rdkit import Chem, rdBase
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .agd_ez_index import _composition
from .agd_formula_graph import _concrete, unresolved_stereo
from .agd_formula_join import balance
from .agd_formula_trace import _check, _rows, _SEED_MANIFEST, _snapshot
from .agd_rescue_equations import _MOLS, _PINS, _SRC, _XREF
from .plmsearch_pipeline import file_sha256


_CACHE = "outputs/agd-annotation-union-20261220/inputs/external-raw"
_DOWNLOAD = "755a31040af5c22bc064a0e14253a5c880a752e067ecdbc0d240b5781758bd7b"
_RAW = Path("var/reaction-integration")
_DIR = {"KEGG": "full/modelseed-source-equation-evidence-input-v1",
        "MetaCyc": "full/modelseed-metacyc-independent-review"}
_TREE = "modelseed-2026/raw/github-tree.json"
_OLD = "full/v74-residual-author-history/raw"
_INDEX = "full/modelseed-v24-kegg-originals/original_entries.txt"
_EC = "outputs/ec-v2-20261216/coverage/kegg-ec-reaction.tsv"
_MOL = {
    "full/modelseed-v25-kegg-participant-originals/summary.json":
        "d358f4184315302beaf053c8331a7a13928c241d2518af6e6a7ca1ed805beb13",
    "full/modelseed-v35-kegg-originals/summary.json":
        "1fdf0b0c9b0895503cf5cafc7a94a07177b6b4a1519c265e6c4c1ad50911a057",
}
_PINS_EXTERNAL = {
    _OLD + "/source_provenance_acquisition.json": "cb5b1a4316f9e6cdbe763e248dbbdea9d2b682b901d8e1ed8ed555e08d7cc9f5",
    _OLD + "/acquisition.json": "c1c7180e1b3815fadc9b518f8dabe4950cb524dae8bfdc2153aa9644e21eebbf",
    _OLD + "/MetaCyc_Reactions.tbl": "57f33aaff27a960e534751871bb0d0fb0df80e809b7d3349be82356aba08a30e",
    _OLD + "/v1.1.1_reactions.tsv": "683ea9da22eb0fd00c4cacf766d2a19b039178882f102c69de824e44fb3054ec",
    _TREE: "6cf5a5bc8668c1404bee86f316a9ad06af88c3f11c16835a5d7efa7b2d3f2f01",
    _INDEX: "ffe399b608f73f88718275eb60147e47e53974e96839d30194edcc23d37534e9",
    _XREF: _PINS[_XREF],
    _MOLS: _PINS[_MOLS],
    **{name: digest for name, digest in _PINS.items() if name.startswith(_SRC)},
    **_MOL,
}
_EC_SHA = "c7046b57bad97d455fd8e73658ea213c95745fe9d92fa5ae5e752dec83ab9b94"
_ARROW = re.compile(r"\s+(<=>|=>|<=|-->|<--|=)\s+")
_NUMBER = r"(?:\d+(?:\.\d+)?|\d+/\d+)"
_PATTERNS = {
    "history": re.compile(rf"(?:\(({_NUMBER})\) )?([^\s\[\]]+)\[(\d+)\]"),
    "rest": re.compile(rf"(?:({_NUMBER}) )?([CG]\d{{5}})()"),
    "xref": re.compile(rf"({_NUMBER}) (?:keggC|keggG|metacycM):([^@\s]+)@(\S+)"),
}


def _parse(equation, kind):
    """Retain the written sides, including for <=. Never assign a flux direction."""
    parts = _ARROW.split(equation)
    if len(parts) != 3 or not parts[0] or not parts[2]:
        return [], "missing_side_or_arrow"
    terms = []
    for sign, side in ((-1, parts[0]), (1, parts[2])):
        for text in side.split(" + "):
            found = _PATTERNS[kind].fullmatch(text.strip())
            if not found:
                return [], "variable_or_unsupported_term"
            coef, cid, role = found.groups()
            if coef and coef.endswith("/0"):
                return [], "invalid_coefficient"
            value = Fraction(coef or "1")
            if value <= 0:
                return [], "invalid_coefficient"
            terms.append([cid, role or "0", str(sign * value)])
    if len({(cid, k) for cid, k, v in terms}) != len(terms):
        return terms, "repeated_participant_requires_context"
    if any(k == "cco:NIL" for _, k, _ in terms):
        return terms, "unknown_compartment"
    return terms, ""


def _table(path):
    return _rows(path, csv.QUOTE_NONE)


def _read_history(raw, files):
    tree = json.loads((raw / _TREE).read_bytes())
    blobs = {x["path"]: x for x in tree["tree"]}
    reactions, compounds = defaultdict(dict), defaultdict(dict)
    for ns, folder in _DIR.items():
        for kind in ("reactions", "compounds", "glycans") if ns == "KEGG" else ("reactions", "compounds"):
            path = raw / folder / f"{ns}_{kind}.tsv"
            blob = blobs[f"Biochemistry/Provenance/{ns}/{path.name}"]
            body = path.read_bytes()
            if len(body) != blob["size"] or sha1(f"blob {len(body)}\0".encode() + body).hexdigest() != blob["sha"]:
                raise ValueError("Changed Git blob: " + path.name)
            files[str(_RAW / folder / path.name)] = sha256(body).hexdigest()
            for r in _table(path):
                if kind == "reactions":
                    if r["id"] in reactions[ns]:
                        raise ValueError("Repeated history: " + r["id"])
                    reactions[ns][r["id"]] = r
                else:
                    other = compounds[ns].setdefault(r["id"], r)
                    if any(other[k] != r[k] for k in ("smiles", "inchikey", "formula", "charge")):
                        raise ValueError("Competing compounds: " + r["id"])
    return reactions, compounds, tree["sha"]


def _read_mnx(raw):
    records = defaultdict(dict)
    prefixes = {"keggR": "KEGG", "metacycR": "MetaCyc"}
    with (raw / _XREF).open() as stream:
        for line in stream:
            prefix, _, rest = line.partition(":")
            if prefix not in prefixes:
                continue
            rid, mnx, data = rest.rstrip("\n").split("\t")
            name, _, equation = data.rpartition("||")
            target = records[prefixes[prefix]]
            if rid in target or not equation:
                raise ValueError("Missing or ambiguous MNX source equation " + rid)
            target[rid] = dict(mnx=mnx, equation=equation, name=name.split("||")[0])
    if {s: len(v) for s, v in records.items()} != {"KEGG": 11863, "MetaCyc": 20242}:
        raise ValueError("Incomplete MNX 4.5 source tables")
    return records


def _entries(text):
    for entry in re.split(r"^///\s*$", text, flags=re.M):
        if not entry.strip():
            continue
        fields = defaultdict(list)
        key = None
        for line in entry.strip("\n").splitlines():
            key = line[:12].strip() or key
            fields[key].append(line[12:].strip())
        rid = " ".join(fields["ENTRY"]).split()
        if len(rid) != 2 or rid[1] != "Reaction" or not re.fullmatch(r"R\d{5}", rid[0]):
            raise ValueError("Not a KEGG reaction: " + str(rid))
        yield rid[0], dict(equation=" ".join(fields["EQUATION"]), name=" ".join(fields["NAME"]),
                           ec=" ".join(fields["ENZYME"]).split(),
                           rhea=re.findall(r"RHEA:\s*(\d+)", " ".join(fields["DBLINKS"])))


def _rest(raw, cache, files):
    # The index authenticates every historical official entry independently.
    official = {}
    for row in _table(raw / _INDEX):
        if row["acquisition_status"] != "original_equation_retrieved":
            continue
        rid = row["kegg_id"]
        path = (raw / _INDEX).parent / "records" / f"{rid}.txt"
        (code, item), = _entries(_check(path, row["entry_sha256"]).read_text())
        if code != rid or rid in official:
            raise ValueError("Unexpected KEGG archive entry " + rid)
        official[rid] = dict(item, receipt=row["entry_sha256"])
    if len(official) != 3720:
        raise ValueError("Incomplete KEGG official archive")
    digest = sha256()
    supplemental = set()
    for path in sorted(cache.iterdir()):
        if not path.is_file():
            continue
        pin = file_sha256(path)
        digest.update(f"{path.name}\t{pin}\n".encode())
        files[_CACHE + "/" + path.name] = pin
        if not path.name.startswith("records-"):
            continue
        expected = set(path.stem.removeprefix("records-").split("+"))
        for rid, item in _entries(path.read_text()):
            if rid not in expected or rid in official:
                raise ValueError("Repeated or unrequested official entry: " + rid)
            supplemental.add(rid)
            official[rid] = dict(item, receipt=path.name)
    if digest.hexdigest() != _DOWNLOAD:
        raise ValueError("Changed KEGG supplemental archive")
    roster = {line.split("\t")[0] for line in (cache / "ids.tsv").read_text().splitlines()}
    if len(roster) != 12582 or "12,582 entries" not in (cache / "info.txt").read_text():
        raise ValueError("Incomplete KEGG reference listing")
    return official, roster, len(supplemental)


def _catalogue(ns, reaction, xrefs, official, ec_links, roster):
    for rid in sorted(reaction.keys() | xrefs.keys() | official.keys()):
        hist, mnx, direct = reaction.get(rid), xrefs.get(rid), official.get(rid)
        versions = {k: rec["equation"] for k, rec in
                    (("history", hist), ("xref", mnx), ("rest", direct)) if rec}
        kind = "rest" if direct else ("history" if hist else "xref")
        eq = versions[kind]
        terms, issue = _parse(eq, kind)
        # Out-of-date KEGG and partitioned MNX equations retain their original
        # evidence but are not unique contemporary reaction identifiers.
        if ns == "KEGG" and rid not in roster:
            issue = issue or ("mnx_variant" if "#" in rid else "historical_only_id")
        refs = {}
        if mnx and mnx["mnx"].startswith("MNXR"):
            refs["MNX"] = [mnx["mnx"]]
        if direct and direct["rhea"]:
            refs["Rhea"] = sorted(set(direct["rhea"]))
        original_ec = [s for s in hist["enzymes"].split("|") if s] if hist else []
        ec = direct["ec"] if direct else original_ec
        if ns == "KEGG" and rid in roster and ec_links.get(rid):
            ec = sorted(ec_links[rid])
        name = ((direct or {}).get("name") or (hist or {}).get("names")
                or (mnx or {}).get("name") or "")
        yield dict(source=ns, id=rid, name=name, equation=eq, ec=sorted(set(ec)), refs=refs,
                   terms=terms, issue=issue, selected=kind, source_equations=versions,
                   ec_evidence=dict(history=original_ec, rest=(direct or {}).get("ec", []),
                                    kegg_link=sorted(ec_links.get(rid, ()))),
                   receipt=(direct or {}).get("receipt", ""),
                   listed_20261216=rid in roster if ns == "KEGG" else None)


def _mol_files(raw):
    result = {}
    for key in _MOL:
        mapping = json.loads((raw / key).read_bytes())["output_sha256"]
        for name, digest in mapping.items():
            if name.startswith("mol/"):
                path = _check((raw / key).parent / name, digest)
                mol = Chem.MolFromMolFile(str(path))
                if mol and all(a.GetAtomicNum() for a in mol.GetAtoms()):
                    graph = Chem.MolToSmiles(mol)
                    if result.setdefault(path.stem, graph) != graph:
                        raise ValueError("Competing official KEGG structures: " + path.stem)
    return result


def _computed(g):
    if not g or "*" in g:
        return None
    mol = Chem.MolFromSmiles(g)
    if not mol:
        return None
    z = Chem.GetFormalCharge(mol)
    formula = re.sub(r"[+-]\d*$", "", CalcMolFormula(mol))
    return formula, z, Chem.MolToInchiKey(mol)


def _chebi_witnesses(path):
    """Retain only named ChEBI graphs; an MNXM alias is not a certificate."""
    witnesses = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            mid, _, ref, f, z, _, _, key, g = line.rstrip("\n").split("\t")
            if ref.startswith("chebi:") and key and g and f and z:
                witnesses[key, f, z].append((ref, mid, g))
    return witnesses


def _refinement(h, s, checked, witnesses):
    """Only fill unspecified stereochemistry from the same accession's graph.

    The source-specific graph must already exist; use ChEBI solely to verify
    that exact graph, not to select an isomer from a list of candidates.
    """
    if not checked or not witnesses:
        return None
    graph = s["smiles"]
    f, z, key = checked
    hits = witnesses.get((key, f, str(z)))
    if not hits or f != s["formula"] or str(z) != s["charge"] or f != h["formula"]:
        return None
    if _computed(h.get("smiles")) != (f, z, h["inchikey"]) or _concrete(graph) != "ok":
        return None
    old, new = Chem.MolFromSmiles(h["smiles"]), Chem.MolFromSmiles(graph)
    if (not unresolved_stereo(old) or not new.HasSubstructMatch(old, useChirality=True)
            or Chem.MolToSmiles(new, isomericSmiles=False) != Chem.MolToSmiles(old, isomericSmiles=False)):
        return None
    for ref, mid, g in hits:
        mol = Chem.MolFromSmiles(g)
        if mol and Chem.MolToSmiles(mol) == Chem.MolToSmiles(new):
            return dict(graph_inchikey=key, witness=ref, witness_mnx=mid)
    return None


def _compound(ns, cid, history, structures, mol_files, witnesses=None):
    h = history.get(cid, {})
    s = structures.get(cid, {})
    raw_f, raw_z, raw_key = (h.get(k, "") for k in ("formula", "charge", "inchikey"))
    name = h.get("names", "").partition("|")[0]
    identity = dict(source=ns, id=cid, name=name, historical_formula=raw_f,
                    historical_charge=raw_z, historical_inchikey=raw_key)

    def result(smiles, f, z, reason):
        return dict(identity, smiles=smiles, formula=f, charge=z, origin=reason)

    # The explicitly charged structure archive is preferred to historical
    # records with placeholder 10^7. It must carry its own F and Q.
    graph = s.get("smiles", "")
    if graph and re.fullmatch("-?[0-9]+", s["charge"]) and s["charge"] != "10000000":
        z = int(s["charge"])
        if _composition(s["formula"]) and "*" not in graph:
            if raw_key:
                computed = _computed(graph)
                if not computed or computed[2][:-2] != raw_key[:-2]:
                    if conflict := _refinement(h, s, computed, witnesses):
                        return dict(result(graph, s["formula"], z, "verified_stereo_refinement"), **conflict)
                    # A contradictory named graph cannot silently replace the
                    # historical stereoisomer. Check the official MOL if present.
                    proof = _computed(mol_files.get(cid))
                    if not proof or proof[2][:-2] not in (raw_key[:-2], (computed or ("", 0, ""))[2][:-2]):
                        return result("", raw_f, None, "competing_structures")
                    return result(mol_files[cid], *proof[:2], "official_kegg_mol")
            return result(graph, s["formula"], z, "structure_archive")
    if cid in mol_files and (proof := _computed(mol_files[cid])):
        if not raw_key or proof[2][:-2] == raw_key[:-2]:
            return result(mol_files[cid], *proof[:2], "official_kegg_mol")
    graph = h.get("smiles", "")
    if raw_key and (proof := _computed(graph)) and raw_key == proof[2]:
        f, z, _ = proof
        observed, ref = _composition(f), _composition(raw_f)
        if observed and ref and raw_z == "10000000":
            if all(observed[e] == ref[e] for e in set(observed) | set(ref) if e != "H"):
                return result(graph, f, z, "history_structure_and_full_key")
        elif observed and ref and observed == ref and raw_z == str(z):
            return result(graph, f, z, "history_explicit")
    return result("", raw_f if raw_f != "null" else "", None,
                  "no_verified_structure" if h or s else "missing_source_compound")


def _emit(stream, row):
    stream.write(json.dumps(row, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n")


def _older_issues(row, compounds):
    """Audit all slots and signed arithmetic even for withdrawn source identifiers."""
    from .agd_union_prepare import _molecule

    if not row["terms"]:
        return dict(status="empty_or_unparsed")
    problems, typed, seen = {}, [], set()
    repeated = False
    for mid, role, q in row["terms"]:
        item = compounds[mid]
        _, _, graph, reason = _molecule(item)
        if reason:
            problems[mid] = reason
        if (graph, role) in seen:
            repeated = True
        seen.add((graph, role))
        typed.append((item["formula"], item["charge"], Fraction(q)))
    if problems:
        return dict(status="unresolved_structure", gaps=problems)
    residual = balance(typed)
    if residual:
        return dict(status="unbalanced", residual=residual)
    if repeated:
        return dict(status="repeated_slot")
    return dict(status="balanced")


def _older_table(raw, ns):
    """Use the separate publisher history, not obsolete flags in later releases."""
    if ns == "MetaCyc":
        filename, receipt = "MetaCyc_Reactions.tbl", "source_provenance_acquisition.json"
    else:
        filename, receipt = "v1.1.1_reactions.tsv", "acquisition.json"
    archive = raw / _OLD
    item, = (r for r in json.loads((archive / receipt).read_bytes()) if r.get("file") == filename)
    path = archive / filename
    blob = path.read_bytes()
    key = item.get("git_blob", item.get("git_blob_sha1"))
    if (sha256(blob).hexdigest() != item["sha256"] or len(blob) != item["bytes"]
            or sha1(f"blob {len(blob)}\0".encode() + blob).hexdigest() != key):
        raise ValueError("Changed archive: " + filename)
    return path, dict(commit=item["commit"], git_blob=key, source_file=filename)


def _older_rows(raw, ns, current):
    from .agd_union_models import _issue, _seed_terms

    path, provenance = _older_table(raw, ns)
    seen = set()
    for r in _table(path):
        rid = r["ID"] if ns == "MetaCyc" else r["id"]
        if rid in current:
            continue
        if not rid or rid in seen:
            raise ValueError("Duplicate historical accession: " + rid)
        seen.add(rid)
        if ns == "MetaCyc":
            name, eq, labels = r["NAMES"], r["EQUATION"], r["ECs"]
            terms, reason = _parse(eq, "history")
        else:
            name, eq, labels = r["name"], r["equation"], r["ec_numbers"]
            raw_terms = _seed_terms(eq, r["stoichiometry"])
            reason = _issue(raw_terms)
            # This is a time-scoped projection, not an assertion that the old
            # participant was independently described by the later snapshot.
            terms = [["v1.1.1:" + mid, role, q] for mid, role, q in raw_terms]
        ecs = sorted({v.removeprefix("EC-") for v in labels.split("|") if v not in {"", "null", "-"}})
        yield dict(source=ns, id=rid, name=name, equation=eq, terms=terms, ec=ecs, refs={},
                   selected="archived_only", issue="historical_only_id", term_issue=reason,
                   history=provenance)
    if len(seen) != {"MetaCyc": 184, "ModelSEED": 27}[ns]:
        raise ValueError("Incomplete historical delta: " + ns)


def _append_history(raw, sources, compounds, ns, current, known, resolve):
    rows = list(_older_rows(raw, ns, current))
    used = {mid for r in rows for mid, role, q in r["terms"]}
    added = used - known.keys()
    for mid in sorted(added):
        known[mid] = resolve(mid)
        _emit(compounds, known[mid])
    counts = Counter()
    for row in rows:
        row["chemical_check"] = _older_issues(row, known)
        counts[row["chemical_check"]["status"]] += 1
        _emit(sources, row)
    return dict(reactions=len(rows), with_terms=sum(bool(row["terms"]) for row in rows),
                has_ec=sum(bool(row["ec"]) for row in rows), compounds=len(added),
                with_smiles=sum(bool(known[m]["smiles"]) for m in added), chemistry=dict(counts))


def _seed_history(raw, sources, compounds, files):
    seed = raw / "modelseed-2026/raw"
    manifest = json.loads(_check(seed / "snapshot.json", _SEED_MANIFEST).read_bytes())
    files[str(_RAW / "modelseed-2026/raw/snapshot.json")] = _SEED_MANIFEST
    for entry in manifest["files"]:
        if re.fullmatch(r"Biochemistry/(?:compound|reaction)_\d+\.tsv", entry["path"]):
            files[str(_RAW / "modelseed-2026/raw" / entry["path"])] = entry["sha256"]
    ids = _snapshot(seed, manifest, "reaction", ("name",))
    data = _snapshot(seed, manifest, "compound", ("name", "formula", "charge", "smiles", "inchikey"))

    def resolve(mid):
        cid = mid.removeprefix("v1.1.1:")
        name, formula, charge, graph, key = data.get(cid, ("", "", "", "", ""))
        return dict(source="ModelSEED", id=mid, raw_id=cid, name=name, smiles=graph,
                    formula=formula if formula != "null" else "", inchikey=key,
                    charge=int(charge) if charge not in ("", "10000000", "null") else None,
                    structure_source="later_snapshot_by_id" if cid in data else "absent_from_later_snapshot")

    return _append_history(raw, sources, compounds, "ModelSEED", ids, {}, resolve)


def build(root: Path, r5: Path, out: Path) -> dict:
    """No R5 reaction is needed to reconstruct these independent source terms."""
    root, out = Path(root).resolve(), Path(out).resolve()
    if out.exists():
        raise FileExistsError(out)
    raw, cache = root / _RAW, root / _CACHE
    files = {str(_RAW / k): h for k, h in _PINS_EXTERNAL.items()}
    files[_EC] = _EC_SHA
    for filename, digest in files.items():
        _check(root / filename, digest)
    history, chemicals, tree = _read_history(raw, files)
    mnx = _read_mnx(raw)
    original, roster, expanded = _rest(raw, cache, files)
    links = defaultdict(set)
    for line in (root / _EC).read_text().splitlines():
        ec, rid = line.split("\t")
        links[rid.removeprefix("rn:")].add(ec.removeprefix("ec:"))
    if len(links) != 9753 or (roster | links.keys()) - history["KEGG"].keys() - mnx["KEGG"].keys() - original.keys():
        raise ValueError("Incomplete KEGG source coverage")
    out.parent.mkdir(exist_ok=True, parents=True)
    report = dict(input_sha256=files, tree=tree, rdkit=rdBase.rdkitVersion,
                  kegg_roster_20261216=len(roster), kegg_supplemental=expanded,
                  kegg_rest=len(original), kegg_ec_linked=len(links))
    with TemporaryDirectory(dir=out.parent) as temp, rdBase.BlockLogs():
        stage = Path(temp) / "external"
        stage.mkdir()
        mol_files = _mol_files(raw)
        witnesses = _chebi_witnesses(raw / _MOLS)
        with (stage / "sources.jsonl").open("x", encoding="utf-8") as sources, (
                stage / "compounds.jsonl").open("x", encoding="utf-8") as compounds:
            for ns in _DIR:
                use_kegg = ns == "KEGG"
                used, origins, states, selected = set(), Counter(), Counter(), Counter()
                records = _catalogue(ns, history[ns], mnx[ns], original if use_kegg else {},
                                     links if use_kegg else {}, roster)
                stats = Counter()
                for row in records:
                    _emit(sources, row)
                    used.update(c for c, k, q in row["terms"])
                    stats.update(reactions=1, has_ec=bool(row["ec"]), with_terms=bool(row["terms"]))
                    if row["issue"]:
                        states[row["issue"]] += 1
                    selected[row["selected"]] += 1
                structures = {r["external_id"]: r for r in _table(raw / _SRC / ns / "smiles.tsv")}
                current = {}
                for cid in sorted(used):
                    c = _compound(ns, cid, chemicals[ns], structures, mol_files if use_kegg else {}, witnesses)
                    current[cid] = c
                    _emit(compounds, c)
                    stats.update(compounds=1, with_smiles=bool(c["smiles"]))
                    origins[c["origin"]] += 1
                report[ns] = dict(stats, history=len(history[ns]), mnx_xref=len(mnx[ns]),
                                  issues=dict(states), selection=dict(selected), structure_status=dict(origins))
                if ns == "MetaCyc":
                    def more(cid):
                        return _compound("MetaCyc", cid, chemicals["MetaCyc"], structures, {}, witnesses)

                    extra = _append_history(raw, sources, compounds, ns,
                                            history[ns].keys() | mnx[ns].keys(), current, more)
                    report[ns]["archived_only"] = extra
                    report[ns]["issues"]["historical_only_id"] = extra["reactions"]
                    report[ns]["selection"]["archived_only"] = extra["reactions"]
                    for field in stats:
                        report[ns][field] += extra[field]
                del current
            report["ModelSEED"] = _seed_history(raw, sources, compounds, files)
        report["output_sha256"] = {p.name: file_sha256(p) for p in sorted(stage.iterdir())}
        (stage / "summary.json").write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
        stage.rename(out)
    return report
