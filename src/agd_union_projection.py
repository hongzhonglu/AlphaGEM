"""Recover archived typed source equations, not just MNX cross-reference labels."""
from collections import Counter, defaultdict
from contextlib import closing
from fractions import Fraction
import json
import re
import sqlite3

from .agd_formula_trace import _check
from .plmsearch_pipeline import file_sha256


_KEYS = {"vmhR": "VMH", "sabiorkR": "SABIO-RK", "seedR": "ModelSEED", "biggR": "BiGG"}
_PINS = {
    "rhea-143/raw/mnx45-reac_xref.tsv": "2610e2998f582043a4e9d1a8ce42b7a8f4e2480e54d03ded26a7e83fd401f229",
    "full/reference-snapshots/mnx45-chem_xref.tsv": "ba2451ffd9ba3342f8a64a966f8540d08ca82d9f70a28ee84a03aeb0bf6ed135",
    "rhea-143/raw/mnx45-chem_prop.tsv": "8463f8ee94a1eaec6d6820a05bf09455675a9eb41ac72230dd0d85c9d6c800d2",
}


def _parse(equation):
    parts = re.split(r" (<=>|-->|<--|=) ", equation)
    if len(parts) != 3:
        return [], "cannot_parse_arrow"
    terms = []
    sign = -1 if parts[1] != "<--" else 1
    for side, factor in [(parts[0], sign), (parts[2], -sign)]:
        for entry in side.split(" + "):
            m = re.fullmatch(r"(\S+) ([^@]+)@(\S+)", entry)
            if not m:
                return [], "unparsed_term"
            try:
                coefficient = Fraction(m[1])
            except (ValueError, ZeroDivisionError):
                return [], "variable_stoichiometry"
            if coefficient <= 0:
                return [], "invalid_coefficient"
            terms.append([m[2], m[3], str(factor * coefficient)])
    return terms, ""


def build(root, r5, out, *, inventory=None):
    """An MNX crosswalk projection has no independent EC or molecular authority."""
    paths = [_check(root / "var/reaction-integration" / p, h) for p, h in _PINS.items()]
    from .agd_union_prepare import lines

    inventory = inventory or out.parent
    # The original versioned roster wins over an MNX projection. Account for
    # historical registrations that are absent from *both* sets explicitly.
    available = set()
    rosters = {}
    for package in ("models", "external"):
        roster = inventory / package / "sources.jsonl"
        rosters[package] = file_sha256(roster)
        available.update((r["source"], r["id"]) for r in lines(roster))
    master = r5 / "alphagem_master.sqlite"
    out.mkdir(parents=True, exist_ok=False)
    needed = defaultdict(set)
    counts, seen = Counter(), set()
    with (out / "sources.jsonl").open("w") as f, paths[0].open() as stream:
        for line in stream:
            tag, _, rest = line.rstrip("\n").partition(":")
            if tag not in _KEYS or "||" not in rest:
                continue
            source = _KEYS[tag]
            sid, ref, text = rest.split("\t", 2)
            if (source, sid) in available:
                continue
            name, _, equation = text.rpartition("||")
            if (source, sid) in seen:
                raise ValueError("Duplicate original identifier")
            seen.add((source, sid))
            terms, issue = _parse(equation)
            for cid, role, q in terms:
                needed[cid].add(source)
            # A boundary/maintenance equation does not become a transport
            # reaction because its chemical cross-reference does.
            if source == "VMH" and sid.upper().startswith(("EX_", "SK_", "DM_", "BIOMASS")):
                issue = "boundary_or_biomass"
            if ref in {"EMPTY", "MNXR01", "MNXR02", "MNXR03"}:
                issue = issue or "special_mnx_reference"
            data = dict(source=source, id=sid, name=name, equation=equation, ec=[],
                        refs={"MNX": [ref]}, terms=terms, issue=issue, projection="MNXref 4.5")
            f.write(json.dumps(data, sort_keys=True) + "\n")
            counts[source] += 1
        with closing(sqlite3.connect(master.resolve().as_uri() + "?mode=ro", uri=True)) as db:
            for sid, in db.execute("""SELECT DISTINCT accession FROM reaction_accession
                    WHERE namespace='metacyc' ORDER BY 1"""):
                if ("MetaCyc", sid) not in available:
                    data = dict(source="MetaCyc", id=sid, name=sid, equation="", ec=[], refs={},
                                terms=[], issue="registration_only", projection="R5 reaction_accession")
                    f.write(json.dumps(data, sort_keys=True) + "\n")
                    counts["MetaCyc"] += 1
    refs, forms = defaultdict(set), {}
    with paths[1].open() as stream:
        for line in stream:
            key, _, rest = line.partition("\t")
            if key in needed and "secondary/obsolete/fantasy identifier" not in rest:
                refs[key].add(rest.partition("\t")[0])
    wanted = {m for group in refs.values() for m in group if len(group) == 1}
    with paths[2].open() as stream:
        for line in stream:
            if line.partition("\t")[0] in wanted:
                mid, name, _, formula, z, _, _, ik, g = line.rstrip("\n").split("\t")
                forms[mid] = dict(name=name, formula=formula, charge=int(z) if re.fullmatch(r"-?\d+", z)
                                  else None, smiles=g, inchikey=ik)
    with (out / "compounds.jsonl").open("w") as f:
        for cid, sources in sorted(needed.items()):
            targets = sorted(refs[cid])
            form = dict(name=cid, formula="", charge=None, smiles="")
            if len(targets) == 1 and targets[0] not in {"MNXM01", "MNXM02", "MNXM03"}:
                form = forms.get(targets[0], form)
            for source in sorted(sources):
                f.write(json.dumps(dict(source=source, id=cid, mnx_projection=targets, **form),
                                   sort_keys=True) + "\n")
    return dict(records=dict(counts), inputs=_PINS, rosters=rosters, master=file_sha256(master),
                outputs={p.name: file_sha256(p) for p in sorted(out.glob("*.jsonl"))})
