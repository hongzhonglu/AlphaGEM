"""R24: classify KEGG ENZYME references without granting model admission.

A REACTION reference can be a substep of an overall reaction. An ALL_REAC
(other) listing is neither a direct reference nor a hierarchy edge. For a
specific instance require matching EC, parent and child on *both* records.
"""
from collections import Counter
import json
from pathlib import Path
import re

from . import agd_clause_kegg as kegg
from .agd_domain_authority import _fields
from .agd_formula_trace import _check
from .agd_primary_kegg import _BASE


_FOLDER = kegg._FOLDER / "classes"
_PIN = "f56d7f07f56b27cd489cb5bfa9e37cde05bbee13262dbd1ff5878e60bc6a88a2"


def _enzymes(root, ecs):
    manifest = json.loads(_check(root / _FOLDER / "manifest.json", _PIN).read_bytes())
    enzymes = {}
    for name, rec in manifest.items():
        ids = rec["ids"]
        url = _BASE + "+".join("ec:" + ec for ec in ids)
        if (not 1 <= len(ids) <= 10 or rec["url"] != url or rec["final"] != url
                or rec["status"] != 200 or not rec["date"] or not rec["utc"]
                or not rec["content_type"].startswith("text/plain")):
            raise ValueError("Invalid KEGG ENZYME receipt: " + name)
        path = _FOLDER / name
        raw = _check(root / path, rec["sha256"]).read_text()
        receipt = dict(file=str(path), sha256=rec["sha256"], url=url, manifest_sha256=_PIN)
        for ec, row in zip(ids, _fields(raw), strict=True):
            if row["ENTRY"].split() != ["EC", ec, "Enzyme"] or ec in enzymes:
                raise ValueError("Ambiguous KEGG ENZYME: " + ec)
            enzymes[ec] = row, receipt
    if enzymes.keys() != ecs:
        raise ValueError("KEGG ENZYME coverage differs from the reaction archive")
    return enzymes


def _brite(block):
    """Keep actual BRITE indentation; field flattening loses sibling boundaries."""
    levels, paths = [], []
    active = False
    for line in block.splitlines():
        if line[:12].strip():
            active = line[:12].strip() == "BRITE"
        if not active or not line[12:].strip():
            continue
        text = line[12:]
        depth = len(text) - len(text.lstrip())
        while levels and levels[-1][0] >= depth:
            levels.pop()
        header = re.search(r"\[BR:(br[0-9]+)\]", text) if not depth else None
        token = header[1] if header else text.split()[0]
        levels.append((depth, token))
        if re.fullmatch(r"R[0-9]{5}", token):
            paths.append([key for _, key in levels])
    return paths


def _paths(root, equations):
    """Rebind every supplied equation to its authenticated full KEGG record."""
    manifest = json.loads(_check(root / kegg._FOLDER / "manifest.json", kegg._PIN).read_bytes())
    paths = {}
    for name, rec in manifest.items():
        if not rec["ids"][0].startswith("R"):
            continue
        raw, receipt = kegg._file(root, name, rec)
        blocks = raw.split("///")[:-1]
        for code, row, block in zip(rec["ids"], _fields(raw), blocks, strict=True):
            expected = kegg._equation((row, receipt))
            if (row["ENTRY"].split() != [code, "Reaction"] or code in paths
                    or any(equations.get(code, {}).get(k) != v for k, v in expected.items())):
                raise ValueError("Mismatched KEGG reaction: " + code)
            paths[code] = _brite(block)
    if paths.keys() != equations.keys():
        raise ValueError("Unrequested KEGG reaction")
    return paths


def _clauses(reaction):
    """Map only bracketed RN references, scoped to the clause that cites them."""
    result = {}
    for clause in reaction.split(";"):
        clause = clause.strip()
        marker = re.match(r"^\(([0-9]+)([a-z]?)\) ", clause)
        if "(overall reaction)" in clause:
            role = "overall"
        elif marker:
            role = "step" if marker[2] else "alternative"
        else:
            role = "main"
        for group in re.findall(r"\[RN:([^\]]+)\]", clause):
            for code in group.split():
                if not re.fullmatch(r"R[0-9]{5}", code) or code in result:
                    raise ValueError("Ambiguous KEGG REACTION reference: " + code)
                result[code] = role, clause
    return result


def _listing(text):
    """Parse the full ALL_REAC syntax seen in this release, including (G)."""
    main, sep, other = text.partition("(other)")
    main = main.strip().removesuffix(";").strip()
    left, arrow, right = main.partition(">")

    def codes(group):
        result = []
        for token in group.split():
            match = re.fullmatch(r"(R[0-9]{5})(?:\(G\))?", token)
            if not match:
                raise ValueError("Unknown KEGG ALL_REAC syntax: " + text)
            result.append(match[1])
        return result

    parents, children, others = codes(left), codes(right), codes(other)
    all_ids = parents + children + others
    if (len(set(all_ids)) != len(all_ids) or not all_ids or (sep and not others)
            or (arrow and (len(parents) != 1 or not children))):
        raise ValueError("Ambiguous KEGG ALL_REAC hierarchy: " + text)
    return parents, children, others


def _classify(code, ec, row, paths):
    clauses = _clauses(row["REACTION"])
    bases, children, others = _listing(row["ALL_REAC"])
    if code in bases:
        relation = "direct"
    elif code in children:
        relation = "child"
    elif code in others:
        relation = "other"
    else:
        relation = "unlisted"
    role, clause = clauses.get(code, (relation, ""))
    parent = bases[0] if relation == "child" else None
    reverse = [p for p in paths if p[0] == "br08201" and p[-2:] == [ec, code]]
    hierarchy = [p for p in paths if p[0] == "br08202" and ec in p and p[-1] == code]
    issue = ""
    if set(clauses) != set(bases):
        issue = "reaction_listing_conflict"
    elif len(reverse) != 1:
        issue = "missing_or_ambiguous_brite_ec"
    elif relation == "unlisted":
        issue = "missing_enzyme_reverse_link"
    elif parent and (len(hierarchy) != 1 or hierarchy[0][-3:] != [ec, parent, code]):
        issue = "missing_or_conflicting_iubmb_parent"
    elif not parent and hierarchy:
        issue = "unexpected_iubmb_parent"
    return dict(code=code, ec=ec, relation=relation, role=role, issue=issue,
                clause=clause, parent=parent, bases=bases, reaction=row["REACTION"],
                all_reac=row["ALL_REAC"], brite=reverse, iubmb=hierarchy)


def load(root, equations):
    """Return evidence per complete (reaction, EC) pair, with no admission flags."""
    root = Path(root)
    paths = _paths(root, equations)
    ecs = {ec for item in equations.values() for ec in item["complete_ec"]}
    enzymes = _enzymes(root, ecs)
    mapping = {}
    for code, item in sorted(equations.items()):
        for ec in item["complete_ec"]:
            row, receipt = enzymes[ec]
            evidence = _classify(code, ec, row, paths[code])
            evidence["receipt"] = dict(enzyme=receipt, reaction=item["receipt"])
            mapping[code, ec] = evidence
    pins = {str(_FOLDER / "manifest.json"): _PIN, str(kegg._FOLDER / "manifest.json"): kegg._PIN}
    stats = dict(enzymes=len(enzymes), pairs=len(mapping), reactions=len({r for r, _ in mapping}),
                 relations=dict(Counter(v["relation"] for v in mapping.values())),
                 roles=dict(Counter(v["role"] for v in mapping.values())),
                 issues=dict(Counter(v["issue"] for v in mapping.values() if v["issue"])),
                 inputs=pins, sha256=pins)
    return mapping, stats
