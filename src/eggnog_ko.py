"""Apply the pinned KEGG KO → EC crosswalk to missing eggNOG calls only."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .ec_specificity import gene_id


KO_INDEX = Path("data_available/ec_reference/ko_ec.tsv")
KO_SHA256 = "08d4b7b35fe76a8178d7d991ce77f7c51fb6063bc4ba6d684e1ab7cd15ca1894"


def _checked(path):
    data = path.read_bytes()
    if sha256(data).hexdigest() != KO_SHA256:
        raise ValueError("Expected the pinned KEGG link/enzyme/ko snapshot")
    return data


def install(source, root):
    """Install the checked file without overwriting an existing resource."""
    data = _checked(source)
    dest = root / KO_INDEX
    if dest.exists():
        _checked(dest)
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=dest.parent) as temp:
        staged = Path(temp) / dest.name
        staged.write_bytes(data)
        os.link(staged, dest)
    return dest


def _mapping(path):
    codes = defaultdict(set)
    for line in _checked(path).decode("utf-8").splitlines():
        ko, ec = line.split("\t")
        codes[ko.removeprefix("ko:")].add(ec.removeprefix("ec:"))
    return codes


def _raw_calls(path, targets):
    records = {}
    header = None
    with path.open(encoding="utf-8-sig") as handle:
        for line in handle:
            if line.startswith("#query\t"):
                fields = line.rstrip("\r\n").split("\t")
                if (header is not None or len(fields) != len(set(fields))
                        or not {"EC", "KEGG_ko"} <= set(fields)):
                    raise ValueError("Expected a unique eggNOG header with EC and KEGG_ko")
                header = fields
            if not line.strip() or line.startswith("#"):
                continue
            if not header:
                raise ValueError("Missing eggNOG annotation header")
            row = dict(zip(header, line.rstrip("\r\n").split("\t"), strict=True))
            gene = gene_id(row["#query"])
            if gene in targets:
                if gene in records:
                    raise ValueError(f"Duplicate raw eggNOG target: {gene}")
                records[gene] = row["EC"].strip(), row["KEGG_ko"].strip()
    if not header:
        raise ValueError("Missing eggNOG annotation header")
    return records


def ko_calls(files, targets, canonical, direct, external, path, counts):
    """Yield one backfill per eligible gene and audit all non-inferences.

    External hits support eligibility but never supply a second eggNOG vote.
    Do not split a multi-EC KO by intersecting its labels with search results.
    """
    codes = _mapping(files["ko"])
    raw = _raw_calls(files["egg_raw"], targets)
    if {g for g, (ec, _) in raw.items() if ec not in ("", "-")} != direct:
        raise ValueError("Raw eggNOG and workbook disagree on presence of EC annotations")
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("gene_id", "egg_ec", "KEGG_ko", "mapped_ec", "nonself_hits", "status"))
        for gene in sorted(targets):
            egg_ec, ko = raw.get(gene, ("", ""))
            match = re.fullmatch(r"(?:ko:)?(K\d{5})", ko)
            options = codes.get(match[1], set()) if match else set()
            ec = ";".join(sorted(options))
            hits = external[gene, ec] if len(options) == 1 else 0
            if gene not in raw:
                status = "no_eggnog_hit"
            elif gene in direct:
                status = "existing_egg_ec"
            elif ko in ("", "-"):
                status = "no_ko"
            elif not match:
                status = "multiple_or_invalid_ko"
            elif not options:
                status = "unmapped_ko"
            elif len(options) != 1:
                status = "ambiguous_ec"
            elif canonical(ec) != (ec, "current", "counted"):
                status = "not_current"
            elif not hits:
                status = "no_nonself_plm"
            else:
                status = "counted"
                yield gene, ec, ko, hits
            counts[status] += 1
            writer.writerow((gene, egg_ec, ko, ec, hits, status))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check and install a KEGG KO–EC TSV")
    parser.add_argument("source", type=Path)
    parser.add_argument("--resource-root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    print(install(args.source, args.resource_root))
