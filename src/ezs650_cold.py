"""Strict double-cold splits across the seven available ESIBank all_split sources."""

from hashlib import sha256
from io import BytesIO
from pathlib import Path

import pandas as pd
from rdkit import rdBase

from .ezs_nc_data import _indices, _normalize_lookup, canonical_smiles, normalize_sequence
from .ezs_nc_esibank import PAIR, S2

COHORT = "cold-seven"
SOURCES = tuple(name for name in S2 if name != "halogenase")
SPLITS = (("test", "testing"), ("val", "val"), ("train", "training"))


def pair_digest(frame):
    proteins = {s: sha256(s.encode("ascii")).hexdigest() for s in frame.sequence.unique()}
    return prediction_digest(frame.assign(sequence_sha256=frame.sequence.map(proteins)))


def prediction_digest(frame):
    keys = ["sequence_sha256", "smiles", "label"]
    records = sorted(f"{s}\t{m}\t{y}\n"
                     for s, m, y in frame[keys].itertuples(index=False, name=None))
    return sha256("".join(records).encode()).hexdigest()


def hold_out(pool):
    """Preserve held-out endpoints before using labels or deduplicating pairs."""
    reserved_seq, reserved_mol = set(), set()
    parts, audit = {}, {}
    for split, _ in SPLITS:
        raw = pool[split]
        valid = raw.dropna(subset=PAIR)
        conflict = valid.groupby(PAIR, sort=False).label.transform("nunique").gt(1)
        unique = valid[~conflict].drop_duplicates(PAIR)
        seen_seq = unique.sequence.isin(reserved_seq)
        seen_mol = unique.smiles.isin(reserved_mol)
        overlap = seen_seq | seen_mol
        part = unique[~overlap].reset_index(drop=True)
        reserved_seq.update(raw.sequence.dropna())
        reserved_mol.update(raw.smiles.dropna())
        if part.label.nunique() != 2:
            raise ValueError(f"Need both classes in {split}")
        parts[split] = part
        audit[split] = dict(
            input_rows=len(raw), invalid=len(raw) - len(valid), conflicts=int(conflict.sum()),
            duplicates=len(valid) - int(conflict.sum()) - len(unique),
            overlapping_protein_rows=int(seen_seq.sum()), overlapping_substrate_rows=int(seen_mol.sum()),
            excluded_overlap=int(overlap.sum()), rows=len(part), positives=int(part.label.sum()),
            sequences=part.sequence.nunique(), substrates=part.smiles.nunique(),
            sources=part.family.value_counts().to_dict(), pair_sha256=pair_digest(part))
    return {s: parts[s] for s in ("train", "val", "test")}, audit


class ColdTables:
    """Load and normalize the common lookup tables only once per four-fold run."""

    def __init__(self, root):
        self.root = Path(root)
        self.tables, self.hashes = {}, {}
        for name in SOURCES:
            prefix = Path("brenda") if name == "brenda" else Path("small_family", name)
            proteins = self._read(prefix / "enzymes.csv", ["sequences"], self.hashes).sequences
            ligand_file = "reaction_smiles.csv" if name == "brenda" else "substrates.csv"
            mol = self._read(prefix / ligand_file, ["substrates"], self.hashes).substrates
            if name != "brenda":
                check = self._read(prefix / "reactions.csv", ["substrates"], self.hashes)
                if not check.substrates.equals(mol):
                    raise ValueError(f"Inconsistent substrate lookup in {name}")
            self.tables[name] = (prefix, _normalize_lookup(proteins, normalize_sequence),
                                 _normalize_lookup(mol, canonical_smiles))

    def _read(self, name, columns, hashes):
        content = (self.root / name).read_bytes()
        hashes[str(name)] = sha256(content).hexdigest()
        return pd.read_csv(BytesIO(content), usecols=columns, dtype=str, skip_blank_lines=False,
                           keep_default_na=False)

    def prepare(self, fold):
        if type(fold) is not int or fold not in range(4):
            raise ValueError("Expected a public all_split fold 0..3")
        hashes = self.hashes.copy()
        pool, counts = {}, {}
        for split, source in SPLITS:
            rows, counts[split] = [], {}
            for family, (directory, enzymes, substrates) in self.tables.items():
                name = directory / "all_split" / f"{source}_datas_{fold}.csv"
                raw = self._read(name, ["enzyme", "reaction", "label", "structure_index"], hashes)
                if (not raw.label.isin(["0", "1"]).all()
                        or not raw.structure_index.str.fullmatch(r"-?\d+").all()):
                    raise ValueError(f"Invalid label or structure index in {name}")
                # Match published S2 population proxy. No structure input to the head.
                selected = raw.structure_index.astype("int64").ge(0)
                counts[split][family] = dict(raw=len(raw), selected=int(selected.sum()))
                rows.append(pd.DataFrame(dict(
                    sequence=_indices(raw.enzyme, len(enzymes), "enzyme").map(enzymes),
                    smiles=_indices(raw.reaction, len(substrates), "reaction").map(substrates),
                    label=raw.label.astype("int64"), family=family,
                )).loc[selected])
            pool[split] = pd.concat(rows, ignore_index=True)
        parts, stats = hold_out(pool)
        return parts, dict(cohort=COHORT, fold=fold, sha256=hashes, rdkit_version=rdBase.rdkitVersion,
                           source_counts=counts, splits=stats)
