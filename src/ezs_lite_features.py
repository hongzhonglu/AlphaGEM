"""Compact NC150 inputs: sequence segments and 2-D molecular descriptors only."""

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors

from .ezs_nc_data import canonical_smiles, normalize_sequence
from .ezs_nc_protein import ENCODER, SEGMENTS, WIDTH, encode

BITS = 2048
GROUPS = ("DE", "KR", "STNQH", "FWY", "AILMV", "GP", "C", "H")
SCHEMA = ("sequence-regions-v1", ENCODER, SEGMENTS, WIDTH, GROUPS, BITS, rdBase.rdkitVersion)
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=BITS, includeChirality=True)


def regional_composition(sequence):
    """Fractions over the same contiguous bins as the frozen sequence encoder."""
    size = len(sequence)
    regions = []
    for i in range(SEGMENTS):
        start = i * size // SEGMENTS
        end = max(start + 1, (i + 1) * size // SEGMENTS)
        part = sequence[start:end]
        regions.append([sum(part.count(aa) for aa in group) / len(part) for group in GROUPS])
    return regions


def molecular_features(smiles):
    """Counts preserve repeated fragments. Descriptor scales are fixed without fitting."""
    mol = Chem.MolFromSmiles(smiles)
    if not mol or not mol.GetNumAtoms() or not all(a.GetAtomicNum() for a in mol.GetAtoms()):
        raise ValueError("Expected a concrete molecular graph")
    n = mol.GetNumAtoms()
    desc = [
        sum(max(a.GetFormalCharge(), 0) for a in mol.GetAtoms()),
        sum(max(-a.GetFormalCharge(), 0) for a in mol.GetAtoms()),
        Lipinski.NumHDonors(mol) / 4,
        Lipinski.NumHAcceptors(mol) / 8,
        sum(a.GetIsAromatic() for a in mol.GetAtoms()) / n,
        Crippen.MolLogP(mol) / 5,
        rdMolDescriptors.CalcTPSA(mol) / 120,
        Descriptors.MolWt(mol) / 400,
        Lipinski.NumRotatableBonds(mol) / 8,
        Lipinski.RingCount(mol) / 4,
        rdMolDescriptors.CalcFractionCSP3(mol),
        len(Chem.GetMolFrags(mol)) - 1,
    ]
    fingerprint = MORGAN.GetCountFingerprintAsNumPy(mol)
    return np.minimum(fingerprint, 255).astype(np.uint8), np.asarray(desc, dtype=np.float32)


def feature_tables(sequences, molecules, device, cache=None):
    """Encode each distinct identity once. No activity or dataset identifiers."""
    if len(sequences) == 0 or len(molecules) == 0:
        raise ValueError("Empty feature table")
    sequences = [normalize_sequence(s) for s in sequences]
    molecules = [canonical_smiles(s) for s in molecules]
    if len(set(sequences)) != len(sequences) or len(set(molecules)) != len(molecules):
        raise ValueError("Expected a unique registry of normalized sequences and molecules")
    counts, descriptors = zip(*(molecular_features(s) for s in molecules))
    embeddings = encode(sequences, device, cache).astype(np.float16)
    composition = np.asarray([regional_composition(s) for s in sequences], dtype=np.float32)
    tables = dict(protein=embeddings, composition=composition,
                  counts=np.stack(counts), descriptors=np.stack(descriptors))
    if not all(np.isfinite(x).all() for x in tables.values()):
        raise ValueError("Non-finite input features")
    return tables
