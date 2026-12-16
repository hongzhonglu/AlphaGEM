"""EZSpecificity inference on prepared target complexes; no labels or pickle input.

Feature producers supply per-sequence ESM2 and per-graph GROVER vectors, and
one matching complex per pair. The manifest protects these inputs from drift;
it cannot establish the scientific quality of the external features or pose.
"""

from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import BadZipFile

import numpy as np
from rdkit import Chem
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator

from .agd_ez_index import canonical_smiles
from .ec_specificity import content_digest
from .ezspecificity_runtime import _run_fold
from .plmsearch_pipeline import file_sha256


_FORMAT = "alphagem-ez-complex-v1"


def feature_paths(pair):
    """Return paths relative to the prepared feature directory for a validated pair."""
    sequence, graph = pair.get("sequence"), pair.get("smiles")
    if not isinstance(sequence, str) or not re.fullmatch(r"[A-Z]{1,1450}", sequence):
        raise ValueError("Expected 1–1450 uppercase residues, without gaps or stop tokens")
    if not graph or canonical_smiles(graph) != graph:
        raise ValueError("Expected a canonical isomeric SMILES")
    key = content_digest(dict(sequence=sequence, smiles=graph))
    if pair.get("pair_id") != key:
        raise ValueError("EZSpecificity pair_id does not match its sequence and graph")
    return dict(enzyme=f"enzymes/{sha256(sequence.encode()).hexdigest()}.npz",
                substrate=f"substrates/{sha256(graph.encode()).hexdigest()}.npz",
                pocket=f"complexes/{key}.pdb", ligand=f"complexes/{key}.sdf")


def _inputs(pairs):
    if not isinstance(pairs, (tuple, list)) or not pairs:
        raise ValueError("Expected nonempty EZSpecificity input")
    distinct, files = {}, set()
    for pair in pairs:
        if not isinstance(pair, dict):
            raise ValueError("Expected a sequence and substrate pair")
        files.update(feature_paths(pair).values())
        distinct[pair["pair_id"]] = pair
    return list(distinct.values()), sorted(files)


def index_features(features, pairs):
    """Seal trusted producer outputs once. Never create or update a manifest while scoring."""
    directory = Path(features).resolve(strict=True)
    _, names = _inputs(pairs)
    manifest = dict(schema=_FORMAT, files={n: file_sha256(directory / n) for n in names})
    path = directory / "manifest.json"
    with TemporaryDirectory(dir=directory) as tmp:
        staged = Path(tmp) / path.name
        staged.write_text(json.dumps(manifest, sort_keys=True, indent=2) + "\n", encoding="utf-8")
        os.link(staged, path)
    return path


def _read_feature(directory, name, digests):
    data = (directory / name).read_bytes()
    if sha256(data).hexdigest() != digests[name]:
        raise ValueError(f"EZSpecificity feature digest mismatch: {name}")
    return data


def _array(archive, name, shape):
    arr = archive[name]
    if (arr.dtype.kind != "f" or arr.shape != shape or not np.isfinite(arr).all()
            or not arr.any()):
        raise ValueError(f"Invalid EZSpecificity array {name}, expected shape {shape}")
    return arr.astype(np.float32, copy=False)


def _vectors(data, identity, expected, shapes):
    try:
        with np.load(BytesIO(data), allow_pickle=False) as archive:
            if archive[identity].item() != expected:
                raise ValueError(f"Feature {identity} does not match the requested pair")
            return {k: _array(archive, k, shape) for k, shape in shapes.items()}
    except (BadZipFile, EOFError, KeyError, TypeError) as exc:
        raise ValueError(f"Invalid EZSpecificity NPZ for {identity}") from exc


def _ligand(raw, graph):
    """Check stereo and the zero-based SDF atom → GROVER row permutation."""
    block, _, tail = raw.decode("utf-8").partition("$$$$")
    mol = Chem.MolFromMolBlock(block, removeHs=False)
    if (tail.strip() or mol is None or not mol.GetConformer().Is3D()
            or not np.isfinite(mol.GetConformer().GetPositions()).all()):
        raise ValueError("Expected exactly one finite 3D SDF ligand")
    ref = Chem.MolFromSmiles(graph)
    count = ref.GetNumAtoms()
    if (not 1 < count <= 280 or ref.GetNumHeavyAtoms() != count
            or sorted(a.GetAtomMapNum() for a in mol.GetAtoms()) != list(range(count))):
        raise ValueError("Expected 2–280 heavy atoms mapped to zero-based substrate positions")
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(atom.GetAtomMapNum() + 1)
    for atom in ref.GetAtoms():
        atom.SetAtomMapNum(atom.GetIdx() + 1)
    if Chem.MolToSmiles(mol, isomericSmiles=True) != Chem.MolToSmiles(ref, isomericSmiles=True):
        raise ValueError("SDF ligand graph, stereochemistry or atom order disagrees with substrate")
    # Use the same unsanitized atom features as the checkpoint's upstream loader.
    return Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)


def _pocket(raw, sequence):
    from Datasets.Structure.protein_ligand import PDBProtein

    text = raw.decode("utf-8")
    if any(line.startswith(("MODEL ", "ENDMDL")) for line in text.splitlines()):
        raise ValueError("Expected one unambiguous PDB pocket")
    try:
        pocket = PDBProtein(text, mode="block")
    except (IndexError, KeyError, AssertionError, RuntimeError) as exc:
        raise ValueError("Invalid PDB pocket") from exc
    if len({a["chain"] for a in pocket.atoms}) != 1 or not np.isfinite(pocket.pos).all():
        raise ValueError("Expected a finite single-chain PDB pocket")
    for atom in pocket.atoms:
        index = atom["res_id"] - 1
        if (atom["res_insert_id"] or not 0 <= index < len(sequence)
                or sequence[index] != pocket.AA_NAME_SYM.get(atom["res_name"])):
            raise ValueError("Pocket residues must match the one-based target sequence")
    return pocket.to_dict_atom()


def _check_pose(protein, ligand, cutoff):
    """Reject incompatible coordinate frames before constructing upstream KNN edges."""
    from scipy.spatial import cKDTree

    pocket, substrate = (part["pos"][part["element"] > 1] for part in (protein, ligand))
    positions = np.concatenate((pocket, substrate))
    if (min(len(pocket), len(substrate)) < 2 or not np.isfinite(positions).all()
            or len(np.unique(positions, axis=0)) != len(positions)):
        raise ValueError("Missing, nonfinite or collapsed complex heavy-atom coordinates")
    # Upstream connects nearest neighbours even when the coordinate frames are far apart.
    distances, _ = cKDTree(pocket).query(substrate)
    if not np.any(distances <= cutoff):
        raise ValueError("No pocket–ligand heavy-atom pair within the model cutoff")


def _target_loader(config, directory, pairs, digests):
    # _run_fold has bound these imports to the requested EZSpecificity source.
    import torch
    from torch_geometric.loader import DataLoader
    from torch_geometric.transforms import Compose
    from Datasets.data_representer import StructureSequenceData
    from Datasets.Structure.protein_ligand import parse_sdf_file_mol
    from Datasets.Structure.transforms import EdgeConnection, FeaturizeLigandAtom, FeaturizeProteinAtom
    from Datasets.Structure.utils import StructureComplexData, torchify_dict
    from Datasets.utils import preprocess_enzyme_feature, preprocess_reaction_feature

    transform = Compose([
        FeaturizeProteinAtom(), FeaturizeLigandAtom(),
        EdgeConnection(dist_noise=False, cutoff=config.transform.cutoff,
                       num_r_gaussian=config.transform.num_r_gaussian, k=config.transform.k),
    ])
    morgan = GetMorganGenerator(radius=2, fpSize=1024)

    class PreparedPairs:
        def __len__(self):
            return len(pairs)

        def __getitem__(self, index):
            pair = pairs[index]
            sequence, graph = pair["sequence"], pair["smiles"]
            paths = feature_paths(pair)

            def read(key):
                return _read_feature(directory, paths[key], digests)

            ligand = _ligand(read("ligand"), graph)
            count = ligand.GetNumAtoms()
            protein = _pocket(read("pocket"), sequence)
            substrate_atoms = parse_sdf_file_mol(None, mol=ligand)
            _check_pose(protein, substrate_atoms, config.transform.cutoff)
            structure = StructureComplexData.from_protein_ligand_dicts(
                torchify_dict(protein), torchify_dict(substrate_atoms),
                id=index, str_tag="complex",
                mask_use_complex=torch.ones(count + len(protein["pos"])),
                mask_use_ligand=torch.zeros(count + len(protein["pos"])),
            )
            enzyme = _vectors(read("enzyme"), "sequence", sequence,
                              {"embedding": (len(sequence), 1280)})
            substrate = _vectors(read("substrate"), "smiles", graph,
                                 {"grover": (count, 2400), "grover_mean": (4885,)})
            bits = morgan.GetFingerprintAsNumPy(Chem.MolFromSmiles(graph)).astype(np.float32)
            inputs = preprocess_enzyme_feature(enzyme, 1450)
            inputs.update(preprocess_reaction_feature(
                dict(element=structure.ligand_element.numpy(), grover=substrate["grover"]), 280))
            inputs.update(grover_mean=substrate["grover_mean"][None, :], morgan=bits[None, :])
            return StructureSequenceData.from_sequence_structure(
                structure=transform(structure), tag="0", **torchify_dict(inputs))

    return DataLoader(PreparedPairs(), batch_size=config.data.batch_size, shuffle=False,
                      follow_batch=["ligand_index"], num_workers=0)


def score_pairs(ez_root, features, pairs, *, fold=0, batch_size=4):
    """Score each exact pair once, preserving first-seen order. No partial output."""
    unique, names = _inputs(pairs)
    directory = Path(features).resolve(strict=True)
    path = directory / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if (not isinstance(manifest, dict) or manifest.get("schema") != _FORMAT
            or not isinstance(manifest.get("files"), dict)):
        raise ValueError("Expected an indexed EZSpecificity complex feature directory")
    digests = {}
    for name in names:
        expected = manifest["files"].get(name)
        if not isinstance(expected, str) or not re.fullmatch("[0-9a-f]{64}", expected):
            raise ValueError(f"Missing EZSpecificity feature hash: {name}")
        if not (directory / name).is_file():
            raise FileNotFoundError(directory / name)
        digests[name] = expected
    result = _run_fold(ez_root, unique, fold, batch_size,
                       lambda config, _: _target_loader(config, directory, unique, digests))
    return dict(**result, features_sha256=content_digest(digests))
