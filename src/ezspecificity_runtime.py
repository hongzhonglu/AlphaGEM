"""Run a pinned EZSpecificity fold on validated, ordered inputs.

Only the public benchmark entry point deserializes the verified example LMDB.
The target entry point in ezspecificity_batch uses a separate label-free loader.
"""

import csv
from contextlib import redirect_stdout
from pathlib import Path
import sys

from .agd_ez_index import canonical_smiles
from .ec_specificity import content_digest
from .plmsearch_pipeline import file_sha256


_TEST = "random_split/testing_datas_0.csv"
_CSV = {
    "enzymes.csv": "ed5f9ebda460872b346bafc48298b2e0bfdad6f8decae400094883176a181a89",
    "substrates.csv": "ebe3b5b5dbeab352634aa35b03e255f2a5ef4c41774496ee855aa8040f464d86",
    "datas.csv": "c5e3bd8077bcd644c2bbf8c5e4e36b3eeb2ca7797d4bbe024d22987dc5b9474a",
    _TEST: "e73ad596525ad8e2cb1e14fce4e424462b89f714fe89190dd0153d305103af97",
}
_FIELDS = ("enzyme", "reaction", "structure_index", "label")
_EXAMPLE = {
    "enzyme_features.lmdb": "5cc7cd4191e7fdb761abf2b7b41e9e6b6a11705967e4daf4bd82ff7c703ef0fb",
    "reaction_features.lmdb": "f30876a183a39d8c2b20861c2c00d41af7d075cd6b12de1176c4013365bd3948",
    "grover_fingerprint.lmdb": "d640e3a3b4dc48c3e9afd1a15e72c2467a9965d75d3add66ad05a0f7cab602b1",
    "morgan_fingerprint.npy": "b8eb8a7ea031ac2719ddd81ec8dbbf79d78b02850aec407d496db794e1ded891",
    "structure/structure_features.lmdb": "46bde35845f2a3df57aabbbee8de7b63ddd3d12408a087095eecc26644a1adf1",
}
_CHECKPOINTS = (
    "58fa7296882a6e32d571aad6c0549c2651edc279b36f68a8b3a87e9ac3d57937",
    "8579d9d716d5a6684d65596e719cd5a9439bc624c39cf104978803081beacd9c",
    "ce57e8d50888507bb675d5e496e4960552927ce9423d7c5535da4cd46aea2ba6",
    "041041d7187e5f036ec75d9b2844944d69432e7a08408bd57a582cc3fecca787",
)
_CONFIGS = (
    "975f65e0c53a0bad37ec578a865558ae55b210a815eeba25995564d97dd77e15",
    "4d08118a6693d4a5b3e026959e5f698d958c19a63e5716b17268d077c67b2686",
    "4796ae815dc35b5c23ef0aa315985fe35dc8f117ab0ad9657f1cf09158e3f334",
    "b4db6b0aa5160782c4165827ce5cac4cc9be59dce2f2aa36a6223228d7d795d5",
)


def _read(directory, name):
    path = directory / name
    if file_sha256(path) != _CSV[name]:
        raise ValueError(f"Unverified feature metadata: {path}")
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _features(directory, *, split):
    enzymes = _read(directory, "enzymes.csv")
    graphs = [canonical_smiles(row["substrates"]) for row in _read(directory, "substrates.csv")]
    for raw in _read(directory, split):
        row = {key: int(raw[key]) for key in ("enzyme", "reaction", "structure_index", "label")}
        enzyme = enzymes[row["enzyme"]]
        graph = graphs[row["reaction"]]
        if not graph:
            continue
        sequence = enzyme["sequences"]
        key = content_digest(dict(sequence=sequence, smiles=graph))
        # Multiple conformers/records can represent the same chemical pair.
        row.update(pair_id=f"{key}:{row['structure_index']}", pair_key=key)
        yield sequence, graph, enzyme["ecnumbers"], row


def _validate_rows(rows, directory):
    if not rows:
        raise ValueError("No EZSpecificity example pairs supplied")
    records = {tuple(r[k] for k in _FIELDS): r
               for _, _, _, r in _features(directory, split="datas.csv")}
    seen = set()
    for row in rows:
        pair = row.get("pair_id")
        if not isinstance(pair, str) or not pair.strip() or pair in seen:
            raise ValueError("Expected unique, nonempty pair IDs")
        seen.add(pair)
        if any(type(row.get(k)) is not int for k in _FIELDS):
            raise ValueError(f"Invalid feature tuple: {pair}")
        expected = records.get(tuple(row[k] for k in _FIELDS))
        if (expected is None or pair != expected["pair_id"]
                or row.get("pair_key") != expected["pair_key"]):
            raise ValueError(f"Not a registered public example: {pair}")
    for name, expected in _EXAMPLE.items():
        if file_sha256(directory / name) != expected:
            raise ValueError(f"EZSpecificity example mismatch: {name}")


def _load_runtime(source):
    # The upstream modules use absolute imports and append developer paths.
    old_path = sys.path.copy()
    try:
        sys.path.insert(0, str(source))
        from Datasets.brenda import Singledataset
        from Models.ss import SS

        for cls in (SS, Singledataset):
            if not Path(sys.modules[cls.__module__].__file__).resolve().is_relative_to(source):
                raise ImportError(f"EZSpecificity loaded from another root: {cls.__module__}")
        return SS, Singledataset
    finally:
        sys.path[:] = old_path


def _loader(config, directory, rows, dataset_cls):
    import pandas as pd

    data = config.data
    data.train_data_path = data.val_data_path = data.test_data_path = str(directory / "datas.csv")
    data.enzyme_lmdb_path = str(directory / "enzyme_features.lmdb")
    data.reaction_lmdb_path = str(directory / "reaction_features.lmdb")
    data.grover_path = str(directory / "grover_fingerprint.lmdb")
    data.morgan_path = str(directory / "morgan_fingerprint.npy")
    data.structure_processed_path = str(directory / "structure/structure_features.lmdb")
    data.sequence_processed_path = []  # No ligand-only fallback.
    data.high_quality_id_path = [None]  # No external subset for the example.
    dm = dataset_cls(config)
    dm.test_df = pd.DataFrame(rows, columns=_FIELDS).assign(dataset_id=0, tag=0)
    transform = dm.val_transform

    def check_pair(item):
        # The upstream transform removes protein_filename.
        row = rows[item.id]
        if (item.str_tag != "complex" or item.protein_filename != row["enzyme"]
                or item.ligand_filename != row["reaction"] or item.y.item() != row["label"]
                or not item.protein_pos.numel() or not item.ligand_pos.numel()
                or not item.protein_pos.isfinite().all() or not item.ligand_pos.isfinite().all()):
            raise ValueError(f"Incorrect EZSpecificity complex: {row['pair_id']}")
        return transform(item)

    dm.val_transform = check_pair
    with redirect_stdout(sys.stderr):
        loader = dm.test_dataloader()
    if loader.dataset.valid_idx != list(range(len(rows))):
        raise ValueError("EZSpecificity dropped or reordered requested examples")
    return loader


def _score(model, loader, rows):
    import torch

    scores = []
    for batch in loader:
        start, count = len(scores), batch.num_graphs
        if (batch.id.tolist() != list(range(start, start + count))
                or batch.str_tag != ["complex"] * count):
            raise ValueError("EZSpecificity did not preserve complex order")
        shapes = {"embedding": (count * 1450, 1280), "grover": (count * 280, 2400),
                  "grover_mean": (count, 4885), "morgan": (count, 1024)}
        for name, shape in shapes.items():
            value = getattr(batch, name)
            if value.shape != shape or not torch.isfinite(value).all():
                raise ValueError(f"Invalid EZSpecificity feature: {name}")
        logits, _ = model(batch)
        if logits.shape != (count, 1) or not torch.isfinite(logits).all():
            raise ValueError("Invalid EZSpecificity predictions")
        for idx, (logit, prob) in enumerate(zip(logits[:, 0], logits[:, 0].sigmoid()), start):
            scores.append(dict(pair_id=rows[idx]["pair_id"], logit=logit.item(), probability=prob.item()))
    if len(scores) != len(rows):
        raise ValueError("Incomplete EZSpecificity predictions")
    return scores


def predict(ez_root, data_dir, rows, *, fold=0, batch_size=4):
    """Score verified benchmark rows only, never arbitrary LMDB files."""
    directory = Path(data_dir).resolve(strict=True)
    _validate_rows(rows, directory)
    return _run_fold(ez_root, rows, fold, batch_size,
                     lambda config, cls: _loader(config, directory, rows, cls))


def _run_fold(ez_root, rows, fold, batch_size, make_loader):
    """Return CPU logits and uncalibrated sigmoid scores in input order."""
    if type(fold) is not int or fold not in range(4) or type(batch_size) is not int or batch_size < 1:
        raise ValueError("Expected general fold 0–3 and a positive batch size")
    root = Path(ez_root).resolve(strict=True)
    tag = f"complete-full-random-all-{fold}-complex"
    run = root / "saved_model" / tag / "run_0"
    config_path, checkpoint = run / f"{tag}.yml", run / "models/best-checkpoint.ckpt"
    digest, config_digest = file_sha256(checkpoint), file_sha256(config_path)
    if digest != _CHECKPOINTS[fold] or config_digest != _CONFIGS[fold]:
        raise ValueError("Unexpected general EZSpecificity checkpoint or configuration")

    import torch
    import yaml
    from easydict import EasyDict

    config = EasyDict(yaml.safe_load(config_path.read_text(encoding="utf-8")))
    if (config.data.tag != tag or config.model.name != "structure_sequence"
            or config.data.representer != "structure_sequence" or config.data.full_data
            or not config.model.use_gnn or config.model.graph.mode != "complex"):
        raise ValueError("Expected general EZSpecificity structure_sequence complex mode")
    config.num_cpus = 0
    config.device = torch.device("cpu")
    config.data.batch_size = batch_size
    model_cls, dataset_cls = _load_runtime(root / "src")
    with torch.random.fork_rng(devices=[]), torch.inference_mode():
        model = model_cls(config).cpu().eval()
        state = torch.load(checkpoint, map_location="cpu", weights_only=True)
        model.load_state_dict(state["state_dict"], strict=True)
        loader = make_loader(config, dataset_cls)
        scores = _score(model, loader, rows)
    return dict(checkpoint_sha256=digest, config_sha256=config_digest,
                fold=fold, scores=scores)
