"""Run the bundled DeepProZyme checkpoint with the active AlphaGEM interpreter."""

import hashlib
import io
import os
from pathlib import Path
import pickle
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace


_MODEL = "bb5bdfb38a6eaf9f9a5020c52854c6d67867b1ba36575918670f3d0bb1b488b9"
_VOCAB = "7ea18f4fe3a796c1146f9830d50334a251f368db96bdd0606e78846ca3a30607"


class _LegacyUnpickler(pickle.Unpickler):
    """Recover weights and configuration, not the obsolete Transformers 3 classes."""

    def find_class(self, module, name):
        if module in {"deepec.model", "transformers.modeling_bert"}:
            from torch import nn
            return nn.Module
        if module == "transformers.configuration_bert" and name == "BertConfig":
            return SimpleNamespace
        return super().find_class(module, name)


def _load_model(tools):
    import torch
    from torch import nn
    from transformers import BertConfig, BertModel

    # Unpickle only the exact bytes from the supported release. A state-dict
    # loader alone cannot read this PyTorch 1.7 whole-model archive.
    raw = (tools / "model/model.pth").read_bytes()
    if hashlib.sha256(raw).hexdigest() != _MODEL:
        raise ValueError("Unrecognized DeepProZyme model.pth; check the resource release")
    vocab = (tools / "Rostlab/prot_bert_bfd/vocab.txt").read_bytes()
    if hashlib.sha256(vocab).hexdigest() != _VOCAB:
        raise ValueError("DeepProZyme tokenizer vocabulary mismatch")
    compat = SimpleNamespace(__name__="pickle", Unpickler=_LegacyUnpickler)
    saved = torch.load(io.BytesIO(raw), map_location="cpu", pickle_module=compat, weights_only=False)
    config = BertConfig.from_dict(vars(saved.config))
    config._attn_implementation = "eager"
    bert = BertModel(config)
    state = saved.bert.state_dict()
    positions = state.pop("embeddings.position_ids")
    if not torch.equal(positions, bert.embeddings.position_ids):
        raise ValueError("DeepProZyme position table mismatch")
    bert.load_state_dict(state, strict=True)

    class DeepEC(nn.Module):
        def __init__(self):
            super().__init__()
            self.bert = bert
            self.head = nn.Sequential(saved.conv1, saved.bn1, saved.relu, saved.conv2,
                                      saved.bn2, saved.relu, saved.pool1, nn.Flatten(), saved.classifier)
            self.explainECs = saved.explainECs
            self.thresholds = saved.thresholds

        def forward(self, input_ids, token_type_ids, attention_mask):
            # DeepProZyme called Transformers 3 BertModel(ids, types, mask)
            # positionally. Its second parameter was attention_mask. Preserve
            # both that ordering and the legacy finite -10000 attention bias.
            emb = self.bert.embeddings
            hidden = emb.word_embeddings(input_ids) + emb.position_embeddings(emb.position_ids)
            hidden = emb.LayerNorm(hidden + emb.token_type_embeddings(attention_mask))
            bias = (1.0 - token_type_ids[:, None, None, :].float()) * -10000.0
            hidden = self.bert.encoder(hidden, attention_mask=bias, return_dict=False)[0]
            return self.head(hidden.unsqueeze(1))

    return DeepEC().eval()


def _diamond(tools, tmp):
    subprocess.run([
        "diamond", "blastp", "-d", str(tools / "model/swissprot_enzyme_diamond"),
        "-q", str(tmp / "temp_seq.fa"), "-o", str(tmp / "blast_tmp_result.txt"),
        "--threads", "2", "--id", "50", "--outfmt", "6", "qseqid", "sseqid",
        "evalue", "score", "qlen", "slen", "length", "pident",
    ], check=True)


def _worker(tools, batch_size):
    """Child process with isolated imports, tokenizer path and DIAMOND scratch."""
    import torch
    from torch.utils.data import DataLoader

    sys.path.insert(0, str(tools))
    from deepec.data_loader import DeepECDataset
    from deepec.homology import merge_predictions, read_best_blast_result
    from deepec.process_data import read_EC_actual_Fasta
    from deepec.utils import run_neural_net, save_dl_result

    torch.set_num_threads(2)
    model = _load_model(tools)
    seqs, ids = read_EC_actual_Fasta("input.fasta")
    if not seqs or len(set(ids)) != len(ids) or not all(seqs):
        raise ValueError("Missing or duplicate DeepEC FASTA input")
    dataset = DeepECDataset(data_X=seqs, data_Y=None, explainECs=model.explainECs, pred=True)
    loader = DataLoader(dataset, batch_size=batch_size, shuffle=False)
    predictions, scores = run_neural_net(model, loader, model.thresholds, device="cpu")
    if not torch.isfinite(scores).all():
        raise ValueError("DeepEC produced a non-finite score")
    tmp = Path("results/tmp")
    tmp.mkdir(parents=True)
    failed = save_dl_result(predictions, scores, ids, model.explainECs, str(tmp))
    dl = tmp / "DL_prediction_result.txt"
    if not failed:
        shutil.copyfile(dl, "results/DeepECv2_result.txt")
        return
    sequences = dict(zip(ids, seqs))
    with (tmp / "temp_seq.fa").open("x") as fasta:
        for gene in failed:
            fasta.write(f">{gene}\n{sequences[gene]}\n")
    _diamond(tools, tmp)
    hits = read_best_blast_result(tmp / "blast_tmp_result.txt")
    blast = tmp / "blast_result.txt"
    with blast.open("x") as handle:
        handle.write("sequence_ID\tprediction\n")
        for gene, (prediction, _) in hits.items():
            handle.write(f"{gene}\t{prediction}\n")
    merge_predictions(dl, blast, "results")


def _publish(results, destination):
    """Replace only the tool's outputs on a legacy rerun. Publish final calls last."""
    if not (results / "DeepECv2_result.txt").is_file():
        raise RuntimeError("DeepEC did not publish its result")
    if not destination.exists():
        results.rename(destination)
        return
    tmp = destination / "tmp"
    if destination.is_symlink() or tmp.is_symlink():
        raise ValueError("DeepEC result paths must not be symlinks")
    tmp.mkdir(exist_ok=True)
    for name in ("DL_prediction_result.txt", "temp_seq.fa", "blast_tmp_result.txt", "blast_result.txt"):
        new = results / "tmp" / name
        if new.is_file():
            new.replace(tmp / name)
        else:
            (tmp / name).unlink(missing_ok=True)
    (results / "DeepECv2_result.txt").replace(destination / "DeepECv2_result.txt")


def run_deepec(fasta, destination, tools, *, batch_size=4, log=None):
    """Publish only a completed run. The legacy workflow may repeat the same name."""
    destination = Path(destination).absolute()
    tools = Path(tools).resolve(strict=True)
    destination.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=destination.parent) as temp:
        sandbox = Path(temp)
        (sandbox / "input.fasta").symlink_to(Path(fasta).resolve(strict=True))
        (sandbox / "Rostlab").symlink_to(tools / "Rostlab")
        logfile = Path(log) if log else sandbox / "deepec.log"
        with logfile.open("w") as out:
            proc = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()),
                                   str(tools), str(batch_size)], cwd=sandbox,
                                  env=dict(os.environ, HF_HUB_OFFLINE="1", TOKENIZERS_PARALLELISM="false"),
                                  stdout=out, stderr=subprocess.STDOUT)
        if proc.returncode:
            tail = logfile.read_text(errors="replace")[-1500:]
            raise RuntimeError(f"DeepEC failed with exit {proc.returncode}: {tail}")
        _publish(sandbox / "results", destination)


if __name__ == "__main__":
    _worker(Path(sys.argv[1]), int(sys.argv[2]))
