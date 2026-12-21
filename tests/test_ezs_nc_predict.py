"""Exercise input, isolation and output contracts without requiring a checkpoint."""

import csv

import numpy as np
import pytest

from src.ezs_nc_predict import predict_csv


def test_preserve_original_text_and_never_send_metadata_to_predictor(tmp_path):
    pairs, output = tmp_path / "in.csv", tmp_path / "out.csv"
    pairs.write_text("pair_key,sequence,smiles,label\n001,ma*,OCC,1\nNA,MA,CCO,0\n")
    checkpoint = tmp_path / "model.pt"

    def score(frame, path, device, cache):
        assert path == checkpoint and device == "cpu" and cache is None
        assert frame.to_dict("records") == [{"sequence": "MA", "smiles": "CCO"}] * 2
        return np.array([0.5, 0.5]), 0.5

    predict_csv(pairs, checkpoint, output, predictor=score)
    with output.open() as fp:
        assert list(csv.reader(fp)) == [
            ["pair_key", "sequence", "smiles", "label", "nc_score", "nc_pass"],
            ["001", "ma*", "OCC", "1", "0.5", "True"],
            ["NA", "MA", "CCO", "0", "0.5", "True"],
        ]


def test_match_first_fasta_token_only_and_keep_pair_order(tmp_path):
    pairs, fasta, output = (tmp_path / name for name in ("in.csv", "seq.fa", "out.csv"))
    fasta.write_text(">sp|1|A description\nM\nT*\n>001 another description\nQA\n")
    pairs.write_text("gene,smiles\n001,O\nsp|1|A,CC\n")

    def score(frame, *args):
        assert frame.to_dict("list") == {"sequence": ["QA", "MT"], "smiles": ["O", "CC"]}
        return np.array([0.1, 0.9]), 0.7

    predict_csv(pairs, tmp_path / "model", output, fasta=fasta, predictor=score)
    with output.open() as fp:
        assert [r["nc_pass"] for r in csv.DictReader(fp)] == ["False", "True"]


@pytest.mark.parametrize("text,proteins", [
    ("gene,smiles\nA,C\n", ">A a\nMT\n>A b\nMY\n"),
    ("gene,smiles\nA,C\n", ">\nMT\n>A\nMY\n"),
    ("gene,smiles\nA,C\n", ">sp|A|A\nMT\n"),
    ("gene,sequence,smiles\nA,MK,C\n", ">A\nMT\n"),
    ("sequence,smiles\nMT,C\nMX,*\n", None),
    ("sequence,smiles\nMT,C\n,CO\n", None),
    ("sequence,smiles\nMT,C,extra\n", None),
    ("sequence,smiles,smiles\nMT,C,CO\n", None),
    ("sequence,smiles,nc_score\nMT,C,0.5\n", None),
    ("sequence,smiles\n", None),
])
def test_invalid_input_rejected_before_inference(tmp_path, text, proteins):
    pairs, output = tmp_path / "in.csv", tmp_path / "out.csv"
    pairs.write_text(text)
    fasta = None
    if proteins is not None:
        fasta = tmp_path / "seq.fa"
        fasta.write_text(proteins)
    with pytest.raises(ValueError):
        predict_csv(pairs, tmp_path / "model", output, fasta=fasta,
                    predictor=lambda *_: pytest.fail("predictor must not run"))
    assert not output.exists()


@pytest.mark.parametrize("scores,threshold", [([], 0.5), ([np.nan], 0.8), ([1.01], 0.5), ([0.3], np.nan)])
def test_incomplete_or_invalid_score_blocks_output(tmp_path, scores, threshold):
    pairs, output = tmp_path / "in.csv", tmp_path / "out.csv"
    pairs.write_text("sequence,smiles\nMT,C\n")
    with pytest.raises(ValueError):
        predict_csv(pairs, tmp_path / "model", output, predictor=lambda *_: (scores, threshold))
    assert not output.exists()


def test_concurrent_writer_cannot_be_overwritten(tmp_path):
    pairs, output = tmp_path / "in.csv", tmp_path / "out.csv"
    pairs.write_text("sequence,smiles\nMT,C\n")

    def race(*args):
        output.write_text("another result")
        return np.array([0.9]), 0.5

    with pytest.raises(FileExistsError):
        predict_csv(pairs, tmp_path / "model", output, predictor=race)
    assert output.read_text() == "another result"
