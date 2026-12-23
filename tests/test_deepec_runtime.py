"""Runtime boundary tests, including optional parity with an archived FASTA run."""
import csv
import os
from pathlib import Path
import shutil

import pytest

from src import deepec_runtime
from src.ec_fasta import _deepec
from src.use_deepectransformer import use_deepectransformer


def test_unverified_model_rejected_before_deserialization(tmp_path):
    (tmp_path / "model").mkdir()
    (tmp_path / "model/model.pth").write_bytes(b"unknown")
    with pytest.raises(ValueError, match="Unrecognized DeepProZyme"):
        deepec_runtime._load_model(tmp_path)


def test_repeat_does_not_inherit_stale_search_results(tmp_path):
    output = tmp_path / "out"
    (output / "tmp").mkdir(parents=True)
    (output / "notes").write_text("retain")
    (output / "tmp/blast_result.txt").write_text("old")
    (output / "DeepECv2_result.txt").write_text("published")
    source = tmp_path / "new"
    (source / "tmp").mkdir(parents=True)
    with pytest.raises(RuntimeError, match="did not publish"):
        deepec_runtime._publish(source, output)
    assert (output / "DeepECv2_result.txt").read_text() == "published"
    (source / "tmp/DL_prediction_result.txt").write_text("all called")
    (source / "DeepECv2_result.txt").write_text("new")
    deepec_runtime._publish(source, output)
    assert not (output / "tmp/blast_result.txt").exists()
    assert (output / "notes").read_text() == "retain"
    assert (output / "DeepECv2_result.txt").read_text() == "new"


def _calls(path):
    calls = {}
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            calls.setdefault(row["sequence_ID"], []).extend(row["prediction"].split(";"))
    return calls


@pytest.mark.parametrize("legacy", [True, False])
def test_archived_deepec_calls(tmp_path, monkeypatch, legacy):
    """Set ALPHAGEM_DEEPEC_PARITY to a fixture directory as described in docs."""
    fixture = os.getenv("ALPHAGEM_DEEPEC_PARITY")
    if not fixture:
        pytest.skip("requires a real DeepProZyme resource bundle and reference run")
    fixture = Path(fixture).resolve(strict=True)
    root = Path(os.environ["ALPHAGEM_RESOURCE_ROOT"]).resolve(strict=True)
    work = tmp_path / "working/test"
    work.mkdir(parents=True)
    monkeypatch.setenv("CONDA_EXE", "/disabled")
    if legacy:
        (tmp_path / "tools").symlink_to(root / "tools")
        shutil.copyfile(fixture / "input.fasta", work / "test_homoleft.fasta")
        monkeypatch.chdir(tmp_path)
        use_deepectransformer("test")
    else:
        shutil.copyfile(fixture / "input.fasta", work / "test.fasta")
        _deepec(work, tmp_path / "sandbox", root)
    result = work / "test_deepec_result/DeepECv2_result.txt"
    expected = _calls(fixture / "DeepECv2_result.txt")
    assert expected and _calls(result) == expected
