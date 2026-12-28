"""Offline audit checks on synthetic, non-biological binary panels."""
import pytest

from src.ezs_binary_audit import audit, binary_summary, validation_cutoff


def test_keep_cutoff_locked_and_report_all_negative_panel(tmp_path):
    records = tmp_path / "panels.csv"
    records.write_text(
        "fold,split,pair_id,label,label_source,score\n"
        "0,val,a,1,assay,0.7\n0,val,b,0,assay,0.4\n"
        "0,test,c,0,assay,0.7\n0,test,d,0,assay,0.5\n"
    )
    result = audit(records)["0"]
    assert result["cutoff"] == 0.7
    assert result["test"]["fp"] == 1
    assert result["test"]["specificity"] == 0.5
    assert result["test"]["recall"] is None
    assert result["test"]["mcc"] is None


@pytest.mark.parametrize("line", [
    "test,a,0,assay,0.2", "test,c,,assay,0.2", "test,c,0,missing,0.2",
    "test,c,0,published_binary,0.2", "test,c,0,assay,nan"
])
def test_unobserved_or_leaked_rows_fail_closed(tmp_path, line):
    records = tmp_path / "panels.csv"
    records.write_text(
        "fold,split,pair_id,label,label_source,score\n"
        "0,val,a,1,assay,0.7\n0,val,b,0,assay,0.4\n0," + line + "\n"
    )
    with pytest.raises(ValueError):
        audit(records)


def test_tied_scores_cannot_be_split_to_improve_validation():
    assert validation_cutoff([1, 1, 0, 0], [2, 1, 1, 1]) == 2
    with pytest.raises(ValueError, match="Both classes"):
        validation_cutoff([0, 0], [1, 2])
    result = binary_summary([1, 1, 0, 0], [0.1, 0.1, 0.9, 0.9], 0.5)
    assert result["mcc"] == -1


def test_no_silent_overwrite_of_assay_labels(tmp_path):
    records = tmp_path / "panels.csv"
    records.write_text("fold,split,pair_id,label,label_source,score,label\n"
                       "0,val,a,1,assay,0.7,0\n")
    with pytest.raises(ValueError, match="Repeated columns"):
        audit(records)
