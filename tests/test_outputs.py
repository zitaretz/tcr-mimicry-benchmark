from pathlib import Path

import pandas as pd
import pytest

from tcrmimicry.outputs import PNG_SIGNATURE, RebuiltOutput, check_rebuilt_outputs


def test_check_rebuilt_outputs_accepts_nonempty_tables_and_pngs(tmp_path: Path) -> None:
    (tmp_path / "table.tsv").write_text("value\n1\n")
    (tmp_path / "figure.png").write_bytes(PNG_SIGNATURE + b"x" * 100)
    (tmp_path / "report.md").write_text("# Report\n")

    summary = check_rebuilt_outputs(
        tmp_path,
        outputs=(
            RebuiltOutput("table", Path("table.tsv"), "tsv"),
            RebuiltOutput("figure", Path("figure.png"), "png", min_bytes=100),
            RebuiltOutput("report", Path("report.md"), "text"),
        ),
    )

    assert summary["key"].tolist() == ["table", "figure", "report"]
    assert summary.loc[0, "rows"] == 1
    assert pd.isna(summary.loc[1, "rows"])
    assert pd.isna(summary.loc[2, "rows"])
    assert summary["bytes"].min() > 0


def test_check_rebuilt_outputs_reports_missing_outputs(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="missing missing.tsv"):
        check_rebuilt_outputs(
            tmp_path,
            outputs=(RebuiltOutput("missing", Path("missing.tsv"), "tsv"),),
        )


def test_check_rebuilt_outputs_reports_empty_tables(tmp_path: Path) -> None:
    (tmp_path / "empty.tsv").write_text("value\n")

    with pytest.raises(ValueError, match="expected at least 1 rows"):
        check_rebuilt_outputs(
            tmp_path,
            outputs=(RebuiltOutput("empty", Path("empty.tsv"), "tsv"),),
        )


def test_check_rebuilt_outputs_reports_invalid_pngs(tmp_path: Path) -> None:
    (tmp_path / "figure.png").write_text("not really a png")

    with pytest.raises(ValueError, match="not a PNG file"):
        check_rebuilt_outputs(
            tmp_path,
            outputs=(RebuiltOutput("figure", Path("figure.png"), "png"),),
        )
