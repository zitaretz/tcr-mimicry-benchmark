"""Supplement workbook inventory helpers."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook


def _stringify(value: object) -> str:
    return "" if value is None else str(value).strip()


def _trim_trailing_empty(values: list[str]) -> list[str]:
    while values and not values[-1]:
        values.pop()

    return values


def _first_nonempty_row(values: tuple[tuple[object, ...], ...]) -> tuple[int, list[str]]:
    for index, row in enumerate(values, start=1):
        cells = [_stringify(value) for value in row]
        if any(cells):
            return index, _trim_trailing_empty(cells)

    return 0, []


def _nonempty_row_count(values: tuple[tuple[object, ...], ...]) -> int:
    return sum(any(_stringify(value) for value in row) for row in values)


def _nonempty_column_count(values: tuple[tuple[object, ...], ...]) -> int:
    if not values:
        return 0

    return sum(
        any(_stringify(row[column_index]) for row in values)
        for column_index in range(max(len(row) for row in values))
    )


def inspect_workbooks(manifest: pd.DataFrame, raw_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Inspect supplement XLSX files and return file-level and sheet-level tables."""
    file_rows = []
    sheet_rows = []

    for row in manifest.itertuples(index=False):
        path = raw_dir / row.filename
        workbook = load_workbook(path, read_only=True, data_only=True)

        size_bytes = path.stat().st_size
        file_rows.append(
            {
                "supplement_id": row.supplement_id,
                "table_id": row.table_id,
                "filename": row.filename,
                "title": row.title,
                "url": row.url,
                "priority": row.priority,
                "notes": row.notes,
                "local_path": str(path),
                "size_bytes": size_bytes,
                "sheet_count": len(workbook.sheetnames),
            }
        )

        for sheet_name in workbook.sheetnames:
            sheet = workbook[sheet_name]
            values = tuple(sheet.iter_rows(values_only=True))
            header_row, header = _first_nonempty_row(values)

            sheet_rows.append(
                {
                    "supplement_id": row.supplement_id,
                    "table_id": row.table_id,
                    "filename": row.filename,
                    "sheet_name": sheet_name,
                    "max_row": sheet.max_row,
                    "max_column": sheet.max_column,
                    "nonempty_rows": _nonempty_row_count(values),
                    "nonempty_columns": _nonempty_column_count(values),
                    "header_row": header_row,
                    "header_json": json.dumps(header),
                }
            )

        workbook.close()

    return pd.DataFrame(file_rows), pd.DataFrame(sheet_rows)


def write_supplement_inventory(
    files: pd.DataFrame,
    sheets: pd.DataFrame,
    out_dir: Path,
    prefix: str = "supplement",
) -> None:
    """Write supplement inventory tables to TSV files."""
    out_dir.mkdir(parents=True, exist_ok=True)

    files.to_csv(out_dir / f"{prefix}_files.tsv", sep="\t", index=False)
    sheets.to_csv(out_dir / f"{prefix}_sheets.tsv", sep="\t", index=False)

