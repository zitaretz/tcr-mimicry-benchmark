import pandas as pd
import pytest
from openpyxl import Workbook

from scripts.fetch_ls_supplements import download_file, pmc_s3_url
from tcrmimicry.supplements import inspect_workbooks


def test_pmc_s3_url_builds_current_pmc_open_data_paths() -> None:
    assert (
        pmc_s3_url("PMC13710556.1", "mmc8.xlsx")
        == "https://pmc-oa-opendata.s3.amazonaws.com/PMC13710556.1/mmc8.xlsx"
    )


def test_download_file_uses_workbook_fallback(monkeypatch, tmp_path) -> None:
    class FakeResponse:
        def __init__(self, content: bytes) -> None:
            self.content = content

        def raise_for_status(self) -> None:
            return None

    urls = []

    def fake_get(url, headers, timeout):
        urls.append(url)
        if "blocked" in url:
            return FakeResponse(b"<html>not excel</html>")
        return FakeResponse(b"PK\x03\x04 fake workbook")

    monkeypatch.setattr("scripts.fetch_ls_supplements.requests.get", fake_get)

    path = tmp_path / "mmc2.xlsx"
    download_file(
        "https://blocked.example/mmc2.xlsx",
        path,
        fallback_urls=["https://pmc-oa-opendata.example/mmc2.xlsx"],
    )

    assert path.read_bytes().startswith(b"PK")
    assert urls == [
        "https://blocked.example/mmc2.xlsx",
        "https://pmc-oa-opendata.example/mmc2.xlsx",
    ]


def test_download_file_rejects_non_workbook_responses(monkeypatch, tmp_path) -> None:
    class FakeResponse:
        content = b"<html>not excel</html>"

        def raise_for_status(self) -> None:
            return None

    monkeypatch.setattr(
        "scripts.fetch_ls_supplements.requests.get",
        lambda url, headers, timeout: FakeResponse(),
    )

    with pytest.raises(ValueError, match="None of"):
        download_file("https://example.org/mmc2.xlsx", tmp_path / "mmc2.xlsx")


def test_inspect_workbooks_reports_files_and_sheets(tmp_path) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Table S7"
    sheet.append(["Clone", "CDR3b"])
    sheet.append(["RNF43-3 C1", "CASS"])
    workbook.create_sheet("empty")
    wide_sheet = workbook.create_sheet("wide")
    wide_sheet["A1"] = "Only header"
    wide_sheet["C2"] = "far value"
    workbook.save(tmp_path / "toy.xlsx")

    manifest = pd.DataFrame(
        [
            {
                "supplement_id": "mmc8",
                "table_id": "S7",
                "filename": "toy.xlsx",
                "title": "Validated TCRs",
                "url": "https://example.org/toy.xlsx",
                "priority": True,
                "notes": "test",
            }
        ]
    )

    files, sheets = inspect_workbooks(manifest, tmp_path)

    assert files.loc[0, "sheet_count"] == 3
    assert files.loc[0, "size_bytes"] > 0

    table_s7 = sheets.loc[sheets["sheet_name"] == "Table S7"].iloc[0]
    assert table_s7["nonempty_rows"] == 2
    assert table_s7["nonempty_columns"] == 2
    assert table_s7["header_json"] == '["Clone", "CDR3b"]'

    wide = sheets.loc[sheets["sheet_name"] == "wide"].iloc[0]
    assert wide["nonempty_columns"] == 2
    assert wide["header_json"] == '["Only header"]'
