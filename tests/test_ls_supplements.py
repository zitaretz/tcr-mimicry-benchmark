from pathlib import Path

from openpyxl import Workbook

from tcrmimicry.ls_supplements import (
    build_epitopes,
    build_tcr_overlap_evidence,
    build_validated_tcrs,
    normalize_epitope_id,
    normalize_supplement_tables,
)


def test_normalize_epitope_id_preserves_numbered_frameshift_suffixes() -> None:
    assert normalize_epitope_id("RNF43_3") == "RNF43-3"
    assert normalize_epitope_id("TGFBR2") == "TGFBR2-4"
    assert normalize_epitope_id("CMV pp65") == "CMV-pp65"
    assert normalize_epitope_id("BMPR2") == "BMPR2"


def test_build_epitopes_reads_neoantigens_and_controls(tmp_path: Path) -> None:
    raw_dir = _write_toy_workbooks(tmp_path)

    epitopes = build_epitopes(raw_dir)

    assert epitopes["epitope_id"].tolist() == ["RNF43-3", "EBV-BMLF-1"]
    assert epitopes["hla"].tolist() == ["HLA-A*02:01", "HLA-A*02:01"]


def test_build_validated_tcrs_normalizes_jurkat_rows(tmp_path: Path) -> None:
    raw_dir = _write_toy_workbooks(tmp_path)
    validated = build_validated_tcrs(raw_dir, build_epitopes(raw_dir))

    assert validated.loc[0, "selected_tcr"] == "RNF43-3 C1"
    assert validated.loc[0, "epitope_id"] == "RNF43-3"
    assert validated.loc[0, "clone_label"] == "C1"
    assert validated.loc[0, "cdr3b"] == "CASSLTSGTEAFF"
    assert bool(validated.loc[0, "is_public"]) is True


def test_build_tcr_overlap_evidence_adds_overlap_source(tmp_path: Path) -> None:
    raw_dir = _write_toy_workbooks(tmp_path)

    overlaps = build_tcr_overlap_evidence(raw_dir)

    assert overlaps["overlap_source"].tolist() == ["adca", "premalignant_ta", "mmrd_crc"]
    assert overlaps["overlap_count"].tolist() == [1, 2, 3]


def test_normalize_supplement_tables_builds_canonical_manifest(tmp_path: Path) -> None:
    raw_dir = _write_toy_workbooks(tmp_path)

    tables = normalize_supplement_tables(raw_dir)

    assert set(tables) == {
        "epitopes",
        "tcr_clonotypes",
        "tcr_overlap_evidence",
        "validated_tcrs",
        "ls_manifest",
    }
    assert tables["ls_manifest"].loc[0, "clone_id"] == "duzagac_2026:RNF43-3_C1"
    assert tables["ls_manifest"].loc[0, "hla"] == "HLA-A*02:01"


def _write_toy_workbooks(raw_dir: Path) -> Path:
    _write_mmc3(raw_dir / "mmc3.xlsx")
    _write_mmc6(raw_dir / "mmc6.xlsx")
    _write_mmc7(raw_dir / "mmc7.xlsx")
    _write_mmc8(raw_dir / "mmc8.xlsx")
    return raw_dir


def _write_mmc3(path: Path) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Table S2A"
    sheet.append(["Table S2A"])
    sheet.append([])
    sheet.append(
        [
            "Gene Name",
            "Peptide Length",
            "Mutant Epitope Sequence",
            "HLA Allele with highest affinity",
            "Median Binding Affinity (nM)",
            "Binding Stability (hours)",
        ]
    )
    sheet.append(["RNF43_3", 9, "TQLARFFPI", "HLA-A*02:01", 71.841, 1.6621])

    sheet = workbook.create_sheet("Table S2B")
    sheet.append(["Table S2B"])
    sheet.append([])
    sheet.append(["Gene Name", "Peptide Length", "Mutant Epitope Sequence", "HLA Allele "])
    sheet.append(["EBV_BMLF_1", 9, "GLCTLVAML", "A0201"])
    workbook.save(path)


def _append_tcr_header(sheet) -> None:
    sheet.append(
        [
            "Clonotype_ID",
            "NeoAg_Specificity",
            "Sample_ID",
            "v_gene.TRB",
            "v_gene.TRA",
            "j_gene.TRB",
            "j_gene.TRA",
            "cdr3.TRB",
            "cdr3.TRA",
            "Tumor (ADCA)",
            "Survivor (blood)",
            "Previvor (blood)",
            "Pre-malignant tissue (TA)",
            "Present In Survivors",
            "Present In Previvors",
            "Public",
            "Cancer (MMRd CRC-Associated)",
            "Dual-Reactive",
            "Frequency",
            "Proportion",
        ]
    )


def _append_tcr_row(sheet, overlap_count: int = 1) -> None:
    sheet.append(
        [
            "S2_RNF43_3_clonotype10",
            "RNF43_3",
            "S2",
            "TRBV7-2",
            "TRAV13-1",
            "TRBJ1-1",
            "TRAJ41",
            " cassltsgteaff ",
            "CAASGGVNSNSGYALNF",
            overlap_count,
            5,
            1,
            2,
            True,
            True,
            True,
            3,
            0,
            10,
            0.01,
        ]
    )


def _write_mmc6(path: Path) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Table S5"
    sheet.append(["Table S5"])
    sheet.append([])
    _append_tcr_header(sheet)
    _append_tcr_row(sheet)
    workbook.save(path)


def _write_mmc7(path: Path) -> None:
    workbook = Workbook()
    for index, (sheet_name, overlap_count) in enumerate(
        (("Table S6A", 1), ("Table S6B", 2), ("Table S6C", 3))
    ):
        sheet = workbook.active if index == 0 else workbook.create_sheet(sheet_name)
        sheet.title = sheet_name
        sheet.append([sheet_name])
        _append_tcr_header(sheet)
        _append_tcr_row(sheet, overlap_count=overlap_count)
    workbook.save(path)


def _write_mmc8(path: Path) -> None:
    workbook = Workbook()
    sheet = workbook.active
    sheet.title = "Table S7"
    sheet.append(["Table S7"])
    sheet.append([])
    sheet.append(
        [
            "Selected_TCR",
            "V\u03b2_Gene",
            "V\u03b1_Gene",
            "J\u03b2_Gene",
            "J\u03b1_Gene",
            "CDR3\u03b2_AA",
            "CDR3\u03b1_AA",
            "Survivor (Blood)",
            "Previvor (Blood)",
            "Tumor (ADCA)",
            "Premalignant Tissue (TA)",
            "Cancer (MMRd CRC- Associated)",
            "Dual Reactive",
            "Public",
            "Expansion_Category",
        ]
    )
    sheet.append(
        [
            "RNF43-3 C1",
            "TRBV7-2",
            "TRAV13-1",
            "TRBJ1-1",
            "TRAJ41",
            "CASSLTSGTEAFF",
            "CAASGGVNSNSGYALNF",
            5,
            1,
            1,
            0,
            "No",
            "No",
            "Yes",
            "Medium",
        ]
    )
    workbook.save(path)
