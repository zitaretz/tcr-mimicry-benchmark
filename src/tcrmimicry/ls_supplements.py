"""Normalize Lynch syndrome neoantigen supplement workbooks."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

from tcrmimicry.hla import normalize_hla
from tcrmimicry.io import read_table
from tcrmimicry.schema import CANONICAL_TCR_COLUMNS
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

HEADER_MARKERS = {
    "Table S2A": ("Gene Name", "Mutant Epitope Sequence"),
    "Table S2B": ("Gene Name", "Mutant Epitope Sequence"),
    "Table S5": ("Clonotype_ID", "NeoAg_Specificity"),
    "Table S6A": ("Clonotype_ID", "cdr3.TRB"),
    "Table S6B": ("Clonotype_ID", "cdr3.TRB"),
    "Table S6C": ("Clonotype_ID", "cdr3.TRB"),
    "Table S7": ("Selected_TCR", "CDR3\u03b2_AA"),
}

TCR_COLUMN_ALIASES = {
    "cancer_mmrd_crc_associated": "mmrd_crc_overlap_count",
    "cdr3_tra": "cdr3a",
    "cdr3_trb": "cdr3b",
    "cdr3a_aa": "cdr3a",
    "cdr3b_aa": "cdr3b",
    "clonotype_id": "clonotype_id",
    "dual_reactive": "dual_reactive_count",
    "expansion_category": "expansion_category",
    "frequency": "frequency",
    "ja_gene": "traj",
    "jb_gene": "trbj",
    "j_gene_tra": "traj",
    "j_gene_trb": "trbj",
    "neoag_specificity": "raw_neoag_specificity",
    "pre_malignant_tissue_ta": "premalignant_ta_count",
    "premalignant_tissue_ta": "premalignant_ta_count",
    "present_in_previvors": "present_in_previvors",
    "present_in_survivors": "present_in_survivors",
    "previvor_blood": "previvor_blood_count",
    "proportion": "proportion",
    "public": "is_public",
    "sample_id": "sample_id",
    "selected_tcr": "selected_tcr",
    "survivor_blood": "survivor_blood_count",
    "tumor_adca": "tumor_adca_count",
    "va_gene": "trav",
    "vb_gene": "trbv",
    "v_gene_tra": "trav",
    "v_gene_trb": "trbv",
}

TCR_COLUMNS = (
    "source_workbook",
    "source_sheet",
    "clonotype_id",
    "selected_tcr",
    "raw_neoag_specificity",
    "epitope_id",
    "sample_id",
    "trav",
    "traj",
    "cdr3a",
    "trbv",
    "trbj",
    "cdr3b",
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_overlap_count",
    "present_in_survivors",
    "present_in_previvors",
    "is_public",
    "is_dual_reactive",
    "dual_reactive_count",
    "frequency",
    "proportion",
    "expansion_category",
)

OVERLAP_COLUMNS = TCR_COLUMNS + ("overlap_source", "overlap_count")

VALIDATED_COLUMNS = (
    "source_workbook",
    "source_sheet",
    "selected_tcr",
    "clone_label",
    "epitope_id",
    "source_gene",
    "hla",
    "trav",
    "traj",
    "cdr3a",
    "trbv",
    "trbj",
    "cdr3b",
    "survivor_blood_count",
    "previvor_blood_count",
    "tumor_adca_count",
    "premalignant_ta_count",
    "mmrd_crc_associated",
    "is_public",
    "is_dual_reactive",
    "expansion_category",
)

EPITOPE_COLUMNS = (
    "source_workbook",
    "source_sheet",
    "peptide_type",
    "epitope_id",
    "source_gene",
    "peptide",
    "peptide_length",
    "hla",
    "median_binding_affinity_nm",
    "binding_stability_hours",
)

EPITOPE_ID_RE = re.compile(r"(RNF43_2|RNF43_3|TGFBR2_4)", re.IGNORECASE)
SELECTED_TCR_RE = re.compile(r"^(?P<epitope>.+?)\s+(?P<clone>C\d+)$")


def clean_column_name(value: object) -> str:
    """Convert a supplement header into a stable snake_case name."""
    text = str(value).strip().lower()
    text = text.replace("\u03b2", "b").replace("\u03b1", "a")
    text = re.sub(r"[^0-9a-z]+", "_", text)
    return text.strip("_")


def normalize_epitope_id(value: object) -> str:
    """Normalize supplement antigen names to project epitope IDs."""
    text = _text(value).replace("_", "-")
    text = re.sub(r"\s+", "-", text)
    if text.upper() == "TGFBR2":
        return "TGFBR2-4"
    return text


def source_gene(epitope_id: str) -> str:
    """Return the source gene or antigen label for a normalized epitope."""
    return epitope_id.split("-", maxsplit=1)[0]


def read_supplement_table(
    workbook_path: Path,
    sheet_name: str,
    header_markers: tuple[str, ...],
) -> pd.DataFrame:
    """Read a supplement sheet whose real header is below a title row."""
    raw = read_table(workbook_path, sheet_name=sheet_name, header=None)

    normalized_markers = {clean_column_name(marker) for marker in header_markers}
    header_index = None
    for index, row in raw.iterrows():
        values = {clean_column_name(value) for value in row.dropna()}
        if normalized_markers <= values:
            header_index = index
            break

    if header_index is None:
        raise ValueError(f"Could not find header row in {workbook_path.name}:{sheet_name}")

    headers = [clean_column_name(value) for value in raw.iloc[header_index]]
    keep_columns = [index for index, header in enumerate(headers) if header]
    table = raw.iloc[header_index + 1 :, keep_columns].copy()
    table.columns = [headers[index] for index in keep_columns]

    return table.dropna(how="all").reset_index(drop=True)


def build_epitopes(raw_dir: Path) -> pd.DataFrame:
    """Build neoantigen and control peptide metadata from Table S2."""
    path = raw_dir / "mmc3.xlsx"
    rows = []

    for sheet_name, peptide_type in (("Table S2A", "neoantigen"), ("Table S2B", "control")):
        sheet = read_supplement_table(path, sheet_name, HEADER_MARKERS[sheet_name])
        for row in sheet.to_dict("records"):
            raw_name = _text(row["gene_name"])
            epitope_id = normalize_epitope_id(raw_name)
            hla = row.get("hla_allele_with_highest_affinity", row.get("hla_allele"))

            rows.append(
                {
                    "source_workbook": "mmc3.xlsx",
                    "source_sheet": sheet_name,
                    "peptide_type": peptide_type,
                    "epitope_id": epitope_id,
                    "source_gene": source_gene(epitope_id),
                    "peptide": _text(row["mutant_epitope_sequence"]).upper(),
                    "peptide_length": _int(row["peptide_length"]),
                    "hla": normalize_hla(_text(hla)),
                    "median_binding_affinity_nm": _float(
                        row.get("median_binding_affinity_nm")
                    ),
                    "binding_stability_hours": _float(row.get("binding_stability_hours")),
                }
            )

    return pd.DataFrame(rows, columns=EPITOPE_COLUMNS)


def build_tcr_clonotypes(raw_dir: Path) -> pd.DataFrame:
    """Build recurrent neoantigen-specific clonotypes from Table S5."""
    path = raw_dir / "mmc6.xlsx"
    sheet = read_supplement_table(path, "Table S5", HEADER_MARKERS["Table S5"])
    return _normalize_tcr_table(
        sheet,
        source_workbook=path.name,
        source_sheet="Table S5",
        columns=TCR_COLUMNS,
    )


def build_tcr_overlap_evidence(raw_dir: Path) -> pd.DataFrame:
    """Build tissue and MMRd CRC repertoire overlap evidence from Table S6."""
    path = raw_dir / "mmc7.xlsx"
    pieces = []

    for sheet_name, overlap_source, count_column in (
        ("Table S6A", "adca", "tumor_adca_count"),
        ("Table S6B", "premalignant_ta", "premalignant_ta_count"),
        ("Table S6C", "mmrd_crc", "mmrd_crc_overlap_count"),
    ):
        sheet = read_supplement_table(path, sheet_name, HEADER_MARKERS[sheet_name])
        normalized = _normalize_tcr_table(
            sheet,
            source_workbook=path.name,
            source_sheet=sheet_name,
            columns=OVERLAP_COLUMNS,
        )
        normalized["overlap_source"] = overlap_source
        normalized["overlap_count"] = normalized[count_column]
        pieces.append(normalized)

    return pd.concat(pieces, ignore_index=True)


def build_validated_tcrs(raw_dir: Path, epitopes: pd.DataFrame) -> pd.DataFrame:
    """Build functionally validated TCRs from Table S7."""
    path = raw_dir / "mmc8.xlsx"
    sheet = read_supplement_table(path, "Table S7", HEADER_MARKERS["Table S7"])
    normalized = _normalize_tcr_table(
        sheet,
        source_workbook=path.name,
        source_sheet="Table S7",
        columns=VALIDATED_COLUMNS,
    )
    hla_by_epitope = dict(zip(epitopes["epitope_id"], epitopes["hla"]))

    normalized["clone_label"] = normalized["selected_tcr"].map(_selected_tcr_clone)
    normalized["source_gene"] = normalized["epitope_id"].map(source_gene)
    normalized["hla"] = normalized["epitope_id"].map(hla_by_epitope).fillna("")

    return normalized.loc[:, VALIDATED_COLUMNS]


def build_canonical_manifest(validated_tcrs: pd.DataFrame) -> pd.DataFrame:
    """Project validated TCRs into the project-wide TCR manifest schema."""
    rows = []
    for row in validated_tcrs.to_dict("records"):
        selected_tcr = row["selected_tcr"]
        rows.append(
            {
                "clone_id": f"duzagac_2026:{selected_tcr.replace(' ', '_')}",
                "cdr3a": row["cdr3a"],
                "trav": row["trav"],
                "traj": row["traj"],
                "cdr3b": row["cdr3b"],
                "trbv": row["trbv"],
                "trbj": row["trbj"],
                "epitope": row["epitope_id"],
                "epitope_source": row["source_gene"],
                "hla": row["hla"],
                "assay": "Jurkat reporter",
                "donor_id": "",
                "cohort": "Lynch syndrome",
                "tissue": "peripheral blood",
                "phenotype_label": row["expansion_category"].lower(),
                "evidence_strength": "functional_validation",
                "reference": "Duzagac et al. 2026 Table S7",
            }
        )

    return pd.DataFrame(rows, columns=CANONICAL_TCR_COLUMNS)


def normalize_supplement_tables(raw_dir: Path) -> dict[str, pd.DataFrame]:
    """Build all normalized Lynch supplement tables."""
    epitopes = build_epitopes(raw_dir)
    validated_tcrs = build_validated_tcrs(raw_dir, epitopes)

    return {
        "epitopes": epitopes,
        "tcr_clonotypes": build_tcr_clonotypes(raw_dir),
        "tcr_overlap_evidence": build_tcr_overlap_evidence(raw_dir),
        "validated_tcrs": validated_tcrs,
        "ls_manifest": build_canonical_manifest(validated_tcrs),
    }


def _normalize_tcr_table(
    df: pd.DataFrame,
    source_workbook: str,
    source_sheet: str,
    columns: tuple[str, ...],
) -> pd.DataFrame:
    renamed = df.rename(columns=TCR_COLUMN_ALIASES)
    rows = []

    for row in renamed.to_dict("records"):
        selected_tcr = _text(row.get("selected_tcr"))
        epitope_id = _epitope_id_from_row(row)
        mmrd_crc_overlap_count = _count(row.get("mmrd_crc_overlap_count"))
        dual_reactive_count = _count(row.get("dual_reactive_count"))

        rows.append(
            {
                "source_workbook": source_workbook,
                "source_sheet": source_sheet,
                "clonotype_id": _text(row.get("clonotype_id")),
                "selected_tcr": selected_tcr,
                "raw_neoag_specificity": _text(row.get("raw_neoag_specificity")),
                "epitope_id": epitope_id,
                "sample_id": _text(row.get("sample_id")),
                "trav": _clean_tcr_gene(row.get("trav")),
                "traj": _clean_tcr_gene(row.get("traj")),
                "cdr3a": _clean_cdr3(row.get("cdr3a")),
                "trbv": _clean_tcr_gene(row.get("trbv")),
                "trbj": _clean_tcr_gene(row.get("trbj")),
                "cdr3b": _clean_cdr3(row.get("cdr3b")),
                "survivor_blood_count": _int(row.get("survivor_blood_count")) or 0,
                "previvor_blood_count": _int(row.get("previvor_blood_count")) or 0,
                "tumor_adca_count": _int(row.get("tumor_adca_count")) or 0,
                "premalignant_ta_count": _int(row.get("premalignant_ta_count")) or 0,
                "mmrd_crc_overlap_count": mmrd_crc_overlap_count,
                "present_in_survivors": _bool(row.get("present_in_survivors")),
                "present_in_previvors": _bool(row.get("present_in_previvors")),
                "is_public": _bool(row.get("is_public")),
                "is_dual_reactive": _bool(row.get("is_dual_reactive"))
                or dual_reactive_count > 0,
                "dual_reactive_count": dual_reactive_count,
                "frequency": _int(row.get("frequency")),
                "proportion": _float(row.get("proportion")),
                "expansion_category": _text(row.get("expansion_category")),
                "overlap_source": "",
                "overlap_count": 0,
                "source_gene": source_gene(epitope_id),
                "hla": "",
                "clone_label": _selected_tcr_clone(selected_tcr),
                "mmrd_crc_associated": mmrd_crc_overlap_count > 0,
            }
        )

    return pd.DataFrame(rows).loc[:, columns]


def _epitope_id_from_row(row: dict[str, object]) -> str:
    selected_tcr = _text(row.get("selected_tcr"))
    match = SELECTED_TCR_RE.match(selected_tcr)
    if match:
        return normalize_epitope_id(match.group("epitope"))

    raw_specificity = _text(row.get("raw_neoag_specificity"))
    clonotype_id = _text(row.get("clonotype_id"))
    match = EPITOPE_ID_RE.search(raw_specificity) or EPITOPE_ID_RE.search(clonotype_id)
    if match:
        return normalize_epitope_id(match.group(1))

    return normalize_epitope_id(raw_specificity)


def _selected_tcr_clone(value: object) -> str:
    match = SELECTED_TCR_RE.match(_text(value))
    return match.group("clone") if match else ""


def _clean_cdr3(value: object) -> str:
    text = _text(value)
    return normalize_cdr3(text) if text else ""


def _clean_tcr_gene(value: object) -> str:
    text = _text(value)
    return normalize_tcr_gene(text) if text else ""


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False

    if isinstance(value, bool):
        return value

    text = _text(value).lower()
    if text in {"true", "yes", "1"}:
        return True
    if text in {"false", "no", "0", ""}:
        return False

    raise ValueError(f"Could not normalize boolean value: {value!r}")


def _float(value: object) -> float | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return float(value)


def _int(value: object) -> int | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return int(float(value))


def _count(value: object) -> int:
    text = _text(value).lower()
    if text in {"true", "yes"}:
        return 1
    if text in {"false", "no", ""}:
        return 0

    return _int(value) or 0


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
