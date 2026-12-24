"""Normalize public pathogen TCR specificity references."""

from __future__ import annotations

import re
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from tcrmimicry.hla import normalize_hla
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

VIRAL_ANTIGEN_SPECIES = (
    "AdV",
    "B19",
    "CMV",
    "CoxsackievirusB",
    "DENV",
    "EBV",
    "HAdV2",
    "HAdV5",
    "HBV",
    "HCoV-229E,HCoV-NL63",
    "HCoV-HKU1",
    "HCoV-OC43",
    "HCV",
    "HHV",
    "HHV-6B",
    "HHV8",
    "HIV-1",
    "HMPV",
    "HPV",
    "HPV16",
    "HPV18",
    "HSV-1",
    "HSV-2",
    "HTLV-1",
    "InfluenzaA",
    "InfluenzaB",
    "MCPyV",
    "RotavirusA",
    "SARS-CoV",
    "SARS-CoV-2",
    "VacciniaVirus",
    "VaricellaZosterVirus",
    "VZV",
    "YFV",
)

BACTERIAL_ANTIGEN_SPECIES = (
    "ActinomycesOris",
    "AlkalihalobacillusTrypoxylicola",
    "Bacillus",
    "BacillusYapensis",
    "BurkholderiaLata",
    "ChlamydiaTrachomatis",
    "ClostridiumSp",
    "DeltaproteobacteriaBacterium",
    "DesulfovibrioAminophilus",
    "E.Coli",
    "EnterococcusSaccharolyticus",
    "FlavonifractorPlautii",
    "HalalkalibacterHemicellulosilyticus",
    "KlebsiellaOxytoca",
    "KlebsiellaPneumoniae",
    "M.tuberculosis",
    "MycobacteriumTuberculosis",
    "MyxococcusVirescens",
    "NocardiaBrasiliensis",
    "OlsenellaUli",
    "PectobacteriumAtrosepticum",
    "PriestiaKoreensis",
    "PseudomonasSyringae",
    "SchinkiaAzotoformans",
    "SporosarcinaNewyorkensis",
    "StreptococcusAgalactiae",
    "StreptomycesKanamyceticus",
    "StreptomycesSp",
)

FUNGAL_ANTIGEN_SPECIES = (
    "AspergillusNiger",
    "AspergillusOryzae",
    "CandidaOrthopsilosis",
    "CryptococcusNeoformans",
    "FusariumOxysporum",
    "SerpulaLacrymans",
    "TrichophytonVerrucosum",
)

PATHOGEN_ANTIGEN_SPECIES = (
    *VIRAL_ANTIGEN_SPECIES,
    *BACTERIAL_ANTIGEN_SPECIES,
    *FUNGAL_ANTIGEN_SPECIES,
)

ANTIGEN_SPECIES_BY_SCOPE = {
    "viral": VIRAL_ANTIGEN_SPECIES,
    "pathogen": PATHOGEN_ANTIGEN_SPECIES,
}

PATHOGEN_CLASS_BY_ANTIGEN_SPECIES = {
    **dict.fromkeys(VIRAL_ANTIGEN_SPECIES, "virus"),
    **dict.fromkeys(BACTERIAL_ANTIGEN_SPECIES, "bacterium"),
    **dict.fromkeys(FUNGAL_ANTIGEN_SPECIES, "fungus"),
}

PAIR_KEY_COLUMNS = (
    "complex_id",
    "mhc.a",
    "mhc.b",
    "mhc.class",
    "antigen.epitope",
    "antigen.gene",
    "antigen.species",
    "reference.id",
)

VIRAL_TCR_COLUMNS = (
    "source_db",
    "source_record",
    "complex_id",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "epitope",
    "epitope_source",
    "antigen_species",
    "pathogen_class",
    "hla",
    "mhc_a",
    "mhc_b",
    "mhc_class",
    "vdjdb_score",
    "reference",
)

TCR_GENE_RE = re.compile(r"^(TR[AB][VJ])0*(\d+)(?:-0*(\d+))?$")


def read_vdjdb(path: str | Path) -> pd.DataFrame:
    """Read a VDJdb legacy TSV export."""
    return pd.read_csv(path, sep="\t", compression="infer")


def build_viral_tcrs(raw_dir: Path, antigen_scope: str = "viral") -> pd.DataFrame:
    """Build a normalized VDJdb TCR reference table from cached raw files."""
    return normalize_vdjdb(
        read_vdjdb(raw_dir / "vdjdb.txt.gz"),
        antigen_species=antigen_species_for_scope(antigen_scope),
    )


def antigen_species_for_scope(scope: str) -> tuple[str, ...]:
    """Return VDJdb antigen species included in a supported reference scope."""
    try:
        return ANTIGEN_SPECIES_BY_SCOPE[scope]
    except KeyError as error:
        supported = ", ".join(sorted(ANTIGEN_SPECIES_BY_SCOPE))
        raise ValueError(f"Unsupported antigen scope {scope!r}; expected {supported}") from error


def normalize_vdjdb(
    df: pd.DataFrame,
    antigen_species: Iterable[str] = VIRAL_ANTIGEN_SPECIES,
) -> pd.DataFrame:
    """Project VDJdb human MHC-I beta-chain records into a flat table."""
    antigen_species = set(antigen_species)
    working = df.reset_index(names="vdjdb_row")
    working = working.loc[
        working["species"].map(_text).eq("HomoSapiens")
        & working["mhc.class"].map(_text).eq("MHCI")
        & working["antigen.species"].map(_text).isin(antigen_species)
        & working["gene"].map(_text).isin({"TRA", "TRB"})
    ].copy()

    if working.empty:
        return pd.DataFrame(columns=VIRAL_TCR_COLUMNS)

    working["complex_id"] = working["complex.id"].map(_clean_complex_id)
    working["cdr3_clean"] = working["cdr3"].map(_clean_cdr3)
    working["v_clean"] = working["v.segm"].map(_clean_tcr_gene)
    working["j_clean"] = working["j.segm"].map(_clean_tcr_gene)

    alpha = _paired_alpha_rows(working)
    beta = working.loc[
        working["gene"].map(_text).eq("TRB") & working["cdr3_clean"].ne("")
    ].copy()
    beta["cdr3b"] = beta["cdr3_clean"]
    beta["trbv"] = beta["v_clean"]
    beta["trbj"] = beta["j_clean"]

    paired = beta.merge(alpha, on=list(PAIR_KEY_COLUMNS), how="left")
    paired[["cdr3a", "trav", "traj"]] = paired[["cdr3a", "trav", "traj"]].fillna("")

    rows = [
        {
            "source_db": "VDJdb",
            "source_record": f"vdjdb_2026_11_06:{row['vdjdb_row']}",
            "complex_id": row["complex_id"],
            "cdr3a": row["cdr3a"],
            "trav": row["trav"],
            "traj": row["traj"],
            "cdr3b": row["cdr3b"],
            "trbv": row["trbv"],
            "trbj": row["trbj"],
            "epitope": _text(row["antigen.epitope"]).upper(),
            "epitope_source": _text(row["antigen.gene"]),
            "antigen_species": _text(row["antigen.species"]),
            "pathogen_class": _pathogen_class(row["antigen.species"]),
            "hla": _safe_normalize_class_i_hla(row["mhc.a"]),
            "mhc_a": _text(row["mhc.a"]),
            "mhc_b": _text(row["mhc.b"]),
            "mhc_class": _text(row["mhc.class"]),
            "vdjdb_score": _int(row["vdjdb.score"]),
            "reference": _text(row["reference.id"]),
        }
        for row in paired.to_dict("records")
    ]

    return pd.DataFrame(rows, columns=VIRAL_TCR_COLUMNS)


def _paired_alpha_rows(df: pd.DataFrame) -> pd.DataFrame:
    alpha = df.loc[
        df["gene"].map(_text).eq("TRA")
        & df["complex_id"].ne("0")
        & df["cdr3_clean"].ne("")
    ].copy()

    if alpha.empty:
        return pd.DataFrame(columns=(*PAIR_KEY_COLUMNS, "cdr3a", "trav", "traj"))

    alpha["cdr3a"] = alpha["cdr3_clean"]
    alpha["trav"] = alpha["v_clean"]
    alpha["traj"] = alpha["j_clean"]
    return (
        alpha.sort_values([*PAIR_KEY_COLUMNS, "cdr3a", "trav", "traj"])
        .drop_duplicates(list(PAIR_KEY_COLUMNS), keep="first")
        .loc[:, (*PAIR_KEY_COLUMNS, "cdr3a", "trav", "traj")]
    )


def _safe_normalize_class_i_hla(value: object) -> str:
    text = _text(value)
    if not text.upper().startswith(("HLA-A", "HLA-B", "HLA-C", "A", "B", "C")):
        return ""

    try:
        return normalize_hla(text)
    except ValueError:
        return ""


def _clean_cdr3(value: object) -> str:
    text = _text(value)
    return normalize_cdr3(text) if text else ""


def _clean_tcr_gene(value: object) -> str:
    text = _text(value)
    if not text:
        return ""

    text = normalize_tcr_gene(text).split("*", maxsplit=1)[0]
    match = TCR_GENE_RE.match(text)
    if not match:
        return text

    prefix, family, member = match.groups()
    if member is None:
        return f"{prefix}{int(family)}"

    return f"{prefix}{int(family)}-{int(member)}"


def _clean_complex_id(value: object) -> str:
    text = _text(value)
    if not text:
        return "0"

    try:
        numeric = float(text)
    except ValueError:
        return text

    return str(int(numeric)) if numeric.is_integer() else text


def _pathogen_class(value: object) -> str:
    return PATHOGEN_CLASS_BY_ANTIGEN_SPECIES.get(_text(value), "other")


def _int(value: object) -> int | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
