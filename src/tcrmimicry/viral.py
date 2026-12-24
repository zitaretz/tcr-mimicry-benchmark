"""Normalize public pathogen TCR specificity references."""

from __future__ import annotations

import re
from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from tcrmimicry.hla import normalize_hla
from tcrmimicry.io import read_table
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

ANTIGEN_SPECIES_ALIASES = {
    "cytomegalovirus": "CMV",
    "dengue virus": "DENV",
    "epstein barr virus": "EBV",
    "epstein-barr virus": "EBV",
    "hepatitis b virus": "HBV",
    "hepatitis c virus": "HCV",
    "human immunodeficiency virus": "HIV-1",
    "human immunodeficiency virus 1": "HIV-1",
    "human papillomavirus": "HPV",
    "human papillomavirus 16": "HPV16",
    "human papillomavirus type 16": "HPV16",
    "human papillomavirus 18": "HPV18",
    "human papillomavirus type 18": "HPV18",
    "influenza a virus": "InfluenzaA",
    "influenza b virus": "InfluenzaB",
    "mycobacterium tuberculosis": "M.tuberculosis",
    "severe acute respiratory syndrome coronavirus": "SARS-CoV",
    "severe acute respiratory syndrome coronavirus 2": "SARS-CoV-2",
    "yellow fever virus": "YFV",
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
CLASS_I_HLA_RE = re.compile(r"^(?:HLA-)?[ABC](?:\*|$)")


def read_vdjdb(path: str | Path) -> pd.DataFrame:
    """Read a VDJdb legacy TSV export."""
    return pd.read_csv(path, sep="\t", compression="infer")


def build_viral_tcrs(raw_dir: Path, antigen_scope: str = "viral") -> pd.DataFrame:
    """Build a normalized VDJdb TCR reference table from cached raw files."""
    return normalize_vdjdb(
        read_vdjdb(raw_dir / "vdjdb.txt.gz"),
        antigen_species=antigen_species_for_scope(antigen_scope),
    )


def build_tcr_references(
    manifest_path: str | Path,
    raw_dir: str | Path,
    antigen_scope: str = "viral",
) -> pd.DataFrame:
    """Build a normalized TCR reference table from enabled manifest rows."""
    manifest = read_table(manifest_path)
    if "enabled" not in manifest:
        manifest["enabled"] = True

    antigen_species = antigen_species_for_scope(antigen_scope)
    raw_dir = Path(raw_dir)
    frames = []
    for row in _enabled_source_rows(manifest):
        source_path = raw_dir / _text(row["raw_filename"])
        parser = _text(row["parser"])

        if parser == "vdjdb":
            normalized = normalize_vdjdb(
                read_vdjdb(source_path),
                antigen_species=antigen_species,
                source_id=_text(row["source_id"]),
            )
        elif parser == "mcpas":
            normalized = normalize_mcpas_tcr(
                read_table(source_path),
                antigen_species=antigen_species,
                source_id=_text(row["source_id"]),
            )
        elif parser == "iedb":
            normalized = normalize_iedb_tcr(
                read_table(source_path),
                antigen_species=antigen_species,
                source_id=_text(row["source_id"]),
            )
        elif parser == "normalized":
            normalized = normalize_curated_tcrs(
                read_table(source_path),
                antigen_species=antigen_species,
                source_id=_text(row["source_id"]),
                source_db=_text(row.get("source_db")),
            )
        else:
            raise ValueError(f"Unsupported TCR source parser: {parser}")

        frames.append(normalized)

    if not frames:
        return pd.DataFrame(columns=VIRAL_TCR_COLUMNS)

    return pd.concat(frames, ignore_index=True).loc[:, VIRAL_TCR_COLUMNS]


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
    source_id: str = "vdjdb_2026_11_06",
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
        _reference_row(
            source_db="VDJdb",
            source_record=f"{source_id}:{row['vdjdb_row']}",
            complex_id=row["complex_id"],
            cdr3a=row["cdr3a"],
            trav=row["trav"],
            traj=row["traj"],
            cdr3b=row["cdr3b"],
            trbv=row["trbv"],
            trbj=row["trbj"],
            epitope=row["antigen.epitope"],
            epitope_source=row["antigen.gene"],
            antigen_species=row["antigen.species"],
            hla=row["mhc.a"],
            mhc_a=row["mhc.a"],
            mhc_b=row["mhc.b"],
            mhc_class=row["mhc.class"],
            vdjdb_score=row["vdjdb.score"],
            reference=row["reference.id"],
        )
        for row in paired.to_dict("records")
    ]

    return pd.DataFrame(rows, columns=VIRAL_TCR_COLUMNS)


def normalize_mcpas_tcr(
    df: pd.DataFrame,
    antigen_species: Iterable[str] = VIRAL_ANTIGEN_SPECIES,
    source_id: str = "mcpas",
) -> pd.DataFrame:
    """Project McPAS-TCR human class-I pathogen rows into the shared table."""
    working = df.reset_index(names="source_row").copy()
    _ensure_columns(
        working,
        (
            "CDR3.alpha.aa",
            "CDR3.beta.aa",
            "TRAV",
            "TRAJ",
            "TRBV",
            "TRBJ",
            "Epitope.peptide",
            "Antigen.protein",
            "Pathology",
            "MHC",
            "Species",
            "Category",
        ),
    )
    included = set(antigen_species)
    working["antigen_species"] = working["Pathology"].map(_canonical_antigen_species)
    working = working.loc[
        working["Species"].map(_text).str.lower().eq("human")
        & working["Category"].map(_text).str.lower().eq("pathogens")
        & working["antigen_species"].isin(included)
        & working["CDR3.beta.aa"].map(_clean_cdr3).ne("")
        & working["MHC"].map(_is_class_i_hla_like)
    ].copy()

    rows = [
        _reference_row(
            source_db="McPAS-TCR",
            source_record=f"{source_id}:{row['source_row']}",
            complex_id=f"{source_id}:{row['source_row']}",
            cdr3a=row["CDR3.alpha.aa"],
            trav=row["TRAV"],
            traj=row["TRAJ"],
            cdr3b=row["CDR3.beta.aa"],
            trbv=row["TRBV"],
            trbj=row["TRBJ"],
            epitope=row["Epitope.peptide"],
            epitope_source=row["Antigen.protein"],
            antigen_species=row["antigen_species"],
            hla=row["MHC"],
            mhc_a=row["MHC"],
            reference="",
        )
        for row in working.to_dict("records")
    ]

    return pd.DataFrame(rows, columns=VIRAL_TCR_COLUMNS)


def normalize_iedb_tcr(
    df: pd.DataFrame,
    antigen_species: Iterable[str] = VIRAL_ANTIGEN_SPECIES,
    source_id: str = "iedb",
) -> pd.DataFrame:
    """Project IEDB alpha-beta human class-I pathogen rows into the shared table."""
    working = df.reset_index(names="source_row").copy()
    _ensure_columns(
        working,
        (
            "receptor_id",
            "receptor_type",
            "epitope",
            "source_molecule",
            "source_organism",
            "mhc_allele",
            "chain1_type",
            "chain1_v",
            "chain1_j",
            "chain1_cdr3",
            "chain2_type",
            "chain2_v",
            "chain2_j",
            "chain2_cdr3",
            "reference",
        ),
    )
    included = set(antigen_species)
    working["antigen_species"] = working["source_organism"].map(_canonical_antigen_species)
    working = working.loc[
        working["receptor_type"].map(_text).str.lower().eq("alphabeta")
        & working["chain1_type"].map(_text).str.lower().eq("alpha")
        & working["chain2_type"].map(_text).str.lower().eq("beta")
        & working["antigen_species"].isin(included)
        & working["chain2_cdr3"].map(_clean_cdr3).ne("")
        & working["mhc_allele"].map(_is_class_i_hla_like)
    ].copy()

    rows = [
        _reference_row(
            source_db="IEDB",
            source_record=f"{source_id}:{row['source_row']}",
            complex_id=_text(row["receptor_id"]),
            cdr3a=row["chain1_cdr3"],
            trav=row["chain1_v"],
            traj=row["chain1_j"],
            cdr3b=row["chain2_cdr3"],
            trbv=row["chain2_v"],
            trbj=row["chain2_j"],
            epitope=row["epitope"],
            epitope_source=row["source_molecule"],
            antigen_species=row["antigen_species"],
            hla=row["mhc_allele"],
            mhc_a=row["mhc_allele"],
            reference=row["reference"],
        )
        for row in working.to_dict("records")
    ]

    return pd.DataFrame(rows, columns=VIRAL_TCR_COLUMNS)


def normalize_curated_tcrs(
    df: pd.DataFrame,
    antigen_species: Iterable[str] = VIRAL_ANTIGEN_SPECIES,
    source_id: str = "curated",
    source_db: str = "",
) -> pd.DataFrame:
    """Normalize rows that already use the shared TCR reference schema."""
    working = df.reset_index(names="source_row").copy()
    _ensure_columns(working, VIRAL_TCR_COLUMNS)
    working["antigen_species"] = working["antigen_species"].map(
        _canonical_antigen_species
    )
    included = set(antigen_species)
    working = working.loc[
        working["antigen_species"].map(_text).isin(included)
        & working["cdr3b"].map(_clean_cdr3).ne("")
    ].copy()

    rows = []
    for row in working.to_dict("records"):
        source_record = _text(row["source_record"]) or f"{source_id}:{row['source_row']}"
        rows.append(
            _reference_row(
                source_db=_text(row["source_db"]) or source_db or source_id,
                source_record=source_record,
                complex_id=_text(row["complex_id"]) or source_record,
                cdr3a=row["cdr3a"],
                trav=row["trav"],
                traj=row["traj"],
                cdr3b=row["cdr3b"],
                trbv=row["trbv"],
                trbj=row["trbj"],
                epitope=row["epitope"],
                epitope_source=row["epitope_source"],
                antigen_species=row["antigen_species"],
                hla=_text(row["hla"]) or row["mhc_a"],
                mhc_a=_text(row["mhc_a"]) or row["hla"],
                mhc_b=_text(row["mhc_b"]) or "B2M",
                mhc_class=_text(row["mhc_class"]) or "MHCI",
                vdjdb_score=row["vdjdb_score"],
                reference=row["reference"],
            )
        )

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


def _is_class_i_hla_like(value: object) -> bool:
    text = _text(value).upper()
    return bool(CLASS_I_HLA_RE.match(text))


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


def _canonical_antigen_species(value: object) -> str:
    text = _text(value)
    if not text:
        return ""
    if text in PATHOGEN_CLASS_BY_ANTIGEN_SPECIES:
        return text

    text_lower = text.lower()
    for alias, species in ANTIGEN_SPECIES_ALIASES.items():
        if alias in text_lower:
            return species

    for species in PATHOGEN_CLASS_BY_ANTIGEN_SPECIES:
        if species.lower() in text_lower:
            return species

    return text


def _reference_row(
    *,
    source_db: object,
    source_record: object,
    complex_id: object,
    cdr3a: object,
    trav: object,
    traj: object,
    cdr3b: object,
    trbv: object,
    trbj: object,
    epitope: object,
    epitope_source: object,
    antigen_species: object,
    hla: object,
    mhc_a: object,
    mhc_b: object = "B2M",
    mhc_class: object = "MHCI",
    vdjdb_score: object = None,
    reference: object = "",
) -> dict[str, object]:
    species = _text(antigen_species)
    return {
        "source_db": _text(source_db),
        "source_record": _text(source_record),
        "complex_id": _text(complex_id),
        "cdr3a": _clean_cdr3(cdr3a),
        "trav": _clean_tcr_gene(trav),
        "traj": _clean_tcr_gene(traj),
        "cdr3b": _clean_cdr3(cdr3b),
        "trbv": _clean_tcr_gene(trbv),
        "trbj": _clean_tcr_gene(trbj),
        "epitope": _text(epitope).upper(),
        "epitope_source": _text(epitope_source),
        "antigen_species": species,
        "pathogen_class": _pathogen_class(species),
        "hla": _safe_normalize_class_i_hla(hla),
        "mhc_a": _text(mhc_a),
        "mhc_b": _text(mhc_b),
        "mhc_class": _text(mhc_class),
        "vdjdb_score": _int(vdjdb_score),
        "reference": _text(reference),
    }


def _enabled_source_rows(manifest: pd.DataFrame) -> list[dict[str, object]]:
    return [
        row
        for row in manifest.to_dict("records")
        if _is_enabled(row.get("enabled", True))
    ]


def _is_enabled(value: object) -> bool:
    return _text(value).lower() not in {"0", "false", "no", "n", ""}


def _ensure_columns(df: pd.DataFrame, columns: Iterable[str]) -> None:
    for column in columns:
        if column not in df:
            df[column] = ""


def _int(value: object) -> int | None:
    if pd.isna(value) or _text(value) == "":
        return None

    return int(float(value))


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
