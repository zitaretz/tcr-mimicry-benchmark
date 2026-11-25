"""First-pass LS-vs-viral signal readouts."""

from __future__ import annotations

import pandas as pd

NEIGHBOR_SIGNAL_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "viral_source_record",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "neighbor_rank",
    "neighbor_cdr3b_edit_distance",
    "neighbor_cdr3b_edit_similarity",
    "neighbor_peptide_edit_similarity",
    "control_count",
    "control_cdr3b_edit_distance_min",
    "control_cdr3b_edit_distance_median",
    "control_cdr3b_edit_similarity_max",
    "control_cdr3b_edit_similarity_median",
    "control_peptide_edit_similarity_max",
    "control_peptide_edit_similarity_median",
    "neighbor_cdr3b_distance_percentile",
    "neighbor_cdr3b_similarity_percentile",
    "neighbor_peptide_similarity_percentile",
    "cdr3b_similarity_over_control_median",
)


def build_neighbor_signal(
    neighbors: pd.DataFrame,
    benchmark_features: pd.DataFrame,
) -> pd.DataFrame:
    """Compare each closest viral neighbor against sampled HLA-matched controls."""
    if neighbors.empty:
        return pd.DataFrame(columns=NEIGHBOR_SIGNAL_COLUMNS)

    best_neighbors = _best_neighbor_by_clone(neighbors)
    controls = benchmark_features.loc[benchmark_features["label"].astype(int).eq(0)]

    rows = []
    for neighbor in best_neighbors.to_dict("records"):
        clone_controls = controls.loc[
            controls["ls_clone_id"].eq(neighbor["ls_clone_id"])
        ]
        rows.append(_signal_row(neighbor, clone_controls))

    return (
        pd.DataFrame(rows, columns=NEIGHBOR_SIGNAL_COLUMNS)
        .sort_values(
            [
                "neighbor_cdr3b_distance_percentile",
                "cdr3b_similarity_over_control_median",
                "neighbor_peptide_similarity_percentile",
                "ls_clone_id",
            ],
            ascending=[False, False, False, True],
        )
        .reset_index(drop=True)
    )


def _best_neighbor_by_clone(neighbors: pd.DataFrame) -> pd.DataFrame:
    return (
        neighbors.sort_values(
            [
                "ls_clone_id",
                "neighbor_rank",
                "cdr3b_edit_distance",
                "viral_source_record",
            ]
        )
        .groupby("ls_clone_id", dropna=False)
        .head(1)
        .reset_index(drop=True)
    )


def _signal_row(
    neighbor: dict[str, object],
    controls: pd.DataFrame,
) -> dict[str, object]:
    control_cdr3b_distance = _numeric(controls, "cdr3b_edit_distance")
    control_cdr3b_similarity = _numeric(controls, "cdr3b_edit_similarity")
    control_peptide_similarity = _numeric(controls, "peptide_edit_similarity")

    neighbor_cdr3b_distance = int(neighbor["cdr3b_edit_distance"])
    neighbor_cdr3b_similarity = float(neighbor["cdr3b_edit_similarity"])
    neighbor_peptide_similarity = float(neighbor["peptide_edit_similarity"])
    control_cdr3b_median = _median(control_cdr3b_similarity)

    return {
        "ls_clone_id": neighbor["ls_clone_id"],
        "ls_epitope": neighbor["ls_epitope"],
        "ls_hla": neighbor["ls_hla"],
        "viral_source_record": neighbor["viral_source_record"],
        "viral_antigen_species": neighbor["viral_antigen_species"],
        "viral_epitope": neighbor["viral_epitope"],
        "viral_hla": neighbor["viral_hla"],
        "neighbor_rank": int(neighbor["neighbor_rank"]),
        "neighbor_cdr3b_edit_distance": neighbor_cdr3b_distance,
        "neighbor_cdr3b_edit_similarity": neighbor_cdr3b_similarity,
        "neighbor_peptide_edit_similarity": neighbor_peptide_similarity,
        "control_count": len(controls),
        "control_cdr3b_edit_distance_min": _min(control_cdr3b_distance),
        "control_cdr3b_edit_distance_median": _median(control_cdr3b_distance),
        "control_cdr3b_edit_similarity_max": _max(control_cdr3b_similarity),
        "control_cdr3b_edit_similarity_median": control_cdr3b_median,
        "control_peptide_edit_similarity_max": _max(control_peptide_similarity),
        "control_peptide_edit_similarity_median": _median(control_peptide_similarity),
        "neighbor_cdr3b_distance_percentile": _lower_is_better_percentile(
            neighbor_cdr3b_distance,
            control_cdr3b_distance,
        ),
        "neighbor_cdr3b_similarity_percentile": _higher_is_better_percentile(
            neighbor_cdr3b_similarity,
            control_cdr3b_similarity,
        ),
        "neighbor_peptide_similarity_percentile": _higher_is_better_percentile(
            neighbor_peptide_similarity,
            control_peptide_similarity,
        ),
        "cdr3b_similarity_over_control_median": (
            None
            if control_cdr3b_median is None
            else neighbor_cdr3b_similarity - control_cdr3b_median
        ),
    }


def _higher_is_better_percentile(value: float, controls: pd.Series) -> float | None:
    if controls.empty:
        return None

    return float(controls.le(value).mean())


def _lower_is_better_percentile(value: float, controls: pd.Series) -> float | None:
    if controls.empty:
        return None

    return float(controls.ge(value).mean())


def _numeric(df: pd.DataFrame, column: str) -> pd.Series:
    return pd.to_numeric(df[column], errors="coerce").dropna()


def _min(values: pd.Series) -> float | None:
    return None if values.empty else float(values.min())


def _max(values: pd.Series) -> float | None:
    return None if values.empty else float(values.max())


def _median(values: pd.Series) -> float | None:
    return None if values.empty else float(values.median())
