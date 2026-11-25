"""First-pass LS-vs-viral signal readouts."""

from __future__ import annotations

import hashlib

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

CANDIDATE_SHORTLIST_COLUMNS = (
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "candidate_reason",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "viral_source_record",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "best_neighbor_rank",
    "supporting_neighbor_count",
    "exact_cdr3b_reuse_count",
    "neighbor_cdr3b_distance_percentile",
    "neighbor_peptide_similarity_percentile",
    "cdr3b_similarity_over_control_median",
    "strong_beta_neighborhood",
    "same_hla",
    "same_trbv",
    "same_trbj",
    "exact_cdr3b_reuse",
    "peptide_similar",
    "likely_public_cmv",
    "paired_alpha_available",
    "structure_ready",
)

CANDIDATE_KEY_COLUMNS = (
    "ls_clone_id",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
)

EVENT_COLUMNS = (
    "event_type",
    "neighbor_rank",
    "hla_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_record",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
    "peptide_edit_similarity",
)


def build_candidate_shortlist(
    neighbors: pd.DataFrame,
    exact_matches: pd.DataFrame,
    neighbor_signal: pd.DataFrame,
    max_cdr3b_edit_distance: int = 2,
    max_neighbor_rank: int = 3,
    peptide_similarity_threshold: float = 0.2,
) -> pd.DataFrame:
    """Collapse exact and near CDR3-beta reuse events into candidate pairs."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if max_neighbor_rank <= 0:
        raise ValueError("max_neighbor_rank must be positive.")

    neighbor_events = _neighbor_events(
        neighbors,
        max_cdr3b_edit_distance=max_cdr3b_edit_distance,
        max_neighbor_rank=max_neighbor_rank,
    )
    exact_events = _exact_events(exact_matches)
    events = pd.concat([neighbor_events, exact_events], ignore_index=True)

    if events.empty:
        return pd.DataFrame(columns=CANDIDATE_SHORTLIST_COLUMNS)

    signal_by_key = {
        _candidate_key(row): row for row in neighbor_signal.to_dict("records")
    }
    rows = []
    for _, group in events.groupby(list(CANDIDATE_KEY_COLUMNS), dropna=False):
        rows.append(
            _candidate_row(
                group.reset_index(drop=True),
                signal_by_key.get(_candidate_key(group.iloc[0])),
                peptide_similarity_threshold,
            )
        )

    return (
        pd.DataFrame(rows, columns=CANDIDATE_SHORTLIST_COLUMNS)
        .sort_values(
            [
                "triage_score",
                "best_cdr3b_edit_distance",
                "best_peptide_edit_similarity",
                "ls_clone_id",
                "viral_antigen_species",
                "viral_epitope",
            ],
            ascending=[False, True, False, True, True, True],
        )
        .reset_index(drop=True)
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


def _neighbor_events(
    neighbors: pd.DataFrame,
    max_cdr3b_edit_distance: int,
    max_neighbor_rank: int,
) -> pd.DataFrame:
    if neighbors.empty:
        return pd.DataFrame(columns=EVENT_COLUMNS)

    distances = pd.to_numeric(neighbors["cdr3b_edit_distance"], errors="coerce")
    ranks = pd.to_numeric(neighbors["neighbor_rank"], errors="coerce")
    events = neighbors.loc[
        distances.le(max_cdr3b_edit_distance) & ranks.le(max_neighbor_rank)
    ].copy()
    if events.empty:
        return pd.DataFrame(columns=EVENT_COLUMNS)

    events["event_type"] = "neighbor"
    return events.loc[:, EVENT_COLUMNS]


def _exact_events(exact_matches: pd.DataFrame) -> pd.DataFrame:
    if exact_matches.empty:
        return pd.DataFrame(columns=EVENT_COLUMNS)

    events = exact_matches.copy()
    events["event_type"] = "exact"
    events["neighbor_rank"] = pd.NA
    events["cdr3b_edit_distance"] = 0
    events["cdr3b_edit_similarity"] = 1.0
    return events.loc[:, EVENT_COLUMNS]


def _candidate_row(
    events: pd.DataFrame,
    signal: dict[str, object] | None,
    peptide_similarity_threshold: float,
) -> dict[str, object]:
    best = (
        events.assign(
            trbv_match_sort=events["trbv_match"].map(_bool),
            trbj_match_sort=events["trbj_match"].map(_bool),
        )
        .sort_values(
            [
                "cdr3b_edit_distance",
                "peptide_edit_similarity",
                "trbv_match_sort",
                "trbj_match_sort",
                "viral_source_record",
            ],
            ascending=[True, False, False, False, True],
        )
        .iloc[0]
    )

    best_neighbors = (
        events.loc[events["event_type"].eq("neighbor")]
        .sort_values(["cdr3b_edit_distance", "neighbor_rank", "viral_source_record"])
        .reset_index(drop=True)
    )
    best_neighbor = best_neighbors.iloc[0] if not best_neighbors.empty else None

    best_distance = int(best["cdr3b_edit_distance"])
    best_peptide_similarity = float(best["peptide_edit_similarity"])
    same_hla = _any_bool(events["hla_match"])
    same_trbv = _any_bool(events["trbv_match"])
    same_trbj = _any_bool(events["trbj_match"])
    exact_cdr3b_reuse_count = int(events["event_type"].eq("exact").sum())
    exact_cdr3b_reuse = exact_cdr3b_reuse_count > 0
    peptide_similar = best_peptide_similarity >= peptide_similarity_threshold
    likely_public_cmv = (
        _text(best["viral_antigen_species"]).upper() == "CMV"
        and _text(best["viral_epitope"]).upper() == "NLVPMVATV"
    )
    paired_alpha_available = _has_text(best["ls_cdr3a"]) and _has_text(
        best["viral_cdr3a"]
    )
    structure_ready = same_hla and paired_alpha_available
    strong_beta_neighborhood = exact_cdr3b_reuse or best_distance <= 2

    row = {
        "candidate_id": _candidate_id(best),
        "candidate_tier": _candidate_tier(
            best_distance=best_distance,
            exact_cdr3b_reuse=exact_cdr3b_reuse,
            same_hla=same_hla,
            same_trbv=same_trbv,
            same_trbj=same_trbj,
            peptide_similar=peptide_similar,
            likely_public_cmv=likely_public_cmv,
        ),
        "triage_score": _triage_score(
            best_distance=best_distance,
            exact_cdr3b_reuse=exact_cdr3b_reuse,
            same_hla=same_hla,
            same_trbv=same_trbv,
            same_trbj=same_trbj,
            peptide_similar=peptide_similar,
            likely_public_cmv=likely_public_cmv,
            structure_ready=structure_ready,
        ),
        "candidate_reason": _candidate_reason(
            exact_cdr3b_reuse=exact_cdr3b_reuse,
            best_distance=best_distance,
            same_hla=same_hla,
            same_trbv=same_trbv,
            same_trbj=same_trbj,
            peptide_similar=peptide_similar,
            likely_public_cmv=likely_public_cmv,
            structure_ready=structure_ready,
        ),
        "ls_clone_id": best["ls_clone_id"],
        "ls_epitope": best["ls_epitope"],
        "ls_peptide": best["ls_peptide"],
        "ls_hla": best["ls_hla"],
        "ls_cdr3a": best["ls_cdr3a"],
        "ls_trav": best["ls_trav"],
        "ls_traj": best["ls_traj"],
        "ls_cdr3b": best["ls_cdr3b"],
        "ls_trbv": best["ls_trbv"],
        "ls_trbj": best["ls_trbj"],
        "viral_antigen_species": best["viral_antigen_species"],
        "viral_epitope": best["viral_epitope"],
        "viral_hla": best["viral_hla"],
        "viral_source_record": best["viral_source_record"],
        "viral_cdr3a": best["viral_cdr3a"],
        "viral_trav": best["viral_trav"],
        "viral_traj": best["viral_traj"],
        "viral_cdr3b": best["viral_cdr3b"],
        "viral_trbv": best["viral_trbv"],
        "viral_trbj": best["viral_trbj"],
        "best_cdr3b_edit_distance": best_distance,
        "best_cdr3b_edit_similarity": float(best["cdr3b_edit_similarity"]),
        "best_peptide_edit_similarity": best_peptide_similarity,
        "best_neighbor_rank": (
            None if best_neighbor is None else int(best_neighbor["neighbor_rank"])
        ),
        "supporting_neighbor_count": int(events["event_type"].eq("neighbor").sum()),
        "exact_cdr3b_reuse_count": exact_cdr3b_reuse_count,
        "neighbor_cdr3b_distance_percentile": _signal_float(
            signal,
            "neighbor_cdr3b_distance_percentile",
        ),
        "neighbor_peptide_similarity_percentile": _signal_float(
            signal,
            "neighbor_peptide_similarity_percentile",
        ),
        "cdr3b_similarity_over_control_median": _signal_float(
            signal,
            "cdr3b_similarity_over_control_median",
        ),
        "strong_beta_neighborhood": strong_beta_neighborhood,
        "same_hla": same_hla,
        "same_trbv": same_trbv,
        "same_trbj": same_trbj,
        "exact_cdr3b_reuse": exact_cdr3b_reuse,
        "peptide_similar": peptide_similar,
        "likely_public_cmv": likely_public_cmv,
        "paired_alpha_available": paired_alpha_available,
        "structure_ready": structure_ready,
    }

    return row


def _candidate_tier(
    best_distance: int,
    exact_cdr3b_reuse: bool,
    same_hla: bool,
    same_trbv: bool,
    same_trbj: bool,
    peptide_similar: bool,
    likely_public_cmv: bool,
) -> str:
    if likely_public_cmv:
        return "deprioritize_public_cmv"
    if exact_cdr3b_reuse and same_hla and same_trbv and same_trbj:
        return "exact_vj_reuse"
    if same_hla and best_distance <= 1 and peptide_similar:
        return "high"
    if same_hla and best_distance <= 2 and (
        exact_cdr3b_reuse or peptide_similar or same_trbv or same_trbj
    ):
        return "medium"

    return "low"


def _triage_score(
    best_distance: int,
    exact_cdr3b_reuse: bool,
    same_hla: bool,
    same_trbv: bool,
    same_trbj: bool,
    peptide_similar: bool,
    likely_public_cmv: bool,
    structure_ready: bool,
) -> int:
    score = 0
    score += 4 if exact_cdr3b_reuse else 0
    score += 3 if best_distance <= 1 else 2
    score += 2 if same_hla else -3
    score += 1 if same_trbv else 0
    score += 1 if same_trbj else 0
    score += 2 if peptide_similar else 0
    score += 1 if structure_ready else 0
    score -= 3 if likely_public_cmv else 0
    return score


def _candidate_reason(
    exact_cdr3b_reuse: bool,
    best_distance: int,
    same_hla: bool,
    same_trbv: bool,
    same_trbj: bool,
    peptide_similar: bool,
    likely_public_cmv: bool,
    structure_ready: bool,
) -> str:
    reasons = []
    if exact_cdr3b_reuse:
        reasons.append("exact CDR3b reuse")
    elif best_distance <= 2:
        reasons.append(f"CDR3b edit distance {best_distance}")

    if same_hla:
        reasons.append("same HLA")
    if same_trbv and same_trbj:
        reasons.append("same TRBV/TRBJ")
    elif same_trbv:
        reasons.append("same TRBV")
    elif same_trbj:
        reasons.append("same TRBJ")
    if peptide_similar:
        reasons.append("peptide similar")
    if structure_ready:
        reasons.append("paired alpha available")
    if likely_public_cmv:
        reasons.append("likely public CMV NLVPMVATV")

    return "; ".join(reasons)


def _candidate_id(row: pd.Series) -> str:
    digest = hashlib.sha1(_candidate_key(row).encode()).hexdigest()[:12]
    return f"ls_viral_candidate:{digest}"


def _candidate_key(row: pd.Series | dict[str, object]) -> str:
    return "\x1f".join(_text(row[column]) for column in CANDIDATE_KEY_COLUMNS)


def _any_bool(values: pd.Series) -> bool:
    return bool(values.map(_bool).any())


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}


def _signal_float(signal: dict[str, object] | None, column: str) -> float | None:
    if signal is None or pd.isna(signal[column]):
        return None

    return float(signal[column])


def _has_text(value: object) -> bool:
    return _text(value) != ""


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()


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
