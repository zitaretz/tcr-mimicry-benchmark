"""Matplotlib figures for the v0.1 benchmark report."""

from __future__ import annotations

import os
import tempfile
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING, Union

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(tempfile.gettempdir()) / "tcr_mimicry_matplotlib"),
)

import pandas as pd

if TYPE_CHECKING:
    from matplotlib.figure import Figure

FIGURE_OUTPUTS = {
    "positive_clones": "positive_clones.png",
    "positive_viral_species": "positive_viral_species.png",
    "baseline_leaderboard": "baseline_leaderboard.png",
}

LITERATURE_FIGURE_OUTPUTS = {
    "known_crossreactive_pairs": "known_crossreactive_pairs.png",
}

NEIGHBOR_FIGURE_OUTPUTS = {
    "neighbor_clone_cdr3b": "neighbor_clone_cdr3b.png",
    "neighbor_viral_species": "neighbor_viral_species.png",
}

CANDIDATE_FIGURE_OUTPUTS = {
    "candidate_shortlist": "candidate_shortlist.png",
}

CLINICAL_FIGURE_OUTPUTS = {
    "clinical_clone_overlap": "ls_viral_clinical_clone_overlap.png",
}

MODEL_INPUT_FIGURE_OUTPUTS = {
    "model_input_status": "model_input_status.png",
}

STRUCTURE_DECOY_CLINICAL_FIGURE_OUTPUT = "ls_viral_boltz_decoy_clinical_context.png"
STRUCTURE_DECOY_CLONE_CLINICAL_FIGURE_OUTPUT = "ls_viral_boltz_decoy_clone_clinical_context.png"
STRUCTURE_DECOY_CLONE_DECISION_FIGURE_OUTPUT = "ls_viral_boltz_clone_decisions.png"
CLINICAL_SOURCE_ENRICHMENT_FIGURE_OUTPUT = "ls_viral_clinical_source_enrichment.png"
RECURRENT_VIRAL_FEATURE_ENRICHMENT_FIGURE_OUTPUT = "ls_recurrent_viral_feature_enrichment.png"
RECURRENT_VIRAL_STRATIFIED_NULL_FIGURE_OUTPUT = "ls_recurrent_viral_stratified_null.png"
CLINICAL_SIGNAL_DASHBOARD_FIGURE_OUTPUT = "ls_viral_clinical_signal_dashboard.png"
RECURRENT_VIRAL_TARGET_FIGURE_OUTPUT = "ls_recurrent_viral_target_summary.png"
RECURRENT_VIRAL_SPECIES_SENSITIVITY_FIGURE_OUTPUT = "ls_recurrent_viral_species_sensitivity.png"
RECURRENT_VIRAL_TARGET_SENSITIVITY_FIGURE_OUTPUT = "ls_recurrent_viral_target_sensitivity.png"
RECURRENT_VIRAL_EPITOPE_SENSITIVITY_FIGURE_OUTPUT = "ls_recurrent_viral_epitope_sensitivity.png"
RECURRENT_VIRAL_SAMPLE_SENSITIVITY_FIGURE_OUTPUT = "ls_recurrent_viral_sample_sensitivity.png"
RECURRENT_VIRAL_VDJDB_SENSITIVITY_FIGURE_OUTPUT = "ls_recurrent_viral_vdjdb_sensitivity.png"
RECURRENT_VIRAL_SAMPLE_BURDEN_FIGURE_OUTPUT = "ls_recurrent_viral_sample_burden.png"
RECURRENT_VIRAL_ROBUSTNESS_DASHBOARD_FIGURE_OUTPUT = "ls_recurrent_viral_robustness_dashboard.png"
DENG_BETA_ATLAS_SAMPLE_BURDEN_FIGURE_OUTPUT = "deng_beta_atlas_sample_burden.png"
DENG_BETA_ATLAS_COHORT_BURDEN_FIGURE_OUTPUT = "deng_beta_atlas_cohort_burden.png"
DENG_BETA_ATLAS_HLA_EPITOPE_SUMMARY_FIGURE_OUTPUT = "deng_beta_atlas_hla_epitope_summary.png"
DENG_BETA_ATLAS_HLA_BETA_GROUP_FIGURE_OUTPUT = "deng_beta_atlas_hla_beta_group_summary.png"
DENG_SPECIFICITY_HEATMAP_FIGURE_OUTPUT = "deng_specificity_epitope_heatmap.png"
DENG_SPECIFICITY_STATUS_MODEL_FIGURE_OUTPUT = "deng_specificity_status_model.png"
DENG_SPECIFICITY_DIVERSITY_MODEL_FIGURE_OUTPUT = (
    "deng_specificity_diversity_model.png"
)
DENG_SPECIFICITY_PROFILE_CLUSTER_FIGURE_OUTPUT = (
    "deng_specificity_profile_clusters.png"
)
DENG_SPECIFICITY_EPITOPE_STATUS_MODEL_FIGURE_OUTPUT = (
    "deng_specificity_epitope_status_model.png"
)
DENG_SPECIFICITY_BETA_GROUP_DRIVER_FIGURE_OUTPUT = (
    "deng_specificity_beta_group_drivers.png"
)
DENG_STRUCTURE_PRIORITY_FIGURE_OUTPUT = "deng_structure_priority_queue.png"
DENG_BETA_DRIVER_STRUCTURE_QUEUE_FIGURE_OUTPUT = "deng_beta_driver_structure_queue.png"
DENG_BOLTZ_DECISION_FIGURE_OUTPUT = "deng_boltz_decision_summary.png"
DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_FIGURE_OUTPUT = (
    "duzagac_antigen_beta_group_drivers.png"
)
DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_FIGURE_OUTPUT = (
    "duzagac_antigen_beta_group_driver_states.png"
)
DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_FIGURE_OUTPUT = (
    "duzagac_antigen_beta_group_driver_state_enrichment.png"
)
DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_FIGURE_OUTPUT = (
    "duzagac_antigen_beta_group_well_modes.png"
)
DUZAGAC_ANTIGEN_PAN_T_FIGURE_OUTPUT = "duzagac_antigen_pan_t_enrichment.png"
DUZAGAC_STATE_ENRICHMENT_FIGURE_OUTPUT = "duzagac_single_cell_state_enrichment.png"
RCC_VACCINE_VIRAL_BETA_SUMMARY_FIGURE_OUTPUT = "rcc_vaccine_viral_beta_summary.png"
HNSCC_TG4050_EXACT_VIRAL_FIGURE_OUTPUT = "hnscc_tg4050_exact_viral_report.png"
PDAC_VACCINE_VIRAL_TRAJECTORY_FIGURE_OUTPUT = "pdac_vaccine_viral_trajectory.png"
SOTON_DMMR_CRC_OVERLAP_FIGURE_OUTPUT = "soton_dmmr_crc_ls_viral_overlap.png"
TCRI_NSCLC_ANTIGEN_CELL_TYPE_CONTEXT_FIGURE_OUTPUT = (
    "tcri_nsclc_antigen_cell_type_context.png"
)
TCRI_NSCLC_MANA_VIRAL_DISTANCE_FIGURE_OUTPUT = "tcri_nsclc_mana_viral_distances.png"
TCRI_NSCLC_MANA_VIRAL_DISTANCE_NULL_FIGURE_OUTPUT = (
    "tcri_nsclc_mana_viral_distance_null.png"
)
TCRI_NSCLC_PUBLIC_VIRAL_OVERLAY_FIGURE_OUTPUT = "tcri_nsclc_public_viral_overlay.png"
TCRI_ALL_CELL_PUBLIC_VIRAL_PREPOST_FIGURE_OUTPUT = (
    "tcri_all_cell_public_viral_prepost.png"
)
TCRI_ALL_CELL_RAREFIED_PREPOST_FIGURE_OUTPUT = (
    "tcri_all_cell_rarefied_prepost.png"
)

TIER_COLORS = {
    "exact_vj_reuse": "#238b45",
    "high": "#2c7fb8",
    "medium": "#756bb1",
    "low": "#969696",
    "deprioritize_public_cmv": "#e6550d",
}

DECOY_SIGNAL_ORDER = {
    "all_observed_beat_decoys": 0,
    "some_observed_decoy_ge": 1,
    "decoys_only": 2,
    "not_tested": 3,
}

CLINICAL_SIGNAL_FEATURE_ORDER = (
    "any_blood",
    "survivor_blood",
    "previvor_blood",
    "adca_or_ta",
    "mmrd_crc",
    "dual_reactive",
)

Color = Union[str, list[str]]


def build_report_figures(
    positive_clones: pd.DataFrame,
    positive_viral_species: pd.DataFrame,
    baseline_leaderboard: pd.DataFrame,
) -> dict[str, Figure]:
    """Build all report figures."""
    return {
        "positive_clones": plot_positive_clones(positive_clones),
        "positive_viral_species": plot_positive_viral_species(positive_viral_species),
        "baseline_leaderboard": plot_baseline_leaderboard(baseline_leaderboard),
    }


def build_literature_case_figures(
    known_crossreactive_pairs: pd.DataFrame,
) -> dict[str, Figure]:
    """Build figures for hand-curated literature cross-reactivity cases."""
    return {
        "known_crossreactive_pairs": plot_known_crossreactive_pair_scores(
            known_crossreactive_pairs
        ),
    }


def build_neighbor_figures(
    neighbor_clone_summary: pd.DataFrame,
    neighbor_viral_species_summary: pd.DataFrame,
) -> dict[str, Figure]:
    """Build figures for LS-vs-viral nearest-neighbor report tables."""
    return {
        "neighbor_clone_cdr3b": plot_neighbor_clone_cdr3b(neighbor_clone_summary),
        "neighbor_viral_species": plot_neighbor_viral_species(neighbor_viral_species_summary),
    }


def build_candidate_figures(
    candidate_shortlist: pd.DataFrame,
) -> dict[str, Figure]:
    """Build figures for LS-vs-viral candidate shortlist rows."""
    return {
        "candidate_shortlist": plot_candidate_shortlist(candidate_shortlist),
    }


def build_clinical_figures(
    clinical_clone_summary: pd.DataFrame,
) -> dict[str, Figure]:
    """Build figures for LS-vs-viral candidate clinical overlap rows."""
    return {
        "clinical_clone_overlap": plot_clinical_clone_overlap(clinical_clone_summary),
    }


def build_model_input_figures(
    model_input_summary: pd.DataFrame,
) -> dict[str, Figure]:
    """Build figures for LS-vs-viral TCR-pMHC model inputs."""
    return {
        "model_input_status": plot_model_input_status(model_input_summary),
    }


def save_report_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save report figures and return their output paths."""
    return _save_figures(figures, FIGURE_OUTPUTS, out_dir, dpi)


def save_literature_case_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save literature case figures and return their output paths."""
    return _save_figures(figures, LITERATURE_FIGURE_OUTPUTS, out_dir, dpi)


def save_neighbor_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save nearest-neighbor figures and return their output paths."""
    return _save_figures(figures, NEIGHBOR_FIGURE_OUTPUTS, out_dir, dpi)


def save_candidate_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save candidate-shortlist figures and return their output paths."""
    return _save_figures(figures, CANDIDATE_FIGURE_OUTPUTS, out_dir, dpi)


def save_clinical_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save clinical-overlap figures and return their output paths."""
    return _save_figures(figures, CLINICAL_FIGURE_OUTPUTS, out_dir, dpi)


def save_model_input_figures(
    figures: dict[str, Figure],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    """Save model-input figures and return their output paths."""
    return _save_figures(figures, MODEL_INPUT_FIGURE_OUTPUTS, out_dir, dpi)


def plot_candidate_shortlist(candidate_shortlist: pd.DataFrame) -> Figure:
    """Plot the ranked LS-vs-viral candidate shortlist."""
    plot_df = candidate_shortlist.sort_values(
        [
            "triage_score",
            "best_cdr3b_edit_similarity",
            "best_peptide_edit_similarity",
            "candidate_id",
        ],
        ascending=[True, True, True, False],
    )
    labels = [
        f"{_clone_label(row.ls_clone_id)}\n{row.viral_antigen_species} {row.viral_epitope}"
        for row in plot_df.itertuples()
    ]
    scores = plot_df["triage_score"].astype(float).tolist()
    colors = [TIER_COLORS.get(str(row.candidate_tier), "#969696") for row in plot_df.itertuples()]

    figure_height = max(4.2, 0.55 * len(labels) + 1.7)
    xmax = max(6, int(plot_df["triage_score"].max()) + 2)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    figure, axis = plt.subplots(figsize=(8.2, figure_height), layout="constrained")
    axis.barh(range(len(scores)), scores, color=colors, height=0.62)

    axis.set_yticks(range(len(labels)), labels=labels)
    axis.set_xlim(0, xmax)
    axis.set_xlabel("Candidate triage score")
    axis.set_title("LS-vs-viral TCR candidate shortlist", pad=12, weight="bold")
    axis.grid(axis="x", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    for index, row in enumerate(plot_df.itertuples()):
        score = float(row.triage_score)
        axis.text(
            score + xmax * 0.02,
            index,
            f"{int(score)}",
            va="center",
            ha="left",
            fontsize=9,
        )
        if _truthy(row.exact_cdr3b_reuse):
            axis.scatter(
                0.55,
                index,
                marker="D",
                s=30,
                facecolors="white",
                edgecolors="#252525",
                linewidths=0.8,
                zorder=3,
            )

    axis.legend(
        handles=[Patch(facecolor=color, label=tier) for tier, color in TIER_COLORS.items()]
        + [
            Line2D(
                [0],
                [0],
                marker="D",
                color="none",
                label="exact_cdr3b_reuse",
                markerfacecolor="white",
                markeredgecolor="#252525",
                markersize=6,
            )
        ],
        loc="lower right",
        frameon=False,
        fontsize=8,
    )

    return figure


def plot_clinical_clone_overlap(clinical_clone_summary: pd.DataFrame) -> Figure:
    """Plot LS clinical overlap counts for exact and near-only viral candidates."""
    plot_df = clinical_clone_summary.copy()
    plot_df["_best_candidate_rank"] = pd.to_numeric(
        plot_df["best_candidate_rank"],
        errors="coerce",
    ).fillna(999)
    plot_df = plot_df.sort_values(
        ["has_exact_cdr3b_reuse", "_best_candidate_rank", "ls_clone_id"],
        ascending=[False, True, True],
    )

    survivor = pd.to_numeric(plot_df["survivor_blood_count"]).fillna(0)
    previvor = pd.to_numeric(plot_df["previvor_blood_count"]).fillna(0)
    ta = pd.to_numeric(plot_df["premalignant_ta_count"]).fillna(0)
    adca = pd.to_numeric(plot_df["tumor_adca_count"]).fillna(0)
    totals = survivor + previvor + ta + adca
    labels = [_clinical_clone_label(row) for row in plot_df.itertuples()]
    xmax = max(3.0, float(totals.max()) + 2.4)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    figure_height = max(4.0, 0.62 * len(plot_df) + 1.6)
    figure, axis = plt.subplots(figsize=(8.4, figure_height), layout="constrained")
    positions = range(len(plot_df))

    axis.barh(positions, survivor, color="#2c7fb8", height=0.62, label="survivor blood")
    axis.barh(
        positions,
        previvor,
        left=survivor,
        color="#7fcdbb",
        height=0.62,
        label="previvor blood",
    )
    axis.barh(
        positions,
        ta,
        left=survivor + previvor,
        color="#fdae6b",
        height=0.62,
        label="TA",
    )
    axis.barh(
        positions,
        adca,
        left=survivor + previvor + ta,
        color="#de2d26",
        height=0.62,
        label="ADCA",
    )

    for index, row in enumerate(plot_df.itertuples()):
        total = float(totals.iloc[index])
        if total > 0:
            axis.text(
                total + xmax * 0.015,
                index,
                f"{int(total)}",
                va="center",
                ha="left",
                fontsize=9,
            )
        if _truthy(row.has_exact_cdr3b_reuse):
            axis.scatter(
                total + 0.72,
                index,
                marker="D",
                s=34,
                facecolors="white",
                edgecolors="#252525",
                linewidths=0.9,
                zorder=3,
            )
        if _truthy(row.mmrd_crc_associated):
            axis.scatter(
                total + 1.15,
                index,
                marker="*",
                s=74,
                facecolors="#f03b20",
                edgecolors="#252525",
                linewidths=0.55,
                zorder=3,
            )

    axis.set_yticks(positions, labels=labels)
    axis.invert_yaxis()
    axis.set_xlim(0, xmax)
    axis.set_xlabel("Aggregate Table S7 blood / tissue overlap count")
    axis.set_title("Clinical context for LS-vs-viral TCR candidates", pad=12, weight="bold")
    axis.grid(axis="x", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    axis.legend(
        handles=[
            Patch(facecolor="#2c7fb8", label="survivor blood"),
            Patch(facecolor="#7fcdbb", label="previvor blood"),
            Patch(facecolor="#fdae6b", label="TA"),
            Patch(facecolor="#de2d26", label="ADCA"),
            Line2D(
                [0],
                [0],
                marker="D",
                color="none",
                label="exact CDR3-beta reuse",
                markerfacecolor="white",
                markeredgecolor="#252525",
                markersize=6,
            ),
            Line2D(
                [0],
                [0],
                marker="*",
                color="none",
                label="MMRd CRC-associated",
                markerfacecolor="#f03b20",
                markeredgecolor="#252525",
                markersize=9,
            ),
        ],
        loc="upper right",
        bbox_to_anchor=(1, 1.12),
        frameon=False,
        ncols=3,
        fontsize=8,
    )

    return figure


def plot_model_input_status(model_input_summary: pd.DataFrame) -> Figure:
    """Plot ready versus blocked TCR-pMHC model inputs."""
    plot_df = (
        model_input_summary.pivot_table(
            index="target_context",
            columns="model_input_status",
            values="model_count",
            aggfunc="sum",
            fill_value=0,
        )
        .reindex(["ls", "viral"])
        .fillna(0)
    )
    labels = ["LS-side models", "Viral-side models"]
    ready_counts = plot_df.get("ready", pd.Series(0, index=plot_df.index)).tolist()
    missing_counts = plot_df.get(
        "missing_inputs",
        pd.Series(0, index=plot_df.index),
    ).tolist()
    totals = [ready + missing for ready, missing in zip(ready_counts, missing_counts)]
    xmax = max(4, max(totals) + 2)

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7.2, 3.2), layout="constrained")
    positions = range(len(labels))
    axis.barh(
        positions,
        ready_counts,
        color="#238b45",
        height=0.62,
        label="ready",
    )
    axis.barh(
        positions,
        missing_counts,
        left=ready_counts,
        color="#e6550d",
        height=0.62,
        label="missing inputs",
    )

    axis.set_yticks(positions, labels=labels)
    axis.set_xlim(0, xmax)
    axis.set_xlabel("Planned TCR-pMHC models")
    axis.set_title("Structure model input readiness", pad=12, weight="bold")
    axis.grid(axis="x", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        loc="upper right",
        bbox_to_anchor=(1, 1.14),
        frameon=False,
        ncols=2,
    )

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    for index, (ready, missing, total) in enumerate(zip(ready_counts, missing_counts, totals)):
        if ready:
            axis.text(
                ready / 2,
                index,
                f"{int(ready)} ready",
                va="center",
                ha="center",
                fontsize=9,
                color="white",
                weight="bold",
            )
        if missing:
            axis.text(
                ready + missing / 2,
                index,
                f"{int(missing)} missing",
                va="center",
                ha="center",
                fontsize=9,
                color="white",
                weight="bold",
            )
        axis.text(
            total + xmax * 0.02,
            index,
            f"{int(total)}",
            va="center",
            ha="left",
            fontsize=9,
        )

    return figure


def plot_neighbor_clone_cdr3b(neighbor_clone_summary: pd.DataFrame) -> Figure:
    """Plot best viral CDR3-beta edit similarity by LS clone."""
    plot_df = neighbor_clone_summary.sort_values(
        ["best_cdr3b_edit_similarity", "ls_clone_id"],
        ascending=[True, False],
    )
    labels = [
        f"{row.ls_epitope}\n{row.ls_hla}\n{row.ls_clone_id.rsplit(':', 1)[-1]}"
        for row in plot_df.itertuples()
    ]

    return _barh(
        values=plot_df["best_cdr3b_edit_similarity"].astype(float).tolist(),
        labels=labels,
        color="#3182bd",
        xlabel="Best viral CDR3-beta edit similarity",
        title="Nearest HLA-matched viral neighbors by LS clone",
        annotate=lambda value: f"{value:.3f}",
        xmax=1.05,
    )


def plot_neighbor_viral_species(
    neighbor_viral_species_summary: pd.DataFrame,
) -> Figure:
    """Plot viral species counts in nearest-neighbor rows."""
    plot_df = neighbor_viral_species_summary.sort_values(
        ["neighbor_count", "unique_ls_clones", "viral_antigen_species"],
        ascending=[True, True, False],
    )

    return _barh(
        values=plot_df["neighbor_count"].astype(float).tolist(),
        labels=plot_df["viral_antigen_species"].tolist(),
        color="#74a9cf",
        xlabel="Nearest-neighbor rows",
        title="Viral species in HLA-matched near-neighbor scan",
        annotate=lambda value: f"{int(value)}",
        xmax=max(3, int(plot_df["neighbor_count"].max()) + 1),
    )


def plot_known_crossreactive_pair_scores(
    known_crossreactive_pairs: pd.DataFrame,
) -> Figure:
    """Plot peptide edit similarity for curated cross-reactivity cases."""
    plot_df = known_crossreactive_pairs.sort_values(
        ["label", "peptide_edit_similarity", "pair_id"],
        ascending=[True, True, True],
    )
    labels = [f"{row.epitope_a} vs {row.epitope_b}\n{row.hla_a}" for row in plot_df.itertuples()]
    colors = ["#238b45" if int(row.label) == 1 else "#e6550d" for row in plot_df.itertuples()]

    figure = _barh(
        values=plot_df["peptide_edit_similarity"].astype(float).tolist(),
        labels=labels,
        color=colors,
        xlabel="Peptide edit similarity",
        title="Curated TCR literature anchor cases",
        annotate=lambda value: f"{value:.3f}",
        xmax=1.05,
    )

    from matplotlib.patches import Patch

    figure.axes[0].legend(
        handles=[
            Patch(facecolor="#238b45", label="Positive"),
            Patch(facecolor="#e6550d", label="Hard negative"),
        ],
        loc="lower right",
        frameon=False,
    )

    return figure


def plot_structure_decoy_clinical_context(context: pd.DataFrame) -> Figure:
    """Plot Boltz decoy-null calls beside LS clone clinical annotations."""
    if context.empty:
        raise ValueError("Cannot plot an empty Boltz decoy clinical table.")

    plot_df = context.sort_values("candidate_rank", ascending=False)
    count_columns = (
        ("survivor_blood_count", "Survivor\nblood"),
        ("previvor_blood_count", "Previvor\nblood"),
        ("tumor_adca_count", "Tumor\nADCA"),
        ("premalignant_ta_count", "Premalignant\nTA"),
    )
    bool_columns = (
        ("mmrd_crc_associated", "MMRd\nCRC"),
        ("is_public", "Public"),
    )
    labels = [_structure_clinical_label(row) for row in plot_df.to_dict("records")]

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure_height = max(4.6, 0.46 * len(plot_df) + 1.7)
    figure, axis = plt.subplots(figsize=(9.6, figure_height), layout="constrained")
    y_positions = range(len(plot_df))

    for y_position, row in zip(y_positions, plot_df.to_dict("records")):
        axis.scatter(
            0,
            y_position,
            s=235,
            marker="s",
            color=_structure_decoy_signal_color(row["boltz_decoy_signal"]),
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )
        observed = int(row["observed_decoy_group_count"])
        score = f"{int(row['observed_beat_all_decoy_count'])}/{observed}" if observed else "-"
        axis.text(
            0,
            y_position,
            score,
            ha="center",
            va="center",
            color="white" if observed else "#525252",
            fontsize=7.5,
            fontweight="bold",
            zorder=4,
        )

        for x_position, (column, _) in enumerate(count_columns, start=1):
            count = int(row[column])
            if count == 0:
                axis.scatter(
                    x_position,
                    y_position,
                    s=18,
                    color="#d9d9d9",
                    zorder=2,
                )
                continue

            axis.scatter(
                x_position,
                y_position,
                s=85 + count * 28,
                color="#2c7fb8",
                alpha=0.88,
                edgecolor="white",
                linewidth=0.7,
                zorder=3,
            )
            axis.text(
                x_position,
                y_position,
                str(count),
                ha="center",
                va="center",
                color="white",
                fontsize=8,
                fontweight="bold",
                zorder=4,
            )

        for offset, (column, _) in enumerate(bool_columns, start=1 + len(count_columns)):
            if _truthy(row[column]):
                axis.scatter(
                    offset,
                    y_position,
                    s=95,
                    marker="D",
                    color="#756bb1",
                    edgecolor="white",
                    linewidth=0.7,
                    zorder=3,
                )
            else:
                axis.scatter(offset, y_position, s=18, color="#d9d9d9", zorder=2)

    axis.set_yticks(list(y_positions), labels=labels)
    axis.set_xticks(
        range(1 + len(count_columns) + len(bool_columns)),
        labels=[
            "Boltz\nnull",
            *[label for _, label in count_columns],
            *[label for _, label in bool_columns],
        ],
    )
    axis.tick_params(axis="x", length=0)
    axis.tick_params(axis="y", length=0)
    axis.set_xlim(-0.6, len(count_columns) + len(bool_columns) + 0.6)
    axis.set_title(
        "Boltz decoy specificity with LS clinical context",
        pad=12,
        weight="bold",
    )

    for spine in axis.spines.values():
        spine.set_visible(False)

    axis.grid(axis="x", alpha=0.15, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#238b45",
                markeredgecolor="white",
                label="observed beats decoys",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#cb181d",
                markeredgecolor="white",
                label="decoy >= observed",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#bdbdbd",
                markeredgecolor="white",
                label="decoys only",
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0, -0.07),
        frameon=False,
        ncol=3,
        fontsize=8,
    )

    return figure


def plot_structure_decoy_clone_clinical_context(context: pd.DataFrame) -> Figure:
    """Plot Boltz decoy-null calls once per LS clone."""
    if context.empty:
        raise ValueError("Cannot plot an empty Boltz decoy clone clinical table.")

    plot_df = context.copy()
    plot_df["_decoy_signal_order"] = (
        plot_df["boltz_decoy_signal"].map(DECOY_SIGNAL_ORDER).fillna(99)
    )
    plot_df["_best_decoy_rank"] = pd.to_numeric(
        plot_df["best_decoy_candidate_rank"],
        errors="coerce",
    ).fillna(999)
    plot_df["_best_candidate_rank"] = pd.to_numeric(
        plot_df["best_candidate_rank"],
        errors="coerce",
    ).fillna(999)
    plot_df = plot_df.sort_values(
        [
            "_decoy_signal_order",
            "_best_decoy_rank",
            "_best_candidate_rank",
            "ls_clone_id",
        ]
    )

    count_columns = (
        ("survivor_blood_count", "Survivor\nblood"),
        ("previvor_blood_count", "Previvor\nblood"),
        ("tumor_adca_count", "Tumor\nADCA"),
        ("premalignant_ta_count", "Premalignant\nTA"),
    )
    bool_columns = (
        ("has_exact_cdr3b_reuse", "Exact\nviral"),
        ("mmrd_crc_associated", "MMRd\nCRC"),
        ("is_public", "Public"),
    )
    labels = [_structure_decoy_clone_label(row) for row in plot_df.to_dict("records")]

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure_height = max(4.8, 0.52 * len(plot_df) + 1.9)
    figure, axis = plt.subplots(figsize=(10.2, figure_height), layout="constrained")
    y_positions = range(len(plot_df))

    for y_position, row in zip(y_positions, plot_df.to_dict("records")):
        signal = row["boltz_decoy_signal"]
        decoy_candidates = int(row["decoy_candidate_count"])
        observed = int(row["observed_decoy_candidate_count"])
        score = (
            f"{int(row['beat_all_decoy_candidate_count'])}/{observed}"
            if observed
            else "-"
            if decoy_candidates
            else ""
        )
        axis.scatter(
            0,
            y_position,
            s=245,
            marker="s",
            color=_structure_decoy_signal_color(signal),
            edgecolor="white" if decoy_candidates else "#bdbdbd",
            linewidth=0.8,
            zorder=3,
        )
        axis.text(
            0,
            y_position,
            score,
            ha="center",
            va="center",
            color="white" if observed else "#525252",
            fontsize=7.5,
            fontweight="bold",
            zorder=4,
        )

        for x_position, (column, _) in enumerate(count_columns, start=1):
            count = int(row[column])
            if count == 0:
                axis.scatter(
                    x_position,
                    y_position,
                    s=18,
                    color="#d9d9d9",
                    zorder=2,
                )
                continue

            axis.scatter(
                x_position,
                y_position,
                s=85 + count * 28,
                color="#2c7fb8",
                alpha=0.88,
                edgecolor="white",
                linewidth=0.7,
                zorder=3,
            )
            axis.text(
                x_position,
                y_position,
                str(count),
                ha="center",
                va="center",
                color="white",
                fontsize=8,
                fontweight="bold",
                zorder=4,
            )

        bool_start = 1 + len(count_columns)
        for offset, (column, _) in enumerate(bool_columns, start=bool_start):
            if _truthy(row[column]):
                axis.scatter(
                    offset,
                    y_position,
                    s=95,
                    marker="D",
                    color="#756bb1",
                    edgecolor="white",
                    linewidth=0.7,
                    zorder=3,
                )
            else:
                axis.scatter(offset, y_position, s=18, color="#d9d9d9", zorder=2)

    axis.set_yticks(list(y_positions), labels=labels)
    axis.set_xticks(
        range(1 + len(count_columns) + len(bool_columns)),
        labels=[
            "Boltz\nnull",
            *[label for _, label in count_columns],
            *[label for _, label in bool_columns],
        ],
    )
    axis.invert_yaxis()
    axis.tick_params(axis="x", length=0)
    axis.tick_params(axis="y", length=0)
    axis.set_xlim(-0.6, len(count_columns) + len(bool_columns) + 0.6)
    axis.set_title(
        "Clone-level Boltz decoy specificity with LS clinical context",
        pad=12,
        weight="bold",
    )

    for spine in axis.spines.values():
        spine.set_visible(False)

    axis.grid(axis="x", alpha=0.15, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#238b45",
                markeredgecolor="white",
                label="any observed candidate beats decoys",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#cb181d",
                markeredgecolor="white",
                label="observed candidate has decoy >= observed",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#bdbdbd",
                markeredgecolor="white",
                label="decoys only",
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                linestyle="",
                markerfacecolor="#f0f0f0",
                markeredgecolor="#bdbdbd",
                label="not tested",
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0, -0.07),
        frameon=False,
        ncol=2,
        fontsize=8,
    )

    return figure


def plot_structure_decoy_clone_decisions(decisions: pd.DataFrame) -> Figure:
    """Plot compact clone-level LS Boltz support calls."""
    if decisions.empty:
        raise ValueError("Cannot plot an empty Boltz clone decision table.")

    order = (
        "observed_beats_decoys",
        "observed_contested",
        "decoys_only",
        "not_tested",
    )
    labels = {
        "observed_beats_decoys": "Observed beats\nwrong pMHC",
        "observed_contested": "Observed but\ncontested",
        "decoys_only": "Decoys only",
        "not_tested": "Not tested",
    }
    colors = {
        "observed_beats_decoys": "#238b45",
        "observed_contested": "#cb181d",
        "decoys_only": "#bdbdbd",
        "not_tested": "#f0f0f0",
    }
    counts = decisions["support_call"].value_counts().reindex(order, fill_value=0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(6.4, 3.6), layout="constrained")
    positions = list(range(len(order)))
    axis.barh(
        positions,
        counts.tolist(),
        color=[colors[call] for call in order],
        edgecolor=["none", "none", "none", "#bdbdbd"],
        linewidth=0.8,
        height=0.62,
    )
    for position, count in zip(positions, counts.tolist()):
        axis.text(
            count + 0.08,
            position,
            str(int(count)),
            va="center",
            ha="left",
            fontsize=10,
            fontweight="bold",
        )

    axis.set_yticks(positions, labels=[labels[call] for call in order])
    axis.invert_yaxis()
    axis.set_xlim(0, max(float(counts.max()) + 0.8, 1.0))
    axis.set_xlabel("LS clones")
    axis.set_title(
        "Unified LS clone structural support",
        weight="bold",
        pad=10,
    )
    axis.grid(axis="x", alpha=0.16, linewidth=0.8)
    axis.set_axisbelow(True)
    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)
    axis.tick_params(axis="y", length=0)

    return figure


def plot_clinical_source_enrichment(enrichment: pd.DataFrame) -> Figure:
    """Plot blood/tissue source skew across clinical TCR subsets."""
    if enrichment.empty:
        raise ValueError("Cannot plot an empty clinical source-enrichment table.")

    plot_df = enrichment.iloc[::-1].copy()
    labels = plot_df["group_label"].tolist()
    blood_fractions = pd.to_numeric(
        plot_df["blood_fraction"],
        errors="coerce",
    ).fillna(0)
    background = float(enrichment.iloc[0]["recurrent_background_blood_fraction"])

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.2, 0.48 * len(plot_df) + 1.6)
    figure, axis = plt.subplots(figsize=(8.2, figure_height), layout="constrained")
    positions = range(len(plot_df))

    axis.barh(
        positions,
        blood_fractions,
        color=[
            "#756bb1" if row.group_id != "all_recurrent_clonotypes" else "#2c7fb8"
            for row in plot_df.itertuples()
        ],
        height=0.62,
    )
    axis.axvline(
        background,
        color="#252525",
        linestyle="--",
        linewidth=1,
        alpha=0.8,
    )

    for index, row in enumerate(plot_df.itertuples()):
        blood = int(row.blood_count_sum)
        tissue = int(row.tissue_count_sum)
        value = float(row.blood_fraction)
        axis.text(
            min(value + 0.02, 0.99),
            index,
            f"{blood}/{tissue}",
            va="center",
            ha="left" if value < 0.92 else "right",
            fontsize=8.5,
            color="#252525",
        )

    axis.set_yticks(positions, labels=labels)
    axis.set_xlim(0, 1.05)
    axis.set_xlabel("Blood fraction of blood + tissue overlap counts")
    axis.set_title("Clinical source skew versus all recurrent LS TCRs", pad=12, weight="bold")
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_feature_enrichment(enrichment: pd.DataFrame) -> Figure:
    """Plot feature fractions for recurrent LS TCRs with or without viral neighbors."""
    if enrichment.empty:
        raise ValueError("Cannot plot an empty recurrent viral-neighbor table.")

    plot_df = enrichment.iloc[::-1].copy()
    viral_fraction = pd.to_numeric(
        plot_df["viral_neighbor_fraction"],
        errors="coerce",
    ).fillna(0)
    non_neighbor_fraction = pd.to_numeric(
        plot_df["non_neighbor_fraction"],
        errors="coerce",
    ).fillna(0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(4.0, 0.48 * len(plot_df) + 1.5)
    figure, axis = plt.subplots(figsize=(8.4, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))
    bar_height = 0.34

    axis.barh(
        [position + bar_height / 2 for position in positions],
        non_neighbor_fraction,
        height=bar_height,
        color="#bdbdbd",
        label="no viral neighbor",
    )
    axis.barh(
        [position - bar_height / 2 for position in positions],
        viral_fraction,
        height=bar_height,
        color="#2c7fb8",
        label="exact/near viral neighbor",
    )

    for index, row in enumerate(plot_df.itertuples()):
        viral_label = f"{int(row.viral_neighbor_positive)}/{int(row.viral_neighbor_total)}"
        non_neighbor_label = f"{int(row.non_neighbor_positive)}/{int(row.non_neighbor_total)}"
        axis.text(
            min(float(row.viral_neighbor_fraction) + 0.02, 0.99),
            index - bar_height / 2,
            viral_label,
            va="center",
            ha="left",
            fontsize=8,
        )
        axis.text(
            min(float(row.non_neighbor_fraction) + 0.02, 0.99),
            index + bar_height / 2,
            non_neighbor_label,
            va="center",
            ha="left",
            fontsize=8,
        )

    axis.set_yticks(positions, labels=plot_df["feature_label"].tolist())
    axis.set_xlim(0, 1.05)
    axis.set_xlabel("Fraction of HLA-typed recurrent LS clonotypes")
    axis.set_title(
        "Broad recurrent LS viral neighbors versus background",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower right", frameon=False)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_stratified_null(
    null: pd.DataFrame,
    title: str = "Viral-neighbor signal after HLA, length, and publicness matching",
    observed_label: str = "observed viral-neighbor rows",
    xlabel: str = "Fraction among exact/near viral-neighbor LS rows",
) -> Figure:
    """Plot observed feature fractions against a matched viral-neighbor null."""
    if null.empty:
        raise ValueError("Cannot plot an empty recurrent viral-neighbor null table.")

    plot_df = null.iloc[::-1].copy()
    observed = pd.to_numeric(plot_df["observed_fraction"], errors="coerce").fillna(0)
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).fillna(1)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce").fillna(0) / viral_total
    )
    null_p05 = pd.to_numeric(plot_df["null_p05_positive"], errors="coerce").fillna(0) / viral_total
    null_p95 = pd.to_numeric(plot_df["null_p95_positive"], errors="coerce").fillna(0) / viral_total

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.6, 0.5 * len(plot_df) + 1.6)
    figure, axis = plt.subplots(figsize=(8.4, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#9e9e9e",
        linewidth=5,
        alpha=0.7,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#2c7fb8",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label=observed_label,
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    axis.set_yticks(positions, labels=plot_df["feature_label"].tolist())
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel(xlabel)
    axis.set_title(title, pad=12, weight="bold")
    axis.legend(loc="lower right", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_state_enrichment(
    cell_enrichment: pd.DataFrame,
    clonotype_enrichment: pd.DataFrame,
) -> Figure:
    """Plot Duzagac state odds ratios before and after clonotype collapse."""
    if cell_enrichment.empty or clonotype_enrichment.empty:
        raise ValueError("Cannot plot empty Duzagac state-enrichment tables.")

    cells = cell_enrichment.rename(
        columns={
            "cell_state": "cell_state",
            "viral_neighbor_state_cells": "cell_viral_count",
            "other_recurrent_state_cells": "cell_other_count",
            "log2_pseudocount_odds_ratio": "cell_log2_odds_ratio",
        }
    ).loc[
        :,
        [
            "cell_state",
            "cell_viral_count",
            "cell_other_count",
            "cell_log2_odds_ratio",
        ],
    ]
    clonotypes = clonotype_enrichment.rename(
        columns={
            "dominant_cell_state": "cell_state",
            "viral_neighbor_state_clonotypes": "clonotype_viral_count",
            "other_recurrent_state_clonotypes": "clonotype_other_count",
            "log2_pseudocount_odds_ratio": "clonotype_log2_odds_ratio",
        }
    ).loc[
        :,
        [
            "cell_state",
            "clonotype_viral_count",
            "clonotype_other_count",
            "clonotype_log2_odds_ratio",
        ],
    ]
    plot_df = cells.merge(clonotypes, on="cell_state", how="outer").fillna(0)
    for column in (
        "cell_log2_odds_ratio",
        "clonotype_log2_odds_ratio",
        "cell_viral_count",
        "cell_other_count",
        "clonotype_viral_count",
        "clonotype_other_count",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
    plot_df = plot_df.sort_values(
        ["clonotype_log2_odds_ratio", "cell_log2_odds_ratio", "cell_state"],
        ascending=[True, True, True],
    ).reset_index(drop=True)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(
        figsize=(8.4, max(4.2, 0.48 * len(plot_df) + 1.4)),
        layout="constrained",
    )
    positions = list(range(len(plot_df)))
    bar_height = 0.34

    axis.barh(
        [position + bar_height / 2 for position in positions],
        plot_df["cell_log2_odds_ratio"],
        height=bar_height,
        color="#bdbdbd",
        label="cell count",
    )
    axis.barh(
        [position - bar_height / 2 for position in positions],
        plot_df["clonotype_log2_odds_ratio"],
        height=bar_height,
        color="#238b45",
        label="clonotype count",
    )

    max_abs = max(
        0.4,
        float(plot_df[["cell_log2_odds_ratio", "clonotype_log2_odds_ratio"]].abs().max().max()),
    )
    label_offset = 0.035 * max_abs
    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.cell_log2_odds_ratio)
            + label_offset * (1 if row.cell_log2_odds_ratio >= 0 else -1),
            index + bar_height / 2,
            f"{int(row.cell_viral_count)}/{int(row.cell_other_count)}",
            va="center",
            ha="left" if row.cell_log2_odds_ratio >= 0 else "right",
            fontsize=7.5,
            color="#525252",
        )
        axis.text(
            float(row.clonotype_log2_odds_ratio)
            + label_offset * (1 if row.clonotype_log2_odds_ratio >= 0 else -1),
            index - bar_height / 2,
            f"{int(row.clonotype_viral_count)}/{int(row.clonotype_other_count)}",
            va="center",
            ha="left" if row.clonotype_log2_odds_ratio >= 0 else "right",
            fontsize=7.5,
            color="#252525",
        )

    axis.axvline(0, color="#252525", linewidth=1)
    axis.set_yticks(positions, labels=plot_df["cell_state"].tolist())
    axis.set_xlim(-max_abs * 1.32, max_abs * 1.32)
    axis.set_xlabel("log2 odds ratio in viral-neighbor recurrent TCRs")
    axis.set_title(
        "Duzagac cell-state signal before and after clonotype collapse",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower right", frameon=False)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_antigen_pan_t_enrichment(enrichment: pd.DataFrame) -> Figure:
    """Plot Duzagac antigen-specific versus matched pan-T enrichment."""
    if enrichment.empty:
        raise ValueError("Cannot plot empty Duzagac antigen-vs-pan-T table.")

    plot_df = enrichment.copy()
    for column in (
        "log2_viral_neighbor_cell_odds_ratio",
        "log2_viral_neighbor_clonotype_odds_ratio",
        "antigen_viral_neighbor_cells",
        "pan_t_viral_neighbor_cells",
        "antigen_viral_neighbor_clonotypes",
        "pan_t_viral_neighbor_clonotypes",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
    plot_df = plot_df.loc[
        plot_df[
            [
                "antigen_viral_neighbor_cells",
                "pan_t_viral_neighbor_cells",
                "antigen_viral_neighbor_clonotypes",
                "pan_t_viral_neighbor_clonotypes",
            ]
        ]
        .sum(axis=1)
        .gt(0)
    ].copy()
    if "clonotype_comparison_powered" in plot_df.columns:
        plot_df = plot_df.loc[
            plot_df["clonotype_comparison_powered"]
            .map(str)
            .str.lower()
            .isin({"true", "1", "yes"})
        ].copy()
    if plot_df.empty:
        raise ValueError(
            "Cannot plot Duzagac antigen-vs-pan-T table with no powered hits."
        )

    plot_df["row_label"] = (
        plot_df["patient_id"].map(str)
        + " "
        + plot_df["ls_status"].map(str)
        + " "
        + plot_df["epitope_id"].map(str)
    )
    plot_df = plot_df.sort_values(
        [
            "log2_viral_neighbor_clonotype_odds_ratio",
            "log2_viral_neighbor_cell_odds_ratio",
            "row_label",
        ],
        ascending=[True, True, True],
    ).reset_index(drop=True)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(
        figsize=(8.8, max(3.8, 0.52 * len(plot_df) + 1.4)),
        layout="constrained",
    )
    positions = list(range(len(plot_df)))
    bar_height = 0.34

    axis.barh(
        [position + bar_height / 2 for position in positions],
        plot_df["log2_viral_neighbor_cell_odds_ratio"],
        height=bar_height,
        color="#bdbdbd",
        label="cells",
    )
    axis.barh(
        [position - bar_height / 2 for position in positions],
        plot_df["log2_viral_neighbor_clonotype_odds_ratio"],
        height=bar_height,
        color="#238b45",
        label="clonotypes",
    )

    max_abs = max(
        0.4,
        float(
            plot_df[
                [
                    "log2_viral_neighbor_cell_odds_ratio",
                    "log2_viral_neighbor_clonotype_odds_ratio",
                ]
            ]
            .abs()
            .max()
            .max()
        ),
    )
    label_offset = 0.035 * max_abs
    for index, row in enumerate(plot_df.itertuples()):
        cell_or = float(row.log2_viral_neighbor_cell_odds_ratio)
        clonotype_or = float(row.log2_viral_neighbor_clonotype_odds_ratio)
        axis.text(
            cell_or + label_offset * (1 if cell_or >= 0 else -1),
            index + bar_height / 2,
            f"{int(row.antigen_viral_neighbor_cells)}/{int(row.pan_t_viral_neighbor_cells)}",
            va="center",
            ha="left" if cell_or >= 0 else "right",
            fontsize=7.5,
            color="#525252",
        )
        axis.text(
            clonotype_or + label_offset * (1 if clonotype_or >= 0 else -1),
            index - bar_height / 2,
            (
                f"{int(row.antigen_viral_neighbor_clonotypes)}/"
                f"{int(row.pan_t_viral_neighbor_clonotypes)}"
            ),
            va="center",
            ha="left" if clonotype_or >= 0 else "right",
            fontsize=7.5,
            color="#252525",
        )

    axis.axvline(0, color="#252525", linewidth=1)
    axis.set_yticks(positions, labels=plot_df["row_label"].tolist())
    axis.set_xlim(-max_abs * 1.25, max_abs * 1.25)
    axis.set_xlabel("log2 odds ratio: antigen-specific well vs matched pan-T")
    axis.set_title(
        "Duzagac viral-neighbor enrichment is broader than cell expansion",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower right", frameon=False)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_antigen_beta_group_drivers(
    drivers: pd.DataFrame,
    max_groups_per_well: int = 12,
) -> Figure:
    """Plot beta-group driver dominance within each Duzagac antigen well."""
    if drivers.empty:
        raise ValueError("Cannot plot an empty Duzagac antigen driver table.")

    plot_df = drivers.copy()
    for column in (
        "antigen_match_cells",
        "pan_t_match_cells",
        "antigen_match_clonotypes",
        "antigen_unique_alpha_beta_count",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
    plot_df = plot_df.loc[plot_df["antigen_match_cells"].gt(0)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Duzagac antigen drivers with no antigen cells.")

    well_columns = ["patient_id", "ls_status", "epitope_id"]
    well_totals = (
        plot_df.groupby(well_columns, dropna=False)
        .agg(
            well_antigen_cells=("antigen_match_cells", "sum"),
            well_beta_groups=("beta_group_id", "nunique"),
        )
        .reset_index()
    )
    plot_df = plot_df.merge(well_totals, on=well_columns, how="left")
    plot_df["well_fraction"] = (
        plot_df["antigen_match_cells"] / plot_df["well_antigen_cells"]
    )
    plot_df = plot_df.sort_values(
        [*well_columns, "antigen_match_cells", "pan_t_match_cells", "beta_group_id"],
        ascending=[True, True, True, False, True, True],
    )
    plot_df["well_rank"] = plot_df.groupby(well_columns).cumcount() + 1
    plot_df = plot_df.loc[plot_df["well_rank"].le(max_groups_per_well)].copy()

    well_order = (
        plot_df.drop_duplicates(well_columns)
        .assign(
            well_label=lambda df: (
                df["patient_id"].map(str)
                + " "
                + df["epitope_id"].map(str)
                + "\n"
                + df["well_beta_groups"].map(lambda value: f"{int(value)} beta groups")
                + " | "
                + df["well_antigen_cells"].map(lambda value: f"{int(value):,} cells")
            )
        )
        .loc[:, [*well_columns, "well_label"]]
        .reset_index(drop=True)
    )
    well_order["well_y"] = range(len(well_order))
    plot_df = plot_df.merge(well_order, on=well_columns, how="left")
    plot_df["rank_offset"] = plot_df.groupby(well_columns)["well_rank"].transform(
        _rank_offsets
    )
    plot_df["species"] = (
        plot_df["best_viral_antigen_species"].fillna("").map(str).replace("", "Other")
    )
    color_lookup = _species_color_lookup(plot_df["species"])

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    max_cells_sqrt = max(1.0, float(plot_df["antigen_match_cells"].max() ** 0.5))
    figure, axis = plt.subplots(
        figsize=(9.4, max(4.2, 0.64 * len(well_order) + 1.8)),
        layout="constrained",
    )
    for species_name, species_group in plot_df.groupby("species", sort=True):
        axis.scatter(
            species_group["well_fraction"],
            species_group["well_y"] + species_group["rank_offset"],
            s=24 + 260 * (species_group["antigen_match_cells"] ** 0.5) / max_cells_sqrt,
            color=color_lookup[species_name],
            edgecolor="white",
            linewidth=0.7,
            alpha=0.92,
            label=species_name,
        )

    for row in plot_df.loc[plot_df["well_rank"].eq(1)].itertuples():
        axis.text(
            float(row.well_fraction) + 0.015,
            float(row.well_y) + float(row.rank_offset),
            str(row.cdr3b),
            va="center",
            ha="left",
            fontsize=7.5,
            color="#252525",
        )

    axis.set_yticks(well_order["well_y"], labels=well_order["well_label"], fontsize=8)
    axis.set_xlim(0, 1.23)
    axis.set_xlabel("Fraction of viral-neighbor antigen cells from one beta group")
    axis.set_title(
        "Duzagac antigen wells split into clone-dominated and distributed signals",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        title="nearest viral source",
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        frameon=False,
        fontsize=8,
        title_fontsize=8,
    )

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_antigen_beta_group_driver_states(
    driver_states: pd.DataFrame,
    max_rows: int = 12,
) -> Figure:
    """Plot Seurat state mixtures for the largest Duzagac beta drivers."""
    if driver_states.empty:
        raise ValueError("Cannot plot an empty Duzagac driver-state table.")

    plot_df = driver_states.copy()
    plot_df["antigen_match_cells"] = pd.to_numeric(
        plot_df["antigen_match_cells"],
        errors="coerce",
    ).fillna(0)
    plot_df = (
        plot_df.loc[plot_df["antigen_match_cells"].gt(0)]
        .sort_values("antigen_match_cells", ascending=False)
        .head(max_rows)
        .iloc[::-1]
        .reset_index(drop=True)
    )
    if plot_df.empty:
        raise ValueError("Cannot plot Duzagac driver states with no antigen cells.")

    plot_df["state_counts"] = plot_df["cell_state_counts"].map(_parse_state_counts)
    state_totals: dict[str, int] = {}
    for counts in plot_df["state_counts"]:
        for state, count in counts.items():
            state_totals[state] = state_totals.get(state, 0) + count
    state_order = sorted(state_totals, key=lambda state: (-state_totals[state], state))
    if not state_order:
        raise ValueError("Cannot plot Duzagac driver states with no joined states.")

    plot_df["driver_label"] = (
        plot_df["patient_id"].map(str)
        + " "
        + plot_df["epitope_id"].map(str)
        + "\n"
        + plot_df["cdr3b"].map(str)
    )
    colors = _state_color_lookup(state_order)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(
        figsize=(9.6, max(4.0, 0.47 * len(plot_df) + 1.5)),
        layout="constrained",
    )

    positions = list(range(len(plot_df)))
    for position, row in zip(positions, plot_df.itertuples()):
        total = max(1, sum(row.state_counts.values()))
        left = 0.0
        for state in state_order:
            fraction = row.state_counts.get(state, 0) / total
            if fraction == 0:
                continue

            axis.barh(
                position,
                fraction,
                left=left,
                height=0.72,
                color=colors[state],
                edgecolor="white",
                linewidth=0.6,
                label=state,
            )
            left += fraction

        axis.text(
            1.02,
            position,
            f"{int(row.antigen_match_cells):,} cells",
            va="center",
            ha="left",
            fontsize=7.5,
            color="#252525",
        )

    handles, labels = axis.get_legend_handles_labels()
    legend = dict(zip(labels, handles))
    axis.legend(
        legend.values(),
        legend.keys(),
        title="dominant states",
        loc="center left",
        bbox_to_anchor=(1.12, 0.5),
        frameon=False,
        fontsize=8,
        title_fontsize=8,
    )
    axis.set_yticks(positions, labels=plot_df["driver_label"].tolist(), fontsize=8)
    axis.set_xlim(0, 1.25)
    axis.set_xlabel("Fraction of cells in beta group")
    axis.set_title(
        "Single-cell states within the largest Duzagac viral-like beta drivers",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_antigen_beta_group_driver_state_enrichment(
    enrichment: pd.DataFrame,
    max_rows: int = 14,
) -> Figure:
    """Plot beta-driver dominant states against antigen-well backgrounds."""
    if enrichment.empty:
        raise ValueError("Cannot plot an empty Duzagac driver state-enrichment table.")

    plot_df = enrichment.copy()
    for column in (
        "antigen_match_cells",
        "driver_state_joined_cells",
        "background_state_joined_cells",
        "driver_dominant_state_cells",
        "background_dominant_state_cells",
        "driver_dominant_state_fraction",
        "background_dominant_state_fraction",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)
    plot_df = (
        plot_df.loc[plot_df["driver_state_joined_cells"].gt(0)]
        .sort_values("antigen_match_cells", ascending=False)
        .head(max_rows)
        .iloc[::-1]
        .reset_index(drop=True)
    )
    if plot_df.empty:
        raise ValueError("Cannot plot Duzagac driver states with no joined cells.")

    plot_df["plot_y"] = range(len(plot_df))
    plot_df["dominant_cell_state"] = plot_df["dominant_cell_state"].map(str)
    plot_df["driver_label"] = (
        plot_df["patient_id"].map(str)
        + " "
        + plot_df["epitope_id"].map(str)
        + "\n"
        + plot_df["cdr3b"].map(str)
    )
    state_order = sorted(plot_df["dominant_cell_state"].unique())
    colors = _state_color_lookup(state_order)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(
        figsize=(9.6, max(4.0, 0.55 * len(plot_df) + 1.5)),
        layout="constrained",
    )
    bar_height = 0.34
    axis.barh(
        plot_df["plot_y"] - bar_height / 2,
        plot_df["background_dominant_state_fraction"],
        height=bar_height,
        color="#d9d9d9",
        label="same well background",
    )
    for state, state_group in plot_df.groupby("dominant_cell_state", sort=True):
        axis.barh(
            state_group["plot_y"] + bar_height / 2,
            state_group["driver_dominant_state_fraction"],
            height=bar_height,
            color=colors[state],
            label=f"{state} beta driver",
        )

    for row in plot_df.itertuples():
        driver_fraction = float(row.driver_dominant_state_fraction)
        background_fraction = float(row.background_dominant_state_fraction)
        axis.text(
            driver_fraction + 0.018,
            float(row.plot_y) + bar_height / 2,
            f"{row.dominant_cell_state} {int(row.driver_dominant_state_cells)}/"
            f"{int(row.driver_state_joined_cells)}",
            va="center",
            ha="left",
            fontsize=7.5,
            color="#252525",
        )
        axis.text(
            background_fraction + 0.018,
            float(row.plot_y) - bar_height / 2,
            (
                f"{int(row.background_dominant_state_cells)}/"
                f"{int(row.background_state_joined_cells)}"
            ),
            va="center",
            ha="left",
            fontsize=7.5,
            color="#737373",
        )

    axis.set_yticks(plot_df["plot_y"], labels=plot_df["driver_label"], fontsize=8)
    axis.set_xlim(0, 1.24)
    axis.set_xlabel("Fraction of joined cells in driver-dominant state")
    axis.set_title(
        "Largest Duzagac beta drivers are state-skewed against their own wells",
        pad=12,
        weight="bold",
    )
    axis.legend(
        loc="center left",
        bbox_to_anchor=(1.01, 0.5),
        frameon=False,
        fontsize=8,
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_duzagac_antigen_beta_group_well_modes(well_modes: pd.DataFrame) -> Figure:
    """Plot antigen wells by beta-driver concentration and breadth."""
    if well_modes.empty:
        raise ValueError("Cannot plot an empty Duzagac well-mode table.")

    plot_df = well_modes.copy()
    for column in (
        "viral_like_antigen_cells",
        "dominant_beta_group_cell_fraction",
        "beta_group_effective_count",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
    plot_df = plot_df.loc[
        plot_df["viral_like_antigen_cells"].gt(0)
        & plot_df["beta_group_effective_count"].gt(0)
    ].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Duzagac well modes with no antigen cells.")

    plot_df["row_label"] = (
        plot_df["patient_id"].map(str) + " " + plot_df["epitope_id"].map(str)
    )
    colors = {
        "clone_dominated": "#e6550d",
        "distributed": "#238b45",
        "oligoclonal": "#2c7fb8",
    }

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7.8, 5.2), layout="constrained")
    max_cells = max(1.0, float(plot_df["viral_like_antigen_cells"].max()))
    for mode, group in plot_df.groupby("signal_mode", sort=True):
        axis.scatter(
            group["beta_group_effective_count"],
            group["dominant_beta_group_cell_fraction"],
            s=70 + 360 * group["viral_like_antigen_cells"] / max_cells,
            color=colors.get(str(mode), "#969696"),
            edgecolor="white",
            linewidth=0.8,
            alpha=0.92,
            label=str(mode).replace("_", " "),
        )

    for row in plot_df.itertuples():
        axis.text(
            float(row.beta_group_effective_count) * 1.1,
            float(row.dominant_beta_group_cell_fraction)
            + _well_mode_label_offset(
                plot_df,
                float(row.beta_group_effective_count),
                float(row.dominant_beta_group_cell_fraction),
            ),
            str(row.row_label),
            va="center",
            ha="left",
            fontsize=8,
        )

    axis.set_xscale("log")
    axis.set_xlim(0.75, max(220, float(plot_df["beta_group_effective_count"].max()) * 1.8))
    axis.set_ylim(0, 1.08)
    axis.set_xlabel("Effective viral-like beta groups")
    axis.set_ylabel("Fraction from top beta group")
    axis.set_title(
        "Duzagac antigen wells split into giant-clone and distributed modes",
        pad=12,
        weight="bold",
    )
    axis.legend(
        loc="lower left",
        frameon=False,
        fontsize=8,
    )
    axis.grid(alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_rcc_vaccine_viral_beta_summary(chain_summary: pd.DataFrame) -> Figure:
    """Plot RCC vaccine viral beta-chain status by patient and phenotype."""
    if chain_summary.empty:
        raise ValueError("Cannot plot an empty RCC vaccine viral beta-chain table.")

    status_order = ("exact", "one_edit", "none")
    status_labels = {
        "exact": "exact CDR3b reuse",
        "one_edit": "1-edit viral neighbor",
        "none": "no VDJdb neighbor",
    }
    status_colors = {
        "exact": "#238b45",
        "one_edit": "#2c7fb8",
        "none": "#d9d9d9",
    }

    plot_df = chain_summary.copy()
    for column in ("patient_id", "phenotype", "viral_beta_status"):
        plot_df[column] = plot_df[column].fillna("").astype(str).str.strip()
    plot_df["phenotype"] = plot_df["phenotype"].replace("", "Unresolved")
    plot_df["viral_beta_status"] = plot_df["viral_beta_status"].where(
        plot_df["viral_beta_status"].isin(status_order),
        "none",
    )

    counts = (
        plot_df.groupby(["patient_id", "phenotype", "viral_beta_status"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=status_order, fill_value=0)
        .reset_index()
    )
    counts = counts.assign(
        _patient_order=counts["patient_id"].map(_rcc_patient_sort_key),
        _phenotype_order=counts["phenotype"].map(_rcc_phenotype_sort_key),
    ).sort_values(["_patient_order", "_phenotype_order", "phenotype"])

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.2, 0.42 * len(counts) + 1.5)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")

    positions = list(range(len(counts)))
    left = pd.Series(0, index=counts.index, dtype=int)
    for status in status_order:
        width = counts[status].astype(int)
        axis.barh(
            positions,
            width,
            left=left,
            height=0.64,
            color=status_colors[status],
            label=status_labels[status],
        )
        for position, value, x_left in zip(positions, width, left):
            if value > 0:
                axis.text(
                    x_left + value / 2,
                    position,
                    str(value),
                    va="center",
                    ha="center",
                    fontsize=8,
                    color="white" if status != "none" else "#525252",
                    fontweight="bold",
                )
        left += width

    labels = [f"{row.patient_id} {row.phenotype}" for row in counts.itertuples()]
    axis.set_yticks(positions, labels=labels)
    axis.invert_yaxis()
    axis.set_xlim(0, max(5, int(left.max()) + 2))
    axis.set_xlabel("Braun RCC vaccine-expanded beta chains")
    axis.set_title(
        "Public viral beta-chain neighbors in RCC vaccine-expanded TCRs",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(loc="lower right", frameon=False, fontsize=8)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_hnscc_tg4050_exact_viral_report(report: pd.DataFrame) -> Figure:
    """Plot exact public viral beta-chain reuse by TG4050 pMHC tag."""
    if report.empty:
        raise ValueError("Cannot plot an empty TG4050 exact viral report.")

    plot_df = report.copy()
    for column in ("top_feature_name", "feature_class"):
        plot_df[column] = plot_df[column].fillna("").astype(str).str.strip()
    for column in (
        "exact_cdr3b_alpha_beta_count",
        "alpha_beta_count",
        "exact_cdr3b_alpha_beta_fraction",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)

    plot_df = (
        plot_df.assign(
            feature_order=plot_df["feature_class"]
            .map({"vaccine_neoantigen": 0, "viral_control": 1})
            .fillna(2)
        )
        .sort_values(
            [
                "feature_order",
                "exact_cdr3b_alpha_beta_fraction",
                "exact_cdr3b_alpha_beta_count",
                "top_feature_name",
            ],
            ascending=[True, True, True, False],
        )
        .reset_index(drop=True)
    )
    colors = plot_df["feature_class"].map(
        {
            "vaccine_neoantigen": "#238b45",
            "viral_control": "#737373",
        }
    ).fillna("#bdbdbd")

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.2, 0.38 * len(plot_df) + 1.5)
    figure, axis = plt.subplots(figsize=(7.5, figure_height), layout="constrained")

    positions = list(range(len(plot_df)))
    fractions = plot_df["exact_cdr3b_alpha_beta_fraction"] * 100
    axis.barh(
        positions,
        fractions,
        height=0.64,
        color=colors,
    )
    for position, row in zip(positions, plot_df.itertuples()):
        label = f"{int(row.exact_cdr3b_alpha_beta_count)}/{int(row.alpha_beta_count)}"
        x = float(row.exact_cdr3b_alpha_beta_fraction) * 100
        axis.text(
            x + 1.0,
            position,
            label,
            va="center",
            ha="left",
            fontsize=8,
            color="#252525",
        )

    axis.set_yticks(positions, labels=plot_df["top_feature_name"].tolist())
    axis.set_xlim(0, max(20, float(fractions.max()) + 8))
    axis.set_xlabel("Exact public viral beta reuse (% unique paired TCRs)")
    axis.set_title(
        "TG4050 exact public-viral beta reuse by pMHC tag",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    from matplotlib.patches import Patch

    axis.legend(
        handles=[
            Patch(color="#238b45", label="vaccine neoantigen tag"),
            Patch(color="#737373", label="viral-control tag"),
        ],
        loc="lower right",
        frameon=False,
        fontsize=8,
    )

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_pdac_vaccine_viral_trajectory(
    trajectory: pd.DataFrame,
    patient_id: str = "CTMS1",
) -> Figure:
    """Plot post-vaccine PDAC paired TCR recall and viral beta-neighbor status."""
    if trajectory.empty:
        raise ValueError("Cannot plot an empty PDAC vaccine viral trajectory table.")

    preexisting_order = ("preexisting", "not_seen_pre")
    viral_order = ("exact", "one_edit", "none")
    status_order = tuple(
        (preexisting_status, viral_status)
        for preexisting_status in preexisting_order
        for viral_status in viral_order
    )
    status_labels = {
        ("preexisting", "exact"): "pre-existing; exact viral beta",
        ("preexisting", "one_edit"): "pre-existing; 1-edit viral beta",
        ("preexisting", "none"): "pre-existing; no viral beta",
        ("not_seen_pre", "exact"): "not seen pre; exact viral beta",
        ("not_seen_pre", "one_edit"): "not seen pre; 1-edit viral beta",
        ("not_seen_pre", "none"): "not seen pre; no viral beta",
    }
    status_colors = {
        ("preexisting", "exact"): "#006d2c",
        ("preexisting", "one_edit"): "#08519c",
        ("preexisting", "none"): "#969696",
        ("not_seen_pre", "exact"): "#74c476",
        ("not_seen_pre", "one_edit"): "#6baed6",
        ("not_seen_pre", "none"): "#d9d9d9",
    }

    plot_df = trajectory.copy()
    for column in (
        "patient_id",
        "sample_accession",
        "timepoint",
        "preexisting_status",
        "viral_beta_status",
    ):
        plot_df[column] = plot_df[column].fillna("").astype(str).str.strip()
    plot_df["alpha_beta_count"] = pd.to_numeric(
        plot_df["alpha_beta_count"],
        errors="coerce",
    ).fillna(0)
    plot_df["preexisting_status"] = plot_df["preexisting_status"].where(
        plot_df["preexisting_status"].isin(preexisting_order),
        "not_seen_pre",
    )
    plot_df["viral_beta_status"] = plot_df["viral_beta_status"].where(
        plot_df["viral_beta_status"].isin(viral_order),
        "none",
    )
    plot_df = plot_df.loc[plot_df["patient_id"].eq(patient_id)]
    if plot_df.empty:
        raise ValueError(f"PDAC vaccine viral trajectory has no rows for {patient_id}.")

    sample_order = (
        plot_df.loc[:, ["sample_accession", "timepoint"]]
        .drop_duplicates()
        .sort_values(
            ["timepoint", "sample_accession"],
            key=_pdac_timepoint_sort_values,
        )
        .reset_index(drop=True)
    )
    count_lookup = (
        plot_df.groupby(
            [
                "sample_accession",
                "timepoint",
                "preexisting_status",
                "viral_beta_status",
            ],
            sort=False,
        )["alpha_beta_count"]
        .sum()
        .to_dict()
    )

    totals = []
    for sample in sample_order.itertuples(index=False):
        totals.append(
            sum(
                count_lookup.get(
                    (
                        sample.sample_accession,
                        sample.timepoint,
                        preexisting_status,
                        viral_status,
                    ),
                    0,
                )
                for preexisting_status, viral_status in status_order
            )
        )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(8.6, 4.4), layout="constrained")

    positions = list(range(len(sample_order)))
    bottom = pd.Series(0.0, index=sample_order.index)
    for preexisting_status, viral_status in status_order:
        height = []
        for sample, total in zip(sample_order.itertuples(index=False), totals):
            count = count_lookup.get(
                (
                    sample.sample_accession,
                    sample.timepoint,
                    preexisting_status,
                    viral_status,
                ),
                0,
            )
            height.append(float(count) / float(total) if total else 0.0)

        axis.bar(
            positions,
            height,
            bottom=bottom,
            width=0.7,
            color=status_colors[(preexisting_status, viral_status)],
            label=status_labels[(preexisting_status, viral_status)],
        )
        bottom += pd.Series(height, index=sample_order.index)

    axis.set_xticks(positions, labels=sample_order["timepoint"], rotation=35, ha="right")
    axis.set_ylim(0, 1)
    axis.set_ylabel("Fraction of unique post-vaccine paired alpha-beta TCRs")
    axis.set_title(
        f"{patient_id} exact pre-vaccine TCR recall and viral beta-neighbor status",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="y", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        frameon=False,
        fontsize=8,
    )

    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_soton_dmmr_crc_overlap(overlap: pd.DataFrame) -> Figure:
    """Plot SOTON dMMR CRC exact recurrent LS beta-chain hits by tissue type."""
    if overlap.empty:
        raise ValueError("Cannot plot an empty SOTON dMMR CRC overlap table.")

    sample_type_order = {"normal": 0, "tumor": 1}
    plot_df = overlap.copy()
    plot_df["_sample_type_order"] = (
        plot_df["sample_type"].map(sample_type_order).fillna(99).astype(int)
    )
    plot_df = plot_df.sort_values(
        ["_sample_type_order", "productive_frequency", "epitope_id"],
        ascending=[True, False, True],
    ).reset_index(drop=True)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    colors = {"normal": "#2c7fb8", "tumor": "#e6550d"}
    x_positions = [sample_type_order.get(str(row.sample_type), 99) for row in plot_df.itertuples()]
    y_values = (
        pd.to_numeric(plot_df["productive_frequency"], errors="coerce")
        .fillna(0)
        .clip(lower=1e-6)
    )
    sizes = (pd.to_numeric(plot_df["templates"], errors="coerce").fillna(0) * 16 + 80).tolist()

    figure, axis = plt.subplots(figsize=(6.6, 4.4), layout="constrained")
    axis.scatter(
        x_positions,
        y_values * 100,
        s=sizes,
        color=[colors.get(str(row.sample_type), "#737373") for row in plot_df.itertuples()],
        edgecolor="white",
        linewidth=1,
        zorder=3,
    )

    for x_position, row in zip(x_positions, plot_df.itertuples()):
        viral = str(row.best_viral_antigen_species) or "viral"
        label_y_offset = -18 if x_position == 0 else 18
        axis.annotate(
            f"{row.epitope_id} / {viral}\n{int(row.templates)} templates",
            xy=(x_position, float(row.productive_frequency) * 100),
            xytext=(12 if x_position == 0 else -12, label_y_offset),
            textcoords="offset points",
            ha="left" if x_position == 0 else "right",
            va="top" if x_position == 0 else "bottom",
            fontsize=9,
            arrowprops={
                "arrowstyle": "-",
                "color": "#737373",
                "linewidth": 0.8,
            },
        )

    axis.set_xticks([0, 1], labels=["Adjacent normal", "dMMR tumor"])
    axis.set_xlim(-0.55, 1.55)
    axis.set_yscale("log")
    axis.set_ylim(float((y_values * 100).min()) / 2.5, float((y_values * 100).max()) * 2.5)
    axis.set_ylabel("Productive TCR-beta template frequency (%)")
    axis.set_title("SOTON dMMR CRC exact LS/viral beta-chain hits", pad=12, weight="bold")
    axis.grid(axis="y", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_tcri_nsclc_antigen_cell_type_context(response_summary: pd.DataFrame) -> Figure:
    """Plot clone-normalized TCRi NSCLC MANA/Viral cell types by response."""
    if response_summary.empty:
        raise ValueError("Cannot plot an empty TCRi antigen cell-type summary.")

    plot_df = response_summary.copy()
    for column in ("response", "specificity_group", "cell_type"):
        plot_df[column] = plot_df[column].fillna("").astype(str).str.strip()
    plot_df["mean_clone_normalized_fraction"] = pd.to_numeric(
        plot_df["mean_clone_normalized_fraction"],
        errors="coerce",
    ).fillna(0)

    observed_pairs = plot_df.loc[:, ["response", "specificity_group"]].drop_duplicates()
    response_order = [
        response
        for response in ("R", "NR")
        if response in set(observed_pairs["response"])
    ]
    response_order.extend(
        sorted(set(observed_pairs["response"]) - set(response_order))
    )
    specificity_order = [
        specificity
        for specificity in ("MANA", "Viral")
        if specificity in set(observed_pairs["specificity_group"])
    ]
    specificity_order.extend(
        sorted(set(observed_pairs["specificity_group"]) - set(specificity_order))
    )
    column_pairs = [
        (response, specificity)
        for response in response_order
        for specificity in specificity_order
        if not plot_df.loc[
            plot_df["response"].eq(response)
            & plot_df["specificity_group"].eq(specificity)
        ].empty
    ]
    cell_order = (
        plot_df.groupby("cell_type")["mean_clone_normalized_fraction"]
        .max()
        .sort_values(ascending=False)
        .index.tolist()
    )

    values = []
    for cell_type in cell_order:
        row_values = []
        for response, specificity in column_pairs:
            matches = plot_df.loc[
                plot_df["response"].eq(response)
                & plot_df["specificity_group"].eq(specificity)
                & plot_df["cell_type"].eq(cell_type),
                "mean_clone_normalized_fraction",
            ]
            row_values.append(float(matches.iloc[0]) if len(matches) else 0.0)
        values.append(row_values)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7.0, 5.4), layout="constrained")
    image = axis.imshow(
        values,
        aspect="auto",
        cmap="YlGnBu",
        vmin=0,
        vmax=max(0.65, max(max(row) for row in values)),
    )

    axis.set_xticks(
        range(len(column_pairs)),
        labels=[f"{response}\n{specificity}" for response, specificity in column_pairs],
    )
    axis.set_yticks(range(len(cell_order)), labels=cell_order)
    axis.set_title(
        "TCRi NSCLC antigen-specific clones by single-cell state",
        pad=12,
        weight="bold",
    )

    for y, row in enumerate(values):
        for x, value in enumerate(row):
            axis.text(
                x,
                y,
                f"{value * 100:.0f}%" if value else "",
                ha="center",
                va="center",
                color="white" if value > 0.45 else "#252525",
                fontsize=8,
                fontweight="bold" if value > 0 else "normal",
            )

    colorbar = figure.colorbar(image, ax=axis, shrink=0.82)
    colorbar.set_label("Mean clone-normalized fraction")
    axis.tick_params(axis="both", length=0)

    for spine in axis.spines.values():
        spine.set_visible(False)

    return figure


def plot_tcri_nsclc_mana_viral_distances(
    distances: pd.DataFrame,
    patient_summary: pd.DataFrame,
) -> Figure:
    """Plot NSCLC MANA/viral counts and nearest within-patient beta distances."""
    if patient_summary.empty:
        raise ValueError("Cannot plot an empty TCRi NSCLC patient-summary table.")

    plot_summary = patient_summary.copy()
    for column in ("matched_mana_rows", "matched_viral_rows"):
        plot_summary[column] = pd.to_numeric(
            plot_summary[column],
            errors="coerce",
        ).fillna(0)
    plot_summary = plot_summary.loc[
        plot_summary["matched_mana_rows"].gt(0)
        | plot_summary["matched_viral_rows"].gt(0)
    ].copy()
    if plot_summary.empty:
        raise ValueError("Cannot plot TCRi NSCLC patients without matched antigen rows.")

    response_order = {"R": 0, "NR": 1}
    plot_summary = plot_summary.assign(
        _response_order=plot_summary["response"].map(response_order).fillna(99),
    ).sort_values(["_response_order", "patient_id"])

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        1,
        2,
        figsize=(10.2, max(3.6, 0.48 * len(plot_summary) + 2.0)),
        gridspec_kw={"width_ratios": [1.1, 1.0]},
        layout="constrained",
    )
    count_axis, distance_axis = axes

    positions = list(range(len(plot_summary)))
    mana = plot_summary["matched_mana_rows"].astype(float)
    viral = plot_summary["matched_viral_rows"].astype(float)
    count_axis.barh(
        positions,
        mana,
        height=0.62,
        color="#e6550d",
        label="MANA",
    )
    count_axis.barh(
        positions,
        viral,
        left=mana,
        height=0.62,
        color="#2c7fb8",
        label="Viral",
    )
    count_axis.set_yticks(
        positions,
        labels=[
            f"{row.patient_id} ({row.response or 'NA'})"
            for row in plot_summary.itertuples()
        ],
    )
    count_axis.invert_yaxis()
    count_axis.set_xlabel("matched Figure 4 beta chains")
    count_axis.set_title("matched antigen rows", weight="bold", pad=10)
    count_axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    count_axis.set_axisbelow(True)
    count_axis.legend(loc="lower right", frameon=False, fontsize=8)

    distance_plot = distances.copy()
    distance_plot["cdr3b_edit_distance"] = pd.to_numeric(
        distance_plot.get("cdr3b_edit_distance"),
        errors="coerce",
    )
    distance_plot = distance_plot.dropna(subset=["cdr3b_edit_distance"])
    if distance_plot.empty:
        distance_axis.text(
            0.5,
            0.5,
            "No patients have both\nMANA and viral rows",
            ha="center",
            va="center",
            transform=distance_axis.transAxes,
            color="#737373",
        )
        distance_axis.set_axis_off()
    else:
        xs = [
            response_order.get(str(response), 2)
            + ((index % 7) - 3) * 0.035
            for index, response in enumerate(distance_plot["response"])
        ]
        colors = [
            "#238b45" if str(response) == "R" else "#e6550d"
            for response in distance_plot["response"]
        ]
        distance_axis.scatter(
            xs,
            distance_plot["cdr3b_edit_distance"].astype(float),
            s=84,
            color=colors,
            edgecolor="white",
            linewidth=1.0,
            zorder=3,
        )
        medians = distance_plot.groupby("response")["cdr3b_edit_distance"].median()
        for response, x_position in response_order.items():
            if response in medians:
                median = float(medians[response])
                distance_axis.hlines(
                    median,
                    x_position - 0.18,
                    x_position + 0.18,
                    color="#252525",
                    linewidth=2.0,
                    zorder=4,
                )
        distance_axis.set_xticks([0, 1], labels=["Responder", "Nonresponder"])
        distance_axis.set_xlim(-0.5, 1.5)
        distance_axis.set_ylabel("nearest viral CDR3b edit distance")
        distance_axis.set_title("MANA -> nearest viral", weight="bold", pad=10)
        distance_axis.grid(axis="y", alpha=0.18, linewidth=0.8)
        distance_axis.set_axisbelow(True)

    figure.suptitle(
        "TCRi NSCLC Figure 4 MANA and viral TCR-beta context",
        weight="bold",
    )
    for axis in axes:
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)

    return figure


def plot_tcri_nsclc_mana_viral_distance_null(
    distance_null: pd.DataFrame,
    null_summary: pd.DataFrame,
) -> Figure:
    """Plot the TCRi cross-patient MANA-to-viral beta-distance null."""
    if distance_null.empty:
        raise ValueError("Cannot plot an empty TCRi MANA-to-viral distance null.")
    if null_summary.empty:
        raise ValueError("Cannot plot an empty TCRi MANA-to-viral null summary.")

    plot_values = pd.to_numeric(
        distance_null["mean_nearest_cdr3b_edit_distance"],
        errors="coerce",
    ).dropna()
    observed_row = null_summary.loc[
        null_summary["metric"].eq("mean_nearest_cdr3b_edit_distance")
    ]
    if plot_values.empty or observed_row.empty:
        raise ValueError("Distance null plot requires mean-distance rows.")

    observed = float(observed_row["observed"].iloc[0])

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(6.6, 4.4), layout="constrained")
    axis.hist(
        plot_values,
        bins=24,
        color="#c6dbef",
        edgecolor="white",
    )
    axis.axvline(
        observed,
        color="#e6550d",
        linewidth=2.4,
        label="same-patient observed",
    )
    axis.axvline(
        float(plot_values.median()),
        color="#252525",
        linewidth=2.0,
        linestyle="--",
        label="cross-patient null median",
    )
    axis.set_xlabel("Mean nearest MANA-to-viral CDR3b edit distance")
    axis.set_ylabel("Null iterations")
    axis.set_title(
        "TCRi NSCLC MANA-viral beta-distance null",
        weight="bold",
        pad=12,
    )
    axis.grid(axis="y", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(frameon=False, fontsize=8)

    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_tcri_nsclc_public_viral_overlay(overlay: pd.DataFrame) -> Figure:
    """Plot public viral beta-chain neighbors among TCRi Figure 4 rows."""
    if overlay.empty:
        raise ValueError("Cannot plot an empty TCRi public viral overlay.")

    plot_df = overlay.copy()
    for column in ("response", "figure4_specificity_group", "viral_neighbor_status"):
        plot_df[column] = plot_df[column].fillna("").astype(str)
    plot_df["group"] = (
        plot_df["response"].replace("", "NA")
        + "/"
        + plot_df["figure4_specificity_group"].replace("", "NA")
    )
    if "best_viral_hla_annotated" not in plot_df:
        plot_df["best_viral_hla_annotated"] = False
    plot_df["plot_status"] = plot_df["viral_neighbor_status"]
    exact = plot_df["viral_neighbor_status"].eq("exact")
    hla_annotated = plot_df["best_viral_hla_annotated"].map(_truthy)
    plot_df.loc[exact & hla_annotated, "plot_status"] = "exact_hla_annotated"
    plot_df.loc[exact & ~hla_annotated, "plot_status"] = "exact_hla_missing"
    plot_df["cell_count"] = pd.to_numeric(
        plot_df.get("cell_count", 0),
        errors="coerce",
    ).fillna(0.0)

    status_order = ["exact_hla_annotated", "exact_hla_missing", "near", "none"]
    group_order = [
        group
        for group in ("R/MANA", "R/Viral", "NR/MANA", "NR/Viral")
        if group in set(plot_df["group"])
    ]
    group_order.extend(sorted(set(plot_df["group"]) - set(group_order)))
    counts = (
        plot_df.groupby(["group", "plot_status"])
        ["cell_count"]
        .sum()
        .unstack(fill_value=0)
        .reindex(index=group_order, columns=status_order, fill_value=0)
    )
    totals = counts.sum(axis=1)
    fractions = counts.div(totals.replace(0, 1), axis=0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    figure, axis = plt.subplots(figsize=(7.0, 4.3), layout="constrained")
    colors = {
        "exact_hla_annotated": "#238b45",
        "exact_hla_missing": "#9e9ac8",
        "near": "#2c7fb8",
        "none": "#d9d9d9",
    }
    labels = {
        "exact_hla_annotated": "exact beta + viral HLA",
        "exact_hla_missing": "exact beta, viral HLA missing",
        "near": "1-3 edits",
        "none": ">3 edits",
    }
    bottom = [0.0] * len(fractions)
    positions = list(range(len(fractions)))
    for status in status_order:
        values = fractions[status].astype(float).tolist()
        axis.bar(
            positions,
            values,
            bottom=bottom,
            color=colors[status],
            edgecolor="white",
            linewidth=0.8,
            label=labels[status],
        )
        bottom = [left + right for left, right in zip(bottom, values)]

    group_labels = [f"{group}\nn={int(totals.loc[group])} cells" for group in fractions.index]
    axis.set_xticks(positions, labels=group_labels, rotation=30, ha="right")
    axis.set_ylabel("Fraction of Figure 4-mapped cells")
    axis.set_ylim(0, 1)
    axis.yaxis.set_major_formatter(PercentFormatter(xmax=1.0))
    axis.set_title(
        "TCRi NSCLC MANA/Viral chains near public viral TCRs",
        weight="bold",
        pad=12,
    )
    axis.grid(axis="y", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        bbox_to_anchor=(1.01, 1.0),
        frameon=False,
        loc="upper left",
        fontsize=8,
    )
    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_tcri_all_cell_public_viral_prepost(summary: pd.DataFrame) -> Figure:
    """Plot all-cell public viral beta burden and diversity by ICB timepoint."""
    if summary.empty:
        raise ValueError("Cannot plot an empty TCRi all-cell public viral summary.")

    plot_df = summary.loc[summary["treatment"].isin(["pre", "post"])].copy()
    if plot_df.empty:
        raise ValueError("TCRi all-cell summary has no pre/post rows to plot.")

    plot_df["response"] = plot_df["response"].fillna("").astype(str)
    plot_df["treatment"] = plot_df["treatment"].fillna("").astype(str)
    plot_df["dataset_id"] = plot_df["dataset_id"].fillna("").astype(str)
    plot_df["group"] = plot_df["response"] + " " + plot_df["treatment"]
    group_order = [
        group
        for group in ("R pre", "R post", "NR pre", "NR post")
        if group in set(plot_df["group"])
    ]
    group_order.extend(sorted(set(plot_df["group"]) - set(group_order)))
    dataset_order = sorted(plot_df["dataset_id"].unique())
    offsets = {
        dataset_id: (index - (len(dataset_order) - 1) / 2) * 0.12
        for index, dataset_id in enumerate(dataset_order)
    }
    colors = {"R": "#238b45", "NR": "#e6550d"}

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    figure, axes = plt.subplots(1, 2, figsize=(8.4, 4.2), layout="constrained")
    panels = [
        (
            "public_viral_exact_cell_fraction",
            "Exact public viral beta cells",
            "Fraction of measured T cells",
            False,
        ),
        (
            "overall_effective_beta_chains",
            "Overall repertoire diversity",
            "Effective beta chains",
            True,
        ),
    ]

    for axis, (metric, title, ylabel, use_log) in zip(axes, panels):
        for position, group in enumerate(group_order):
            group_rows = plot_df.loc[plot_df["group"].eq(group)]
            values = pd.to_numeric(group_rows[metric], errors="coerce").dropna()
            if not values.empty:
                axis.hlines(
                    float(values.mean()),
                    position - 0.26,
                    position + 0.26,
                    color="#252525",
                    linewidth=2.0,
                    zorder=1,
                )
            for row in group_rows.itertuples(index=False):
                axis.scatter(
                    position + offsets[str(row.dataset_id)],
                    float(getattr(row, metric)),
                    s=42,
                    color=colors.get(str(row.response), "#756bb1"),
                    edgecolor="white",
                    linewidth=0.7,
                    alpha=0.92,
                    zorder=3,
                )
        axis.set_title(title, weight="bold", fontsize=10)
        axis.set_xticks(range(len(group_order)))
        axis.set_xticklabels(group_order, rotation=30, ha="right")
        axis.set_ylabel(ylabel)
        axis.grid(axis="y", alpha=0.18, linewidth=0.8)
        axis.set_axisbelow(True)
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)
        if use_log:
            axis.set_yscale("log")
        else:
            axis.yaxis.set_major_formatter(PercentFormatter(1.0))

    figure.suptitle(
        "All measured pre/post ICB TCRs vs public viral beta chains",
        fontsize=12,
        weight="bold",
    )
    return figure


def plot_tcri_all_cell_rarefied_prepost(deltas: pd.DataFrame) -> Figure:
    """Plot depth-normalized TCRi all-cell public viral pre/post deltas."""
    if deltas.empty:
        raise ValueError("Cannot plot empty TCRi rarefied pre/post deltas.")

    plot_df = deltas.copy()
    for column in ("dataset_id", "response", "patient_id"):
        plot_df[column] = plot_df[column].fillna("").astype(str)
    plot_df["rarefaction_depth"] = pd.to_numeric(
        plot_df["rarefaction_depth"],
        errors="coerce",
    ).fillna(0)
    for column in (
        "delta_rarefied_public_viral_exact_beta_chain_fraction",
        "delta_rarefied_beta_chains",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce")
    plot_df = plot_df.dropna(
        subset=[
            "delta_rarefied_public_viral_exact_beta_chain_fraction",
            "delta_rarefied_beta_chains",
        ]
    )
    if plot_df.empty:
        raise ValueError("TCRi rarefied pre/post deltas have no plottable rows.")

    response_order = {"R": 0, "NR": 1}
    group_order = (
        plot_df.loc[:, ["dataset_id", "response"]]
        .drop_duplicates()
        .sort_values(
            ["dataset_id", "response"],
            key=lambda values: values.map(response_order).fillna(2)
            if values.name == "response"
            else values,
        )
    )
    group_keys = [tuple(row) for row in group_order.to_numpy()]
    group_positions = {key: index for index, key in enumerate(group_keys)}
    group_counts = plot_df.groupby(["dataset_id", "response"]).size()
    group_labels = [
        f"{dataset_id}\n{response} n={int(group_counts.loc[(dataset_id, response)])}"
        for dataset_id, response in group_keys
    ]
    colors = {"R": "#238b45", "NR": "#e6550d"}

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    figure, axes = plt.subplots(1, 2, figsize=(8.4, 4.0), layout="constrained")
    panels = [
        (
            "delta_rarefied_public_viral_exact_beta_chain_fraction",
            "Exact public viral fraction",
            "Post - pre fraction",
            True,
        ),
        (
            "delta_rarefied_beta_chains",
            "Overall TCR richness",
            "Post - pre expected beta chains",
            False,
        ),
    ]

    for axis, (metric, title, ylabel, is_fraction) in zip(axes, panels):
        for key, group in plot_df.groupby(["dataset_id", "response"], sort=False):
            position = group_positions[key]
            values = group[metric].astype(float).reset_index(drop=True)
            offsets = (
                [0.0]
                if len(values) == 1
                else [
                    -0.14 + 0.28 * index / (len(values) - 1)
                    for index in range(len(values))
                ]
            )
            axis.scatter(
                [position + offset for offset in offsets],
                values,
                s=46,
                color=colors.get(key[1], "#756bb1"),
                edgecolor="white",
                linewidth=0.7,
                alpha=0.9,
                zorder=3,
            )
            axis.hlines(
                float(values.median()),
                position - 0.25,
                position + 0.25,
                color="#252525",
                linewidth=2.0,
                zorder=4,
            )

        max_abs = float(plot_df[metric].abs().max())
        y_limit = max_abs * 1.2 if max_abs else 1.0
        axis.set_ylim(-y_limit, y_limit)
        axis.axhline(0, color="#969696", linewidth=0.9, linestyle="--", zorder=1)
        axis.set_title(title, weight="bold", fontsize=10)
        axis.set_xticks(range(len(group_keys)))
        axis.set_xticklabels(
            group_labels,
            rotation=30,
            ha="right",
        )
        axis.set_ylabel(ylabel)
        axis.grid(axis="y", alpha=0.18, linewidth=0.8)
        axis.set_axisbelow(True)
        if is_fraction:
            axis.yaxis.set_major_formatter(PercentFormatter(1.0))
        for spine in ("top", "right"):
            axis.spines[spine].set_visible(False)

    depth = int(plot_df["rarefaction_depth"].max())
    title = (
        "100-cell rarefied ICB TCR deltas"
        if depth == 100
        else f"{depth}-cell rarefied ICB TCR deltas"
    )
    figure.suptitle(
        title,
        fontsize=12,
        weight="bold",
    )
    return figure


def plot_clinical_signal_dashboard(
    row_null: pd.DataFrame,
    beta_group_null: pd.DataFrame,
    decoy_clone_context: pd.DataFrame,
) -> Figure:
    """Plot broad row, beta-group, and Boltz-supported clinical signal panels."""
    if row_null.empty:
        raise ValueError("Cannot plot an empty row-level matched-null table.")
    if beta_group_null.empty:
        raise ValueError("Cannot plot an empty beta-group matched-null table.")
    if decoy_clone_context.empty:
        raise ValueError("Cannot plot an empty Boltz clone-context table.")

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure, axes = plt.subplots(
        1,
        3,
        figsize=(12.8, 5.0),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.25, 1.25, 0.95]},
    )

    max_fraction = _matched_null_max_fraction(row_null, beta_group_null)
    _plot_clinical_signal_null_panel(
        axes[0],
        row_null,
        title="A. Table S5 row scan",
        max_fraction=max_fraction,
        show_y_labels=True,
    )
    _plot_clinical_signal_null_panel(
        axes[1],
        beta_group_null,
        title="B. Collapsed beta groups",
        max_fraction=max_fraction,
        show_y_labels=False,
    )
    _plot_boltz_support_funnel(axes[2], decoy_clone_context)

    figure.suptitle(
        "LS viral-neighbor clinical signal from broad scan to Boltz subset",
        fontsize=13,
        fontweight="bold",
    )
    figure.legend(
        handles=[
            Line2D(
                [0],
                [0],
                color="#9e9e9e",
                linewidth=5,
                alpha=0.7,
                label="matched null 5-95%",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor="#525252",
                markeredgecolor="#525252",
                label="matched null median",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor="#2c7fb8",
                markeredgecolor="white",
                label="observed",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.04),
        frameon=False,
        ncol=3,
        fontsize=8,
    )

    return figure


def plot_recurrent_viral_robustness_dashboard(
    row_null: pd.DataFrame,
    beta_group_null: pd.DataFrame,
    species_sensitivity: pd.DataFrame,
    epitope_sensitivity: pd.DataFrame,
    sample_sensitivity: pd.DataFrame,
) -> Figure:
    """Plot row-collapse and withholding controls for the broad LS signal."""
    if row_null.empty:
        raise ValueError("Cannot plot an empty row-level matched-null table.")
    if beta_group_null.empty:
        raise ValueError("Cannot plot an empty beta-group matched-null table.")
    if species_sensitivity.empty:
        raise ValueError("Cannot plot an empty viral-species sensitivity table.")
    if epitope_sensitivity.empty:
        raise ValueError("Cannot plot an empty LS-epitope sensitivity table.")
    if sample_sensitivity.empty:
        raise ValueError("Cannot plot an empty sample-sensitivity table.")

    species_rows = _ordered_recurrent_viral_sensitivity(
        species_sensitivity,
        "withheld_species",
        max_rows=12,
    )
    epitope_rows = _ordered_recurrent_viral_sensitivity(
        epitope_sensitivity,
        "withheld_epitope",
    )
    sample_rows = _ordered_recurrent_viral_sensitivity(
        sample_sensitivity,
        "withheld_sample_id",
    )
    if species_rows.empty or epitope_rows.empty or sample_rows.empty:
        raise ValueError("Robustness dashboard requires any-blood sensitivity rows.")

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure, axes = plt.subplot_mosaic(
        [
            ["rows", "beta"],
            ["species", "epitope"],
            ["sample", "sample"],
        ],
        figsize=(12.8, 10.6),
        layout="constrained",
        gridspec_kw={"height_ratios": [1.0, 1.32, 0.92]},
    )

    null_max_fraction = _matched_null_max_fraction(row_null, beta_group_null)
    sensitivity_max_fraction = min(
        1.0,
        max(
            _recurrent_viral_sensitivity_max_fraction(species_rows),
            _recurrent_viral_sensitivity_max_fraction(epitope_rows),
            _recurrent_viral_sensitivity_max_fraction(sample_rows),
            0.07,
        )
        + 0.05,
    )

    _plot_clinical_signal_null_panel(
        axes["rows"],
        row_null,
        title="A. Table S5 rows",
        max_fraction=null_max_fraction,
        show_y_labels=True,
    )
    _plot_clinical_signal_null_panel(
        axes["beta"],
        beta_group_null,
        title="B. Unique beta groups",
        max_fraction=null_max_fraction,
        show_y_labels=True,
    )
    _plot_recurrent_viral_sensitivity_panel(
        axes["species"],
        plot_df=species_rows,
        withheld_column="withheld_species",
        all_label="all viral species",
        title="C. Leave out one viral species",
        color="#2c7fb8",
        max_fraction=sensitivity_max_fraction,
    )
    _plot_recurrent_viral_sensitivity_panel(
        axes["epitope"],
        plot_df=epitope_rows,
        withheld_column="withheld_epitope",
        all_label="all LS epitopes",
        title="D. Leave out one LS epitope",
        color="#2c7fb8",
        max_fraction=sensitivity_max_fraction,
    )
    _plot_recurrent_viral_sensitivity_panel(
        axes["sample"],
        plot_df=sample_rows,
        withheld_column="withheld_sample_id",
        all_label="all discovery samples",
        title="E. Leave out one discovery sample",
        color="#2c7fb8",
        max_fraction=sensitivity_max_fraction,
    )

    figure.suptitle(
        "Robustness of the recurrent LS viral-neighbor blood signal",
        fontsize=13,
        fontweight="bold",
    )
    figure.legend(
        handles=[
            Line2D(
                [0],
                [0],
                color="#9e9e9e",
                linewidth=5,
                alpha=0.7,
                label="matched null 5-95%",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor="#525252",
                markeredgecolor="#525252",
                label="matched null median",
            ),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor="#2c7fb8",
                markeredgecolor="white",
                label="observed",
            ),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.02),
        frameon=False,
        ncol=3,
        fontsize=8,
    )

    return figure


def plot_recurrent_viral_target_summary(
    target_summary: pd.DataFrame,
    max_targets: int = 12,
) -> Figure:
    """Plot best public viral targets for recurrent LS TCR-beta groups."""
    if target_summary.empty:
        raise ValueError("Cannot plot an empty recurrent viral-target table.")

    target_summary = target_summary.copy()
    target_summary["viral_target"] = (
        target_summary["viral_antigen_species"].astype(str)
        + " "
        + target_summary["viral_epitope"].astype(str)
    )
    totals = (
        target_summary.groupby("viral_target", sort=False)["beta_group_count"]
        .sum()
        .sort_values(ascending=False)
    )
    top_targets = totals.head(max_targets).index.tolist()
    plot_df = target_summary.loc[target_summary["viral_target"].isin(top_targets)]
    epitope_order = (
        plot_df.groupby("ls_epitope", sort=False)["beta_group_count"]
        .sum()
        .sort_values(ascending=False)
        .index.tolist()
    )
    matrix = plot_df.pivot_table(
        index="viral_target",
        columns="ls_epitope",
        values="beta_group_count",
        aggfunc="sum",
        fill_value=0,
    ).reindex(index=top_targets, columns=epitope_order, fill_value=0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(4.5, 0.4 * len(matrix) + 1.8)
    figure, axis = plt.subplots(figsize=(7.6, figure_height), layout="constrained")
    image = axis.imshow(matrix.to_numpy(), cmap="Blues", aspect="auto")

    for y_index, target in enumerate(matrix.index):
        for x_index, ls_epitope in enumerate(matrix.columns):
            count = int(matrix.loc[target, ls_epitope])
            if count == 0:
                continue
            axis.text(
                x_index,
                y_index,
                str(count),
                ha="center",
                va="center",
                color="white" if count > matrix.to_numpy().max() * 0.55 else "#252525",
                fontsize=8,
                fontweight="bold",
            )

    axis.set_xticks(range(len(matrix.columns)), labels=matrix.columns)
    axis.set_yticks(range(len(matrix.index)), labels=matrix.index)
    axis.tick_params(axis="x", rotation=35, length=0)
    axis.tick_params(axis="y", length=0)
    axis.set_xlabel("LS neoepitope")
    axis.set_title(
        "Best public viral target per recurrent LS beta group",
        pad=12,
        weight="bold",
    )

    for spine in axis.spines.values():
        spine.set_visible(False)

    colorbar = figure.colorbar(image, ax=axis, fraction=0.035, pad=0.02)
    colorbar.set_label("Beta groups")
    colorbar.outline.set_visible(False)

    return figure


def plot_recurrent_viral_species_sensitivity(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
    max_species: int = 12,
) -> Figure:
    """Plot a matched-null feature after withholding viral species."""
    if sensitivity.empty:
        raise ValueError("Cannot plot an empty recurrent viral-species table.")

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot an empty recurrent viral-species table.")

    plot_df["_baseline"] = plot_df["withheld_species"].eq("none")
    plot_df = (
        plot_df.sort_values(
            ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_species"],
            ascending=[False, False, True],
        )
        .head(max_species)
        .iloc[::-1]
    )
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.6, 0.5 * len(plot_df) + 1.4)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#bdbdbd",
        linewidth=5,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#238b45",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label="observed",
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    y_labels = [
        "all species" if row.withheld_species == "none" else f"without {row.withheld_species}"
        for row in plot_df.itertuples()
    ]
    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    title_feature = str(plot_df["feature_label"].iloc[-1]).lower()
    axis.set_yticks(positions, labels=y_labels)
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel("Fraction among exact/near viral-neighbor beta groups")
    axis.set_title(
        f"{title_feature.capitalize()} signal after viral-species withholding",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower left", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_epitope_sensitivity(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
) -> Figure:
    """Plot a matched-null feature after withholding LS neoepitopes."""
    if sensitivity.empty:
        raise ValueError("Cannot plot an empty recurrent viral-epitope table.")

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot an empty recurrent viral-epitope table.")

    plot_df["_baseline"] = plot_df["withheld_epitope"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_epitope"],
        ascending=[False, False, True],
    ).iloc[::-1]
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.6, 0.5 * len(plot_df) + 1.4)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#bdbdbd",
        linewidth=5,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#6a51a3",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label="observed",
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    y_labels = [
        "all epitopes" if row.withheld_epitope == "none" else f"without {row.withheld_epitope}"
        for row in plot_df.itertuples()
    ]
    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    title_feature = str(plot_df["feature_label"].iloc[-1]).lower()
    axis.set_yticks(positions, labels=y_labels)
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel("Fraction among exact/near viral-neighbor beta groups")
    axis.set_title(
        f"{title_feature.capitalize()} signal after LS-epitope withholding",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower left", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_sample_sensitivity(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
) -> Figure:
    """Plot a matched-null feature after withholding discovery samples."""
    if sensitivity.empty:
        raise ValueError("Cannot plot an empty recurrent viral-sample table.")

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot an empty recurrent viral-sample table.")

    plot_df["_baseline"] = plot_df["withheld_sample_id"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_sample_id"],
        ascending=[False, False, True],
    ).iloc[::-1]
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.6, 0.5 * len(plot_df) + 1.4)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#bdbdbd",
        linewidth=5,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#2c7fb8",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label="observed",
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    y_labels = [
        "all samples" if row.withheld_sample_id == "none" else f"without {row.withheld_sample_id}"
        for row in plot_df.itertuples()
    ]
    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    title_feature = str(plot_df["feature_label"].iloc[-1]).lower()
    axis.set_yticks(positions, labels=y_labels)
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel("Fraction among exact/near viral-neighbor beta groups")
    axis.set_title(
        f"{title_feature.capitalize()} signal after sample withholding",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower left", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_vdjdb_sensitivity(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
) -> Figure:
    """Plot a matched-null feature after VDJdb score cutoffs."""
    if sensitivity.empty:
        raise ValueError("Cannot plot an empty recurrent viral VDJdb table.")

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot an empty recurrent viral VDJdb table.")

    plot_df = plot_df.sort_values("min_vdjdb_score", ascending=False)
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.2, 0.5 * len(plot_df) + 1.4)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#bdbdbd",
        linewidth=5,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#756bb1",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label="observed",
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    y_labels = [f"VDJdb >= {int(row.min_vdjdb_score)}" for row in plot_df.itertuples()]
    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    title_feature = str(plot_df["feature_label"].iloc[-1]).lower()
    axis.set_yticks(positions, labels=y_labels)
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel("Fraction among exact/near viral-neighbor beta groups")
    axis.set_title(
        f"{title_feature.capitalize()} signal after VDJdb score cutoffs",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower left", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_target_sensitivity(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
) -> Figure:
    """Plot a matched-null feature after withholding viral targets."""
    if sensitivity.empty:
        raise ValueError("Cannot plot an empty recurrent viral-target table.")

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot an empty recurrent viral-target table.")

    plot_df["_baseline"] = plot_df["withheld_viral_target"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_viral_target"],
        ascending=[False, False, True],
    ).iloc[::-1]
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.6, 0.5 * len(plot_df) + 1.4)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.hlines(
        positions,
        null_p05,
        null_p95,
        color="#bdbdbd",
        linewidth=5,
        label="matched null 5-95%",
    )
    axis.scatter(
        null_median,
        positions,
        color="#525252",
        s=45,
        label="matched null median",
        zorder=3,
    )
    axis.scatter(
        observed,
        positions,
        color="#807dba",
        edgecolor="white",
        linewidth=0.8,
        s=70,
        label="observed",
        zorder=4,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.012,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=8,
        )

    y_labels = [
        "all viral targets"
        if row.withheld_viral_target == "none"
        else f"without {row.withheld_viral_target}"
        for row in plot_df.itertuples()
    ]
    max_x = max(0.08, float(max(observed.max(), null_p95.max())) + 0.08)
    title_feature = str(plot_df["feature_label"].iloc[-1]).lower()
    axis.set_yticks(positions, labels=y_labels)
    axis.set_xlim(0, min(1.0, max_x))
    axis.set_xlabel("Fraction among exact/near viral-neighbor beta groups")
    axis.set_title(
        f"{title_feature.capitalize()} signal after viral-target withholding",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower left", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_recurrent_viral_sample_burden(burden: pd.DataFrame) -> Figure:
    """Plot recurrent LS beta-group burden per discovery sample."""
    if burden.empty:
        raise ValueError("Cannot plot an empty recurrent viral sample-burden table.")

    plot_df = burden.sort_values(
        ["viral_neighbor_beta_group_total", "sample_id"],
        ascending=[True, False],
    ).copy()
    total = pd.to_numeric(plot_df["beta_group_total"], errors="coerce").fillna(0)
    viral = pd.to_numeric(
        plot_df["viral_neighbor_beta_group_total"],
        errors="coerce",
    ).fillna(0)
    exact = pd.to_numeric(
        plot_df["exact_beta_group_total"],
        errors="coerce",
    ).fillna(0)
    near = viral.sub(exact).clip(lower=0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.0, 0.52 * len(plot_df) + 1.3)
    figure, axis = plt.subplots(figsize=(8.0, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.barh(
        positions,
        total,
        color="#d9d9d9",
        label="all recurrent beta groups",
        height=0.62,
    )
    axis.barh(
        positions,
        exact,
        color="#238b45",
        label="exact viral CDR3-beta reuse",
        height=0.62,
    )
    axis.barh(
        positions,
        near,
        left=exact,
        color="#2c7fb8",
        label="near viral neighbor",
        height=0.62,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.beta_group_total) + max(total.max(), 1) * 0.015,
            index,
            (f"{int(row.viral_neighbor_beta_group_total)}/{int(row.beta_group_total)}"),
            va="center",
            ha="left",
            fontsize=8,
        )

    max_x = max(1, float(total.max())) * 1.14
    axis.set_yticks(positions, labels=plot_df["sample_id"].astype(str))
    axis.set_xlim(0, max_x)
    axis.set_xlabel("Epitope-specific TCR-beta groups")
    axis.set_title(
        "Recurrent viral-neighbor burden by discovery sample",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower right", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_beta_atlas_sample_burden(
    burden: pd.DataFrame,
    max_samples: int = 40,
) -> Figure:
    """Plot Deng/Vilar blood samples with exact recurrent LS beta matches."""
    if burden.empty:
        raise ValueError("Cannot plot an empty Deng beta-atlas sample-burden table.")

    plot_df = burden.copy()
    for column in (
        "recurrent_ls_beta_rows",
        "viral_neighbor_ls_beta_rows",
        "exact_viral_reuse_ls_beta_rows",
        "recurrent_ls_beta_rows_per_million",
        "viral_neighbor_ls_beta_rows_per_million",
        "exact_viral_reuse_ls_beta_rows_per_million",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)

    plot_df = plot_df.sort_values(
        [
            "viral_neighbor_ls_beta_rows_per_million",
            "recurrent_ls_beta_rows_per_million",
            "sample_id",
        ],
        ascending=[False, False, True],
    ).head(max_samples)

    exact = plot_df["exact_viral_reuse_ls_beta_rows_per_million"]
    viral = plot_df["viral_neighbor_ls_beta_rows_per_million"]
    total = plot_df["recurrent_ls_beta_rows_per_million"]
    near = viral.sub(exact).clip(lower=0)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(4.0, 0.22 * len(plot_df) + 1.6)
    figure, axis = plt.subplots(figsize=(8.4, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.barh(
        positions,
        total,
        color="#d9d9d9",
        label="exact recurrent LS beta",
        height=0.68,
    )
    axis.barh(
        positions,
        exact,
        color="#238b45",
        label="exact viral reuse subset",
        height=0.68,
    )
    axis.barh(
        positions,
        near,
        left=exact,
        color="#2c7fb8",
        label="near viral-neighbor subset",
        height=0.68,
    )

    for index, row in enumerate(plot_df.itertuples()):
        x = float(row.recurrent_ls_beta_rows_per_million)
        axis.text(
            x + max(float(total.max()), 1.0) * 0.015,
            index,
            (f"{int(row.viral_neighbor_ls_beta_rows)}/{int(row.recurrent_ls_beta_rows)}"),
            va="center",
            ha="left",
            fontsize=7,
        )

    max_x = max(1.0, float(total.max())) * 1.22
    axis.set_yticks(positions, labels=plot_df["sample_id"].astype(str))
    axis.invert_yaxis()
    axis.set_xlim(0, max_x)
    axis.set_xlabel("Exact V/J/CDR3-beta matches per million productive beta rows")
    axis.set_title(
        "Deng/Vilar bulk blood matches to recurrent LS beta groups",
        pad=12,
        weight="bold",
    )
    axis.legend(loc="lower right", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_beta_atlas_cohort_burden(
    annotated_burden: pd.DataFrame,
    metric: str = "viral_neighbor_ls_beta_rows_per_million",
    ylabel: str = "Exact viral-neighbor LS beta matches per million",
    title: str = "Exact LS-viral beta burden by Deng/Vilar cohort status",
) -> Figure:
    """Plot exact LS-viral beta burden by Deng/Vilar cohort status."""
    if annotated_burden.empty:
        raise ValueError("Cannot plot an empty Deng beta-atlas cohort table.")

    plot_df = annotated_burden.copy()
    plot_df["cohort_status"] = plot_df["cohort_status"].astype(str)
    plot_df["input_material"] = plot_df["input_material"].astype(str)
    plot_df[metric] = pd.to_numeric(plot_df[metric], errors="coerce").fillna(0)
    plot_df = plot_df.loc[plot_df["cohort_status"].ne("") & plot_df["input_material"].ne("")]
    if plot_df.empty:
        raise ValueError("Cannot plot Deng samples without cohort metadata.")

    statuses = ["Control", "Previvor", "Survivor"]
    materials = ["Blood", "PBMCs"]
    colors = {"Blood": "#2c7fb8", "PBMCs": "#238b45"}
    offsets = {"Blood": -0.16, "PBMCs": 0.16}

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure, axis = plt.subplots(figsize=(7.1, 4.6), layout="constrained")
    for status_index, status in enumerate(statuses):
        for material in materials:
            values = (
                plot_df.loc[
                    plot_df["cohort_status"].eq(status) & plot_df["input_material"].eq(material),
                    metric,
                ]
                .sort_values()
                .tolist()
            )
            if not values:
                continue
            center = status_index + offsets[material]
            count = len(values)
            jitter = [
                center + (index - (count - 1) / 2) * min(0.018, 0.24 / count)
                for index in range(count)
            ]
            axis.scatter(
                jitter,
                values,
                color=colors[material],
                s=24,
                alpha=0.76,
                edgecolor="white",
                linewidth=0.4,
            )
            median = pd.Series(values).median()
            axis.plot(
                [center - 0.1, center + 0.1],
                [median, median],
                color="#252525",
                linewidth=1.5,
            )

    axis.set_xticks(range(len(statuses)), labels=statuses)
    axis.set_xlim(-0.55, len(statuses) - 0.45)
    axis.set_ylabel(ylabel)
    axis.set_title(title, pad=12, weight="bold")
    axis.grid(axis="y", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    axis.legend(
        handles=[
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor=colors[material],
                markeredgecolor="white",
                label=material,
            )
            for material in materials
        ],
        loc="upper right",
        frameon=False,
        fontsize=8,
    )

    for spine in ("top", "right"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_beta_atlas_hla_epitope_summary(
    epitope_summary: pd.DataFrame,
    cohort_epitope_summary: pd.DataFrame,
    max_epitopes: int = 12,
) -> Figure:
    """Plot HLA-compatible Deng/Vilar beta hits by LS epitope and cohort."""
    if epitope_summary.empty:
        raise ValueError("Cannot plot an empty Deng HLA epitope summary.")

    plot_df = epitope_summary.copy()
    for column in ("hla_compatible_match_rows", "viral_neighbor_match_rows"):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)
    plot_df = (
        plot_df.sort_values(
            ["viral_neighbor_match_rows", "hla_compatible_match_rows", "epitope_id"],
            ascending=[False, False, True],
        )
        .head(max_epitopes)
        .reset_index(drop=True)
    )
    plot_df["epitope_label"] = plot_df["epitope_id"] + "\n" + plot_df["hla"]

    cohort_df = cohort_epitope_summary.copy()
    if cohort_df.empty:
        cohort_df = pd.DataFrame(
            columns=(
                "epitope_id",
                "hla",
                "cohort_status",
                "input_material",
                "viral_neighbor_match_rows",
            )
        )
    cohort_df["epitope_key"] = cohort_df["epitope_id"] + "|" + cohort_df["hla"]
    cohort_df["viral_neighbor_match_rows"] = pd.to_numeric(
        cohort_df["viral_neighbor_match_rows"],
        errors="coerce",
    ).fillna(0)
    plot_df["epitope_key"] = plot_df["epitope_id"] + "|" + plot_df["hla"]

    categories = (
        ("Control", "Blood", "#9ecae1"),
        ("Control", "PBMCs", "#3182bd"),
        ("Previvor", "Blood", "#a1d99b"),
        ("Previvor", "PBMCs", "#31a354"),
        ("Survivor", "Blood", "#fdae6b"),
        ("Survivor", "PBMCs", "#e6550d"),
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(4.0, 0.34 * len(plot_df) + 1.7)
    figure, (axis_total, axis_cohort) = plt.subplots(
        1,
        2,
        figsize=(10.2, figure_height),
        layout="constrained",
        sharey=True,
        width_ratios=(0.95, 1.35),
    )
    positions = list(range(len(plot_df)))

    axis_total.barh(
        positions,
        plot_df["hla_compatible_match_rows"],
        color="#d9d9d9",
        height=0.68,
        label="all compatible",
    )
    axis_total.barh(
        positions,
        plot_df["viral_neighbor_match_rows"],
        color="#238b45",
        height=0.68,
        label="viral-neighbor subset",
    )
    axis_total.set_yticks(positions, labels=plot_df["epitope_label"])
    axis_total.invert_yaxis()
    axis_total.set_xlabel("Exact match rows")
    axis_total.set_title("All HLA-compatible hits", fontsize=10, weight="bold")
    axis_total.legend(loc="lower right", frameon=False, fontsize=8)

    left = [0.0] * len(plot_df)
    for status, material, color in categories:
        values = _cohort_epitope_values(cohort_df, plot_df, status, material)
        axis_cohort.barh(
            positions,
            values,
            left=left,
            color=color,
            height=0.68,
            label=f"{status} {material}",
        )
        left = [old + value for old, value in zip(left, values)]

    axis_cohort.set_xlabel("Viral-neighbor match rows")
    axis_cohort.set_title("Cohort/material source", fontsize=10, weight="bold")
    axis_cohort.legend(loc="lower right", frameon=False, fontsize=7, ncol=2)

    for axis in (axis_total, axis_cohort):
        axis.grid(axis="x", alpha=0.18, linewidth=0.8)
        axis.set_axisbelow(True)
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)

    figure.suptitle(
        "HLA-compatible Deng/Vilar exact beta hits by LS epitope",
        weight="bold",
        y=1.02,
    )
    return figure


def plot_deng_beta_atlas_hla_beta_group_summary(
    beta_group_summary: pd.DataFrame,
    epitope_ids: tuple[str, ...] = ("RNF43-3", "TGFBR2-4"),
    max_groups_per_epitope: int = 8,
) -> Figure:
    """Plot HLA-compatible Deng/Vilar exact hits for top LS beta groups."""
    if beta_group_summary.empty:
        raise ValueError("Cannot plot an empty Deng HLA beta-group summary.")

    plot_df = beta_group_summary.copy()
    for column in (
        "hla_compatible_match_rows",
        "viral_neighbor_match_rows",
        "exact_viral_reuse_match_rows",
        "boltz_succeeded_candidate_count",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)

    selected = plot_df.loc[plot_df["epitope_id"].isin(epitope_ids)].copy()
    if selected.empty:
        epitope_ids = tuple(
            plot_df.groupby("epitope_id")["viral_neighbor_match_rows"]
            .sum()
            .sort_values(ascending=False)
            .head(2)
            .index
        )
        selected = plot_df.loc[plot_df["epitope_id"].isin(epitope_ids)].copy()

    selected["_epitope_order"] = selected["epitope_id"].map(
        {epitope_id: index for index, epitope_id in enumerate(epitope_ids)}
    )
    selected = (
        selected.sort_values(
            [
                "_epitope_order",
                "viral_neighbor_match_rows",
                "hla_compatible_match_rows",
                "sample_count",
                "beta_group_id",
            ],
            ascending=[True, False, False, False, True],
        )
        .groupby("epitope_id", sort=False)
        .head(max_groups_per_epitope)
        .reset_index(drop=True)
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    figure_height = max(4.0, 0.34 * len(selected) + 1.8)
    figure, axis = plt.subplots(figsize=(10.0, figure_height), layout="constrained")
    positions = list(range(len(selected)))

    axis.barh(
        positions,
        selected["hla_compatible_match_rows"],
        color="#d9d9d9",
        height=0.68,
        label="all compatible",
    )
    axis.barh(
        positions,
        selected["viral_neighbor_match_rows"],
        color="#238b45",
        height=0.68,
        label="viral-neighbor subset",
    )
    exact_reuse = selected["exact_viral_reuse_match_rows"].gt(0)
    if exact_reuse.any():
        axis.scatter(
            selected.loc[exact_reuse, "exact_viral_reuse_match_rows"],
            [positions[index] for index in selected.index[exact_reuse]],
            color="#005a32",
            edgecolor="white",
            linewidth=0.8,
            s=42,
            zorder=3,
            label="exact viral reuse rows",
        )

    modeled = selected["boltz_succeeded_candidate_count"].gt(0)
    if modeled.any():
        axis.scatter(
            selected.loc[modeled, "hla_compatible_match_rows"],
            [positions[index] for index in selected.index[modeled]],
            marker="D",
            color="#2c7fb8",
            edgecolor="white",
            linewidth=0.7,
            s=38,
            zorder=4,
            label="Boltz-modeled candidate",
        )

    labels = [
        f"{row.epitope_id}  {row.cdr3b}\n{row.trbv}/{row.trbj}" for row in selected.itertuples()
    ]
    axis.set_yticks(positions, labels=labels)
    axis.invert_yaxis()
    axis.set_xlabel("HLA-compatible exact match rows")
    axis.set_title(
        "Top Deng/Vilar HLA-compatible exact beta groups",
        weight="bold",
        pad=12,
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)
    legend_handles = [
        Patch(facecolor="#d9d9d9", label="all compatible"),
        Patch(facecolor="#238b45", label="viral-neighbor subset"),
    ]
    if exact_reuse.any():
        legend_handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                color="none",
                markerfacecolor="#005a32",
                markeredgecolor="white",
                markersize=6,
                label="exact viral reuse rows",
            )
        )
    if modeled.any():
        legend_handles.append(
            Line2D(
                [0],
                [0],
                marker="D",
                color="none",
                markerfacecolor="#2c7fb8",
                markeredgecolor="white",
                markersize=6,
                label="Boltz-modeled candidate",
            )
        )
    axis.legend(
        handles=legend_handles,
        loc="lower right",
        frameon=False,
        fontsize=8,
    )

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_specificity_epitope_heatmap(
    epitope_matrix: pd.DataFrame,
    positive_only: bool = True,
) -> Figure:
    """Plot rarefied LS-viral beta-group breadth by sample and epitope."""
    if epitope_matrix.empty:
        raise ValueError("Cannot plot an empty Deng specificity epitope matrix.")

    plot_df = epitope_matrix.copy()
    for column in (
        "sample_id",
        "cohort_status",
        "input_material",
        "epitope_id",
        "hla",
    ):
        plot_df[column] = plot_df[column].astype(str)
    plot_df["rarefied_viral_neighbor_beta_groups"] = pd.to_numeric(
        plot_df["rarefied_viral_neighbor_beta_groups"],
        errors="coerce",
    ).fillna(0.0)
    plot_df["viral_neighbor_beta_groups"] = pd.to_numeric(
        plot_df["viral_neighbor_beta_groups"],
        errors="coerce",
    ).fillna(0)
    plot_df = plot_df.loc[
        plot_df["sample_id"].ne("")
        & plot_df["cohort_status"].ne("")
        & plot_df["input_material"].ne("")
    ].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Deng specificity rows without metadata.")

    plot_df["donor_has_hla"] = plot_df["donor_has_hla"].map(_truthy)
    plot_df["epitope_label"] = plot_df["epitope_id"] + "\n" + plot_df["hla"]
    epitope_order = (
        plot_df.groupby("epitope_label")["viral_neighbor_beta_groups"]
        .sum()
        .sort_values(ascending=False)
        .index.tolist()
    )

    sample_meta = (
        plot_df.groupby(["sample_id", "cohort_status", "input_material"], sort=True)
        .agg(
            rarefied_total=("rarefied_viral_neighbor_beta_groups", "sum"),
            raw_total=("viral_neighbor_beta_groups", "sum"),
        )
        .reset_index()
    )
    if positive_only and sample_meta["raw_total"].gt(0).any():
        sample_meta = sample_meta.loc[sample_meta["raw_total"].gt(0)].copy()
    sample_meta["_status_order"] = (
        sample_meta["cohort_status"].map({"Control": 0, "Previvor": 1, "Survivor": 2}).fillna(99)
    )
    sample_meta["_material_order"] = (
        sample_meta["input_material"].map({"Blood": 0, "PBMCs": 1}).fillna(99)
    )
    sample_meta = sample_meta.sort_values(
        [
            "_status_order",
            "_material_order",
            "rarefied_total",
            "raw_total",
            "sample_id",
        ],
        ascending=[True, True, False, False, True],
    )
    sample_order = sample_meta["sample_id"].tolist()

    values = (
        plot_df.pivot_table(
            index="sample_id",
            columns="epitope_label",
            values="rarefied_viral_neighbor_beta_groups",
            aggfunc="sum",
            fill_value=0.0,
        )
        .reindex(index=sample_order, columns=epitope_order, fill_value=0.0)
        .astype(float)
    )
    compatible = (
        plot_df.pivot_table(
            index="sample_id",
            columns="epitope_label",
            values="donor_has_hla",
            aggfunc="max",
            fill_value=False,
        )
        .reindex(index=sample_order, columns=epitope_order, fill_value=False)
        .astype(bool)
    )
    values = values.mask(~compatible)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm
    from matplotlib.patches import Patch

    figure, (axis_status, axis_material, axis, axis_colorbar) = plt.subplots(
        1,
        4,
        figsize=(6.2, 8.2),
        layout="constrained",
        gridspec_kw={"width_ratios": [0.05, 0.05, 1.0, 0.07], "wspace": 0.04},
        sharey=True,
    )

    status_colors = {"Control": "#969696", "Previvor": "#238b45", "Survivor": "#e6550d"}
    material_colors = {"Blood": "#2c7fb8", "PBMCs": "#756bb1"}
    positions = list(range(len(sample_meta)))
    axis_status.barh(
        positions,
        [1.0] * len(sample_meta),
        color=[status_colors.get(status, "#ffffff") for status in sample_meta["cohort_status"]],
        height=1.0,
        linewidth=0,
    )
    axis_material.barh(
        positions,
        [1.0] * len(sample_meta),
        color=[
            material_colors.get(material, "#ffffff") for material in sample_meta["input_material"]
        ],
        height=1.0,
        linewidth=0,
    )

    heatmap = axis.imshow(
        values.to_numpy(),
        aspect="auto",
        interpolation="nearest",
        cmap=plt.cm.Greens.copy().with_extremes(bad="#dddddd"),
        norm=PowerNorm(gamma=0.45, vmin=0.0),
    )
    figure.colorbar(
        heatmap,
        cax=axis_colorbar,
        label="Rarefied viral-neighbor beta groups",
    )

    axis.set_xticks(range(len(epitope_order)), labels=epitope_order, rotation=0)
    axis.set_yticks([])
    axis_status.set_xticks([])
    axis_material.set_xticks([])
    axis_status.set_yticks([])
    axis_status.set_xlim(0, 1)
    axis_material.set_xlim(0, 1)
    axis_status.set_ylim(len(sample_meta) - 0.5, -0.5)
    ylabel = "Deng/Vilar positive samples" if positive_only else "Deng/Vilar samples"
    axis_status.set_ylabel(ylabel)
    axis.set_title(
        "HLA-compatible LS-viral specificity profiles",
        weight="bold",
        pad=12,
    )
    axis.legend(
        handles=[
            *[Patch(facecolor=color, label=status) for status, color in status_colors.items()],
            *[
                Patch(facecolor=color, label=material)
                for material, color in material_colors.items()
            ],
            Patch(facecolor="#dddddd", label="HLA-incompatible"),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.1),
        frameon=False,
        fontsize=8,
        ncol=3,
    )

    for panel in (axis_status, axis_material, axis):
        for spine in panel.spines.values():
            spine.set_visible(False)

    return figure


def plot_deng_specificity_status_model(status_model: pd.DataFrame) -> Figure:
    """Plot material-adjusted Deng/Vilar cohort contrasts."""
    if status_model.empty:
        raise ValueError("Cannot plot an empty Deng specificity status model.")

    plot_df = status_model.copy()
    plot_df = plot_df.loc[plot_df["endpoint"].eq("rarefied_viral_neighbor_beta_groups")].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Deng status model without rarefied endpoint rows.")

    plot_df["observed_material_adjusted_diff"] = pd.to_numeric(
        plot_df["observed_material_adjusted_diff"],
        errors="coerce",
    ).fillna(0.0)
    plot_df["p_value_two_sided"] = pd.to_numeric(
        plot_df["p_value_two_sided"],
        errors="coerce",
    )
    order = {
        "Previvor_minus_Control": 0,
        "Survivor_minus_Control": 1,
        "Previvor_minus_Survivor": 2,
    }
    plot_df["_order"] = plot_df["contrast"].map(order).fillna(99)
    plot_df = plot_df.sort_values(["_order", "contrast"]).reset_index(drop=True)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(7.0, 3.8), layout="constrained")
    positions = list(range(len(plot_df)))
    colors = [
        "#238b45" if value >= 0 else "#e6550d"
        for value in plot_df["observed_material_adjusted_diff"]
    ]

    axis.barh(
        positions,
        plot_df["observed_material_adjusted_diff"],
        color=colors,
        height=0.62,
    )
    max_abs = max(0.1, float(plot_df["observed_material_adjusted_diff"].abs().max()))
    for index, row in enumerate(plot_df.itertuples()):
        diff = float(row.observed_material_adjusted_diff)
        p_value = float(row.p_value_two_sided)
        ha = "left" if diff >= 0 else "right"
        offset = 0.04 * max_abs * (1 if diff >= 0 else -1)
        axis.text(
            diff + offset,
            index,
            f"p={p_value:.3f}",
            va="center",
            ha=ha,
            fontsize=8,
        )

    labels = [str(contrast).replace("_minus_", " - ") for contrast in plot_df["contrast"].tolist()]
    axis.axvline(0, color="#252525", linewidth=1)
    axis.set_yticks(positions, labels=labels)
    axis.invert_yaxis()
    axis.set_xlim(-max_abs * 1.45, max_abs * 1.45)
    axis.set_xlabel("Material-adjusted difference in rarefied beta-group breadth")
    axis.set_title(
        "Deng/Vilar LS-viral specificity by cohort status",
        weight="bold",
        pad=12,
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_specificity_diversity_model(status_model: pd.DataFrame) -> Figure:
    """Plot material-adjusted Deng/Vilar LS-viral diversity contrasts."""
    if status_model.empty:
        raise ValueError("Cannot plot an empty Deng specificity diversity model.")

    endpoint_labels = {
        "viral_neighbor_signal_sum": "Signal sum",
        "viral_neighbor_profile_effective_beta_groups": "Effective beta groups",
        "viral_neighbor_profile_evenness": "Profile evenness",
        "viral_neighbor_top_beta_group_share": "Top beta share",
    }
    plot_df = status_model.loc[status_model["endpoint"].isin(endpoint_labels)].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Deng diversity model without diversity endpoints.")

    plot_df["observed_material_adjusted_diff"] = pd.to_numeric(
        plot_df["observed_material_adjusted_diff"],
        errors="coerce",
    ).fillna(0.0)
    plot_df["p_value_two_sided"] = pd.to_numeric(
        plot_df["p_value_two_sided"],
        errors="coerce",
    ).fillna(1.0)

    endpoint_order = {endpoint: index for index, endpoint in enumerate(endpoint_labels)}
    contrast_order = {
        "Previvor_minus_Control": 0,
        "Survivor_minus_Control": 1,
        "Previvor_minus_Survivor": 2,
    }
    endpoints = [
        endpoint
        for endpoint in endpoint_labels
        if endpoint in set(plot_df["endpoint"].map(str))
    ]
    plot_df["_endpoint_order"] = plot_df["endpoint"].map(endpoint_order).fillna(99)
    plot_df["_contrast_order"] = plot_df["contrast"].map(contrast_order).fillna(99)
    plot_df = plot_df.sort_values(
        ["_endpoint_order", "_contrast_order", "contrast"]
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        len(endpoints),
        1,
        figsize=(7.4, 1.9 * len(endpoints) + 0.7),
        layout="constrained",
        squeeze=False,
    )
    contrast_labels = {
        "Previvor_minus_Control": "Previvor - Control",
        "Survivor_minus_Control": "Survivor - Control",
        "Previvor_minus_Survivor": "Previvor - Survivor",
    }

    for axis, endpoint in zip(axes[:, 0], endpoints):
        subset = plot_df.loc[plot_df["endpoint"].eq(endpoint)].copy()
        positions = list(range(len(subset)))
        colors = [
            "#238b45" if value >= 0 else "#e6550d"
            for value in subset["observed_material_adjusted_diff"]
        ]
        axis.barh(
            positions,
            subset["observed_material_adjusted_diff"],
            color=colors,
            height=0.6,
        )
        max_abs = max(0.1, float(subset["observed_material_adjusted_diff"].abs().max()))
        for index, row in enumerate(subset.itertuples()):
            diff = float(row.observed_material_adjusted_diff)
            offset = 0.04 * max_abs * (1 if diff >= 0 else -1)
            axis.text(
                diff + offset,
                index,
                f"p={float(row.p_value_two_sided):.3f}",
                va="center",
                ha="left" if diff >= 0 else "right",
                fontsize=8,
            )

        axis.axvline(0, color="#252525", linewidth=1)
        axis.set_xlim(-max_abs * 1.55, max_abs * 1.55)
        axis.set_yticks(
            positions,
            labels=[
                contrast_labels.get(str(value), str(value))
                for value in subset["contrast"]
            ],
        )
        axis.tick_params(axis="y", length=0)
        axis.invert_yaxis()
        axis.set_title(endpoint_labels[endpoint], loc="left", weight="bold", fontsize=10)
        axis.grid(axis="x", alpha=0.18, linewidth=0.8)
        axis.set_axisbelow(True)
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)

    axes[-1, 0].set_xlabel("Material-adjusted cohort difference")
    figure.suptitle(
        "Deng/Vilar LS-viral profile diversity by cohort status",
        weight="bold",
    )

    return figure


def plot_deng_specificity_profile_clusters(cluster_summary: pd.DataFrame) -> Figure:
    """Plot cohort and material composition of Deng/Vilar LS-viral profile clusters."""
    if cluster_summary.empty:
        raise ValueError("Cannot plot an empty Deng specificity profile cluster table.")

    plot_df = cluster_summary.copy()
    for column in ("profile_cluster", "cluster_label", "top_dominant_epitope_id"):
        if column not in plot_df:
            plot_df[column] = ""
        plot_df[column] = plot_df[column].astype(str)
    for column in (
        "sample_count",
        "control_sample_count",
        "previvor_sample_count",
        "survivor_sample_count",
        "blood_sample_count",
        "pbmc_sample_count",
    ):
        if column not in plot_df:
            plot_df[column] = 0
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0)
    plot_df = plot_df.sort_values("profile_cluster").reset_index(drop=True)
    if plot_df.empty:
        raise ValueError("Cannot plot Deng specificity profile clusters without rows.")

    labels = [
        f"{row.profile_cluster}: {row.top_dominant_epitope_id or 'none'}\nn={int(row.sample_count)}"
        for row in plot_df.itertuples()
    ]
    positions = list(range(len(plot_df)))
    xmax = max(1.0, float(plot_df["sample_count"].max()) * 1.12)
    figure_height = max(3.6, 0.55 * len(plot_df) + 1.4)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    figure, axes = plt.subplots(
        1,
        2,
        figsize=(8.2, figure_height),
        layout="constrained",
        sharey=True,
    )
    stacks = [
        (
            axes[0],
            {
                "Control": ("control_sample_count", "#969696"),
                "Previvor": ("previvor_sample_count", "#238b45"),
                "Survivor": ("survivor_sample_count", "#e6550d"),
            },
            "Cohort status",
        ),
        (
            axes[1],
            {
                "Blood": ("blood_sample_count", "#2c7fb8"),
                "PBMCs": ("pbmc_sample_count", "#756bb1"),
            },
            "Input material",
        ),
    ]

    for axis, stack, title in stacks:
        left = pd.Series(0.0, index=plot_df.index)
        for label, (column, color) in stack.items():
            values = plot_df[column].astype(float)
            axis.barh(
                positions,
                values,
                left=left,
                height=0.68,
                color=color,
                label=label,
            )
            left = left + values
        axis.set_title(title, weight="bold")
        axis.set_xlim(0, xmax)
        axis.grid(axis="x", alpha=0.18, linewidth=0.8)
        axis.set_axisbelow(True)
        axis.tick_params(axis="y", length=0)
        for spine in ("top", "right", "left"):
            axis.spines[spine].set_visible(False)
        axis.legend(
            handles=[
                Patch(facecolor=color, label=label)
                for label, (_, color) in stack.items()
            ],
            loc="upper center",
            bbox_to_anchor=(0.5, -0.12),
            frameon=False,
            fontsize=8,
            ncol=len(stack),
        )

    axes[0].set_yticks(positions, labels=labels)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Samples")
    axes[1].set_xlabel("Samples")
    figure.suptitle(
        "Deng/Vilar LS-viral beta profile clusters",
        weight="bold",
    )

    return figure


def plot_deng_specificity_epitope_status_model(status_model: pd.DataFrame) -> Figure:
    """Plot HLA-compatible Deng/Vilar cohort contrasts by LS epitope."""
    if status_model.empty:
        raise ValueError("Cannot plot an empty Deng specificity epitope-status model.")

    plot_df = status_model.copy()
    plot_df = plot_df.loc[plot_df["endpoint"].eq("rarefied_viral_neighbor_beta_groups")].copy()
    if plot_df.empty:
        raise ValueError("Cannot plot Deng epitope-status model without rarefied rows.")

    plot_df["epitope_label"] = plot_df["epitope_id"].map(str) + "\n" + plot_df["hla"].map(str)
    plot_df["observed_material_adjusted_diff"] = pd.to_numeric(
        plot_df["observed_material_adjusted_diff"],
        errors="coerce",
    )
    plot_df["p_value_two_sided"] = pd.to_numeric(
        plot_df["p_value_two_sided"],
        errors="coerce",
    )
    contrast_order = [
        "Previvor_minus_Control",
        "Survivor_minus_Control",
        "Previvor_minus_Survivor",
    ]
    row_order = (
        plot_df.loc[:, ["epitope_id", "hla", "epitope_label"]]
        .drop_duplicates()
        .sort_values(["epitope_id", "hla"])
        ["epitope_label"]
        .tolist()
    )
    values = (
        plot_df.pivot_table(
            index="epitope_label",
            columns="contrast",
            values="observed_material_adjusted_diff",
            aggfunc="mean",
        )
        .reindex(index=row_order, columns=contrast_order)
    )
    p_values = (
        plot_df.pivot_table(
            index="epitope_label",
            columns="contrast",
            values="p_value_two_sided",
            aggfunc="mean",
        )
        .reindex(index=row_order, columns=contrast_order)
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    max_abs = max(0.1, float(values.abs().max().max()))
    figure, axis = plt.subplots(
        figsize=(7.2, max(3.2, 0.55 * len(values) + 1.5)),
        layout="constrained",
    )
    heatmap = axis.imshow(
        values.to_numpy(dtype=float),
        aspect="auto",
        interpolation="nearest",
        cmap=plt.cm.RdYlGn.copy().with_extremes(bad="#dddddd"),
        norm=TwoSlopeNorm(vmin=-max_abs, vcenter=0.0, vmax=max_abs),
    )
    colorbar = figure.colorbar(
        heatmap,
        ax=axis,
        pad=0.03,
        shrink=0.82,
    )
    colorbar.set_label("Adjusted difference", fontsize=9)

    labels = [contrast.replace("_minus_", " - ") for contrast in contrast_order]
    axis.set_xticks(range(len(contrast_order)), labels=labels, rotation=25, ha="right")
    axis.set_yticks(range(len(row_order)), labels=row_order)
    axis.set_title(
        "HLA-compatible LS-viral signal by epitope",
        weight="bold",
        pad=12,
    )

    for row_index, epitope_label in enumerate(values.index):
        for column_index, contrast in enumerate(values.columns):
            diff = values.loc[epitope_label, contrast]
            p_value = p_values.loc[epitope_label, contrast]
            if pd.isna(diff):
                continue
            axis.text(
                column_index,
                row_index,
                f"{float(diff):+.2f}\np={float(p_value):.3f}",
                ha="center",
                va="center",
                fontsize=8,
                color="#252525",
            )

    axis.tick_params(length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)

    return figure


def plot_deng_specificity_beta_group_drivers(
    drivers: pd.DataFrame,
    max_rows: int = 12,
) -> Figure:
    """Plot exact beta groups driving Deng/Vilar cohort contrasts."""
    if drivers.empty:
        raise ValueError("Cannot plot an empty Deng specificity beta-group driver table.")

    plot_df = drivers.copy()
    for column in (
        "observed_material_adjusted_diff",
        "abs_observed_material_adjusted_diff",
    ):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)

    key_columns = ["beta_group_id", "epitope_id", "cdr3b", "trbv", "trbj"]
    top_groups = (
        plot_df.sort_values("abs_observed_material_adjusted_diff", ascending=False)
        .drop_duplicates("beta_group_id")
        .head(max_rows)
        ["beta_group_id"]
    )
    plot_df = plot_df.loc[plot_df["beta_group_id"].isin(top_groups)].copy()
    plot_df["driver_label"] = (
        plot_df["epitope_id"].map(str)
        + " | "
        + plot_df["cdr3b"].map(str)
        + "\n"
        + plot_df["trbv"].map(str)
        + "/"
        + plot_df["trbj"].map(str)
    )
    contrast_order = [
        "Previvor_minus_Control",
        "Survivor_minus_Control",
        "Previvor_minus_Survivor",
    ]
    row_order = (
        plot_df.groupby([*key_columns, "driver_label"], sort=False)[
            "abs_observed_material_adjusted_diff"
        ]
        .max()
        .sort_values(ascending=False)
        .reset_index()["driver_label"]
        .tolist()
    )
    values = (
        plot_df.pivot_table(
            index="driver_label",
            columns="contrast",
            values="observed_material_adjusted_diff",
            aggfunc="mean",
        )
        .reindex(index=row_order, columns=contrast_order)
        .fillna(0.0)
    )

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    max_abs = max(0.05, float(values.abs().max().max()))
    figure, axis = plt.subplots(
        figsize=(8.4, max(4.4, 0.42 * len(values) + 1.9)),
        layout="constrained",
    )
    heatmap = axis.imshow(
        values.to_numpy(dtype=float),
        aspect="auto",
        interpolation="nearest",
        cmap=plt.cm.RdYlGn.copy().with_extremes(bad="#dddddd"),
        norm=TwoSlopeNorm(vmin=-max_abs, vcenter=0.0, vmax=max_abs),
    )
    colorbar = figure.colorbar(heatmap, ax=axis, pad=0.02, shrink=0.85)
    colorbar.set_label("Adjusted difference", fontsize=9)

    labels = [contrast.replace("_minus_", " - ") for contrast in contrast_order]
    axis.set_xticks(range(len(contrast_order)), labels=labels, rotation=25, ha="right")
    axis.set_yticks(range(len(row_order)), labels=row_order, fontsize=8)
    axis.set_title(
        "Exact TCRbeta groups driving LS-viral status shifts",
        weight="bold",
        pad=12,
    )

    for row_index, driver_label in enumerate(values.index):
        for column_index, contrast in enumerate(values.columns):
            axis.text(
                column_index,
                row_index,
                f"{values.loc[driver_label, contrast]:+.2f}",
                ha="center",
                va="center",
                fontsize=7,
                color="#252525",
            )

    axis.tick_params(length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)

    return figure


def plot_deng_structure_priority_queue(
    priority_queue: pd.DataFrame,
    max_rows: int = 12,
) -> Figure:
    """Plot the next Deng-supported LS-vs-viral structures to consider."""
    if priority_queue.empty:
        raise ValueError("Cannot plot an empty Deng structure-priority queue.")

    plot_df = priority_queue.head(max_rows).iloc[::-1].copy()
    plot_df["structure_priority_score"] = pd.to_numeric(
        plot_df["structure_priority_score"],
        errors="coerce",
    ).fillna(0)

    colors = (
        plot_df["priority_tier"]
        .map(
            {
                "ready_non_cmv": "#238b45",
                "ready_public_cmv": "#fd8d3c",
                "already_modeled": "#2c7fb8",
                "blocked_missing_alpha": "#969696",
            }
        )
        .fillna("#969696")
    )
    labels = [
        f"{row.epitope_id} vs {row.viral_antigen_species} {row.viral_epitope}\n"
        f"{row.cdr3b}  {row.trbv}/{row.trbj}"
        for row in plot_df.itertuples()
    ]

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    figure_height = max(4.0, 0.44 * len(plot_df) + 1.8)
    figure, axis = plt.subplots(figsize=(9.4, figure_height), layout="constrained")
    positions = list(range(len(plot_df)))

    axis.barh(
        positions,
        plot_df["structure_priority_score"],
        color=colors,
        height=0.68,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.structure_priority_score) + 0.15,
            index,
            f"{int(row.sample_count)} donors",
            va="center",
            ha="left",
            fontsize=8,
        )

    axis.set_yticks(positions, labels=labels)
    axis.set_xlabel("Structure-priority score")
    axis.set_title(
        "Deng-supported LS-vs-viral structures to model next",
        weight="bold",
        pad=12,
    )
    axis.legend(
        handles=[
            Patch(facecolor="#238b45", label="ready, non-CMV"),
            Patch(facecolor="#fd8d3c", label="ready, public CMV"),
            Patch(facecolor="#2c7fb8", label="already modeled"),
            Patch(facecolor="#969696", label="missing paired alpha"),
        ],
        loc="lower right",
        frameon=False,
        fontsize=8,
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_beta_driver_structure_queue(
    queue: pd.DataFrame,
    max_rows: int = 12,
) -> Figure:
    """Plot Deng exact-beta drivers with structure-ready viral candidates."""
    if queue.empty:
        raise ValueError("Cannot plot an empty Deng beta-driver structure queue.")

    plot_df = queue.head(max_rows).iloc[::-1].reset_index(drop=True)
    for column in ("driver_observed_material_adjusted_diff", "driver_abs_adjusted_diff"):
        plot_df[column] = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
    for column in ("ready_for_new_boltz", "already_boltz_modeled"):
        plot_df[column] = plot_df[column].astype(bool)

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    colors = [
        "#238b45" if ready else "#969696" if modeled else "#e6550d"
        for ready, modeled in zip(
            plot_df["ready_for_new_boltz"],
            plot_df["already_boltz_modeled"],
        )
    ]
    labels = [
        (
            f"{row.epitope_id} -> {row.viral_antigen_species} "
            f"{row.viral_epitope}\n{row.cdr3b} {row.trbv}/{row.trbj}"
        )
        for row in plot_df.itertuples()
    ]

    figure, axis = plt.subplots(
        figsize=(8.2, max(4.2, 0.5 * len(plot_df) + 1.3)),
        layout="constrained",
    )
    positions = list(range(len(plot_df)))
    axis.barh(
        positions,
        plot_df["driver_abs_adjusted_diff"],
        color=colors,
        height=0.62,
    )
    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.driver_abs_adjusted_diff) + 0.003,
            index,
            f"{float(row.driver_observed_material_adjusted_diff):+.3f}",
            va="center",
            ha="left",
            fontsize=8,
        )

    max_x = max(0.1, float(plot_df["driver_abs_adjusted_diff"].max()))
    axis.set_yticks(positions, labels=labels, fontsize=8)
    axis.set_xlim(0, max_x * 1.2)
    axis.set_xlabel("Strongest exact-beta adjusted status difference")
    axis.set_title(
        "Deng-supported exact TCRbeta drivers for structure modeling",
        weight="bold",
        pad=12,
    )
    axis.legend(
        handles=[
            Patch(facecolor="#238b45", label="ready"),
            Patch(facecolor="#969696", label="already modeled"),
            Patch(facecolor="#e6550d", label="blocked / deprioritized"),
        ],
        frameon=False,
        loc="lower right",
        fontsize=8,
    )
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def plot_deng_boltz_decision_summary(decision: pd.DataFrame) -> Figure:
    """Plot native and reciprocal cross-dock CDR3-beta footprint overlap."""
    if decision.empty:
        raise ValueError("Cannot plot an empty Deng Boltz decision summary.")

    plot_df = decision.sort_values("rank", ascending=False).copy()
    metrics = (
        ("native_ls_vs_viral_cdr3b_pos_j", "native J", "#de6a5f"),
        ("ls_tcr_to_viral_cdr3b_pos_j_to_native", "LS->viral J", "#f2a65a"),
        ("viral_tcr_to_ls_cdr3b_pos_j_to_native", "viral->RNF43 J", "#2c7fb8"),
    )
    labels = [f"{row.pair}\n{row.interpretation}" for row in plot_df.itertuples()]

    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(3.5, 0.72 * len(plot_df) + 1.5)
    figure, axis = plt.subplots(figsize=(9.6, figure_height), layout="constrained")
    y_positions = list(range(len(plot_df)))
    offsets = (-0.22, 0.0, 0.22)

    for offset, (column, label, color) in zip(offsets, metrics):
        values = pd.to_numeric(plot_df[column], errors="coerce").fillna(0.0)
        axis.barh(
            [position + offset for position in y_positions],
            values,
            height=0.18,
            color=color,
            label=label,
        )
        for position, value in zip(y_positions, values):
            axis.text(
                float(value) + 0.02,
                position + offset,
                f"{float(value):.2f}",
                va="center",
                ha="left",
                fontsize=8,
            )

    axis.set_yticks(y_positions, labels=labels)
    axis.set_xlim(0, 1.08)
    axis.set_xlabel("CDR3-beta peptide-position Jaccard")
    axis.set_title(
        "Deng RNF43 Boltz native and cross-dock footprint overlap",
        weight="bold",
        pad=12,
    )
    axis.legend(loc="lower right", frameon=False, fontsize=8)
    axis.grid(axis="x", alpha=0.18, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    return figure


def _cohort_epitope_values(
    cohort_df: pd.DataFrame,
    plot_df: pd.DataFrame,
    status: str,
    material: str,
) -> list[float]:
    subset = cohort_df.loc[
        cohort_df["cohort_status"].eq(status) & cohort_df["input_material"].eq(material)
    ]
    values = subset.groupby("epitope_key", sort=False)["viral_neighbor_match_rows"].sum()
    return [float(values.get(key, 0.0)) for key in plot_df["epitope_key"]]


def save_structure_decoy_clinical_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Boltz decoy clinical-context figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_clinical_source_enrichment_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the clinical source-enrichment figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_feature_enrichment_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the broad recurrent viral-neighbor feature-enrichment figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_stratified_null_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the broad recurrent viral-neighbor stratified-null figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_state_enrichment_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac cell-vs-clonotype state-enrichment figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_antigen_pan_t_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac antigen-specific versus pan-T figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_antigen_beta_group_driver_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac antigen beta-group driver figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_antigen_beta_group_driver_state_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac antigen beta-group driver-state figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_antigen_beta_group_driver_state_enrichment_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac antigen beta-driver state-enrichment figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_duzagac_antigen_beta_group_well_mode_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Duzagac antigen beta-group well-mode figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_rcc_vaccine_viral_beta_summary_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the RCC vaccine viral beta-chain summary figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_hnscc_tg4050_exact_viral_report_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the TG4050 exact public viral beta-chain report figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_pdac_vaccine_viral_trajectory_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the PDAC vaccine viral trajectory figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_soton_dmmr_crc_overlap_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the SOTON dMMR CRC overlap figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_nsclc_antigen_cell_type_context_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the TCRi NSCLC antigen cell-type context figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_nsclc_mana_viral_distance_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the TCRi NSCLC MANA-to-viral distance figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_nsclc_mana_viral_distance_null_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the TCRi NSCLC MANA-to-viral distance-null figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_nsclc_public_viral_overlay_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the TCRi NSCLC public viral overlay figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_all_cell_public_viral_prepost_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the all-cell TCRi public viral pre/post figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_tcri_all_cell_rarefied_prepost_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the rarefied all-cell TCRi pre/post delta figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_clinical_signal_dashboard_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the LS-vs-viral clinical-signal dashboard figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_robustness_dashboard_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-neighbor robustness dashboard figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_target_summary_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-target summary figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_species_sensitivity_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-species sensitivity figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_epitope_sensitivity_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-epitope sensitivity figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_target_sensitivity_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-target sensitivity figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_sample_sensitivity_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-sample sensitivity figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_vdjdb_sensitivity_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral VDJdb-confidence sensitivity figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_recurrent_viral_sample_burden_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the recurrent viral-neighbor sample-burden figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_beta_atlas_sample_burden_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar beta-atlas sample-burden figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_beta_atlas_cohort_burden_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar beta-atlas cohort-burden figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_beta_atlas_hla_epitope_summary_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar HLA-compatible epitope-summary figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_beta_atlas_hla_beta_group_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar HLA-compatible beta-group figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_heatmap_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar specificity-profile heatmap."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_status_model_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar specificity status-model figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_diversity_model_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng LS-viral diversity-status model figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_profile_cluster_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar profile-cluster composition figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_epitope_status_model_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar epitope status-model figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_specificity_beta_group_driver_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng/Vilar beta-group driver figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_structure_priority_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng-supported structure-priority figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_beta_driver_structure_queue_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng exact-beta driver structure queue figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_deng_boltz_decision_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the Deng Boltz cross-dock decision figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_structure_decoy_clone_clinical_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the clone-level Boltz decoy clinical-context figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def save_structure_decoy_clone_decision_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save the compact clone-level Boltz support decision figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    return out


def _plot_clinical_signal_null_panel(
    axis,
    null: pd.DataFrame,
    title: str,
    max_fraction: float,
    show_y_labels: bool,
) -> None:
    plot_df = _ordered_clinical_signal_null(null)
    observed = pd.to_numeric(plot_df["observed_fraction"], errors="coerce").fillna(0)
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).fillna(1)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce").fillna(0) / viral_total
    )
    null_p05 = pd.to_numeric(plot_df["null_p05_positive"], errors="coerce").fillna(0) / viral_total
    null_p95 = pd.to_numeric(plot_df["null_p95_positive"], errors="coerce").fillna(0) / viral_total
    y_positions = list(range(len(plot_df)))

    axis.hlines(
        y_positions,
        null_p05,
        null_p95,
        color="#9e9e9e",
        linewidth=5,
        alpha=0.7,
        zorder=1,
    )
    axis.scatter(null_median, y_positions, color="#525252", s=35, zorder=2)
    axis.scatter(
        observed,
        y_positions,
        color="#2c7fb8",
        edgecolor="white",
        linewidth=0.8,
        s=58,
        zorder=3,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.007,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=7.5,
        )

    y_labels = plot_df["feature_label"].tolist() if show_y_labels else []
    axis.set_yticks(y_positions, labels=y_labels)
    axis.invert_yaxis()
    axis.set_xlim(0, max_fraction)
    axis.set_xlabel("Fraction")
    axis.set_title(title, pad=9, weight="bold")
    axis.grid(axis="x", alpha=0.16, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)


def _plot_boltz_support_funnel(axis, context: pd.DataFrame) -> None:
    total = max(1, len(context))
    has_candidate = (
        context["has_viral_candidate"].map(_truthy)
        if "has_viral_candidate" in context
        else pd.Series([True] * len(context))
    )
    decoy_tested = (
        pd.to_numeric(
            context["decoy_candidate_count"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    observed = (
        pd.to_numeric(
            context["observed_decoy_candidate_count"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    beat_decoys = (
        pd.to_numeric(
            context["beat_all_decoy_candidate_count"],
            errors="coerce",
        )
        .fillna(0)
        .gt(0)
    )
    rows = [
        ("Viral\ncandidate", int(has_candidate.sum()), "#969696"),
        ("Decoy\ntested", int(decoy_tested.sum()), "#756bb1"),
        ("Observed\ncross-dock", int(observed.sum()), "#2c7fb8"),
        ("Beats\nwrong pMHC", int(beat_decoys.sum()), "#238b45"),
    ]
    y_positions = list(range(len(rows)))

    axis.barh(
        y_positions,
        [count for _, count, _ in rows],
        color=[color for _, _, color in rows],
        height=0.55,
    )
    for index, (_, count, _) in enumerate(rows):
        axis.text(
            count + 0.18,
            index,
            f"{count}/{total}",
            va="center",
            ha="left",
            fontsize=8.5,
            color="#252525",
        )

    axis.set_yticks(y_positions, labels=[label for label, _, _ in rows])
    axis.invert_yaxis()
    axis.set_xlim(0, total + 1.4)
    axis.set_xlabel("LS clones")
    axis.set_title("C. Boltz subset", pad=9, weight="bold")
    axis.grid(axis="x", alpha=0.16, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)


def _plot_recurrent_viral_sensitivity_panel(
    axis,
    plot_df: pd.DataFrame,
    withheld_column: str,
    all_label: str,
    title: str,
    color: str,
    max_fraction: float,
) -> None:
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_median = (
        pd.to_numeric(plot_df["null_median_positive"], errors="coerce") / viral_total
    ).fillna(0)
    null_p05 = (pd.to_numeric(plot_df["null_p05_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )
    y_positions = list(range(len(plot_df)))

    axis.hlines(
        y_positions,
        null_p05,
        null_p95,
        color="#9e9e9e",
        linewidth=5,
        alpha=0.7,
        zorder=1,
    )
    axis.scatter(null_median, y_positions, color="#525252", s=35, zorder=2)
    axis.scatter(
        observed,
        y_positions,
        color=color,
        edgecolor="white",
        linewidth=0.8,
        s=58,
        zorder=3,
    )

    for index, row in enumerate(plot_df.itertuples()):
        axis.text(
            float(row.observed_fraction) + 0.007,
            index,
            f"{int(row.observed_positive)}/{int(row.viral_neighbor_total)}",
            va="center",
            ha="left",
            fontsize=7.5,
        )

    labels = [
        all_label if label == "none" else f"without {label}"
        for label in plot_df[withheld_column].astype(str)
    ]
    axis.set_yticks(y_positions, labels=labels)
    axis.set_xlim(0, max_fraction)
    axis.set_xlabel("Any-blood fraction")
    axis.set_title(title, pad=9, weight="bold")
    axis.grid(axis="x", alpha=0.16, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)


def _matched_null_max_fraction(*tables: pd.DataFrame) -> float:
    maxima = []
    for table in tables:
        plot_df = _ordered_clinical_signal_null(table)
        viral_total = pd.to_numeric(
            plot_df["viral_neighbor_total"],
            errors="coerce",
        ).fillna(1)
        null_p95 = (
            pd.to_numeric(plot_df["null_p95_positive"], errors="coerce").fillna(0) / viral_total
        )
        observed = pd.to_numeric(
            plot_df["observed_fraction"],
            errors="coerce",
        ).fillna(0)
        maxima.extend([float(null_p95.max()), float(observed.max())])

    return min(1.0, max(max(maxima) + 0.05, 0.12))


def _recurrent_viral_sensitivity_max_fraction(plot_df: pd.DataFrame) -> float:
    viral_total = pd.to_numeric(
        plot_df["viral_neighbor_total"],
        errors="coerce",
    ).replace(0, pd.NA)
    observed = pd.to_numeric(
        plot_df["observed_fraction"],
        errors="coerce",
    ).fillna(0)
    null_p95 = (pd.to_numeric(plot_df["null_p95_positive"], errors="coerce") / viral_total).fillna(
        0
    )

    return float(max(observed.max(), null_p95.max()))


def _ordered_clinical_signal_null(null: pd.DataFrame) -> pd.DataFrame:
    order = {feature_id: index for index, feature_id in enumerate(CLINICAL_SIGNAL_FEATURE_ORDER)}
    return (
        null.loc[null["feature_id"].isin(order)]
        .assign(_order=lambda df: df["feature_id"].map(order))
        .sort_values("_order")
        .reset_index(drop=True)
    )


def _ordered_recurrent_viral_sensitivity(
    sensitivity: pd.DataFrame,
    withheld_column: str,
    feature_id: str = "any_blood",
    max_rows: int | None = None,
) -> pd.DataFrame:
    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        return plot_df

    plot_df["_baseline"] = plot_df[withheld_column].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", withheld_column],
        ascending=[False, False, True],
    )
    if max_rows is not None:
        plot_df = plot_df.head(max_rows)

    return plot_df.iloc[::-1].reset_index(drop=True)


def _save_figures(
    figures: dict[str, Figure],
    outputs: dict[str, str],
    out_dir: Path,
    dpi: int = 180,
) -> dict[str, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)

    paths = {}
    for name, figure in figures.items():
        path = out_dir / outputs[name]
        figure.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        paths[name] = path

    return paths


def _clone_label(clone_id: object) -> str:
    return str(clone_id).rsplit(":", 1)[-1]


def _clinical_clone_label(row: object) -> str:
    clone = _clone_label(row.ls_clone_id)
    viral = str(row.best_viral_antigen_species)
    epitope = str(row.best_viral_epitope)
    best = "no viral candidate" if viral == "" else f"{viral} {epitope}"
    return f"{clone}\n{row.ls_epitope} -> {best}"


def _truthy(value: object) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes"}


def _rcc_patient_sort_key(patient_id: object) -> tuple[int, str]:
    text = str(patient_id)
    suffix = text.removeprefix("RCC")
    return (int(suffix), text) if suffix.isdigit() else (999, text)


def _rcc_phenotype_sort_key(phenotype: object) -> int:
    return {
        "CD4": 0,
        "CD8": 1,
        "Unresolved": 2,
    }.get(str(phenotype), 99)


def _pdac_timepoint_sort_values(values: pd.Series) -> pd.Series:
    if values.name != "timepoint":
        return values

    return values.fillna("").astype(str).map(_pdac_timepoint_sort_key)


def _pdac_timepoint_sort_key(timepoint: str) -> tuple[int, int, str]:
    if timepoint == "presurgery":
        return 0, 0, timepoint
    if timepoint == "atezo":
        return 1, 0, timepoint

    for order, prefix in ((2, "pcv"), (3, "mFOL"), (4, "followup")):
        if timepoint.startswith(prefix):
            suffix = timepoint.removeprefix(prefix)
            index = int(suffix or 0) if suffix.isdigit() else 0
            return order, index, timepoint

    return 99, 0, timepoint


def _rank_offsets(ranks: pd.Series) -> pd.Series:
    count = len(ranks)
    if count <= 1:
        return pd.Series([0.0] * count, index=ranks.index)

    spread = 0.42
    return pd.Series(
        [
            spread * (index - (count - 1) / 2) / (count - 1)
            for index in range(count)
        ],
        index=ranks.index,
    )


def _species_color_lookup(species: pd.Series) -> dict[str, str]:
    palette = {
        "CMV": "#2c7fb8",
        "EBV": "#e6550d",
        "HIV-1": "#525252",
        "HSV-2": "#dd1c77",
        "HCV": "#8c6d31",
        "InfluenzaA": "#31a354",
        "Other": "#969696",
        "SARS-CoV-2": "#756bb1",
        "YFV": "#d95f0e",
    }
    return {
        species_name: palette.get(species_name, "#969696")
        for species_name in sorted(set(species))
    }


def _parse_state_counts(value: object) -> dict[str, int]:
    counts = {}
    for field in str(value).split(";"):
        state, sep, count = field.rpartition(":")
        if not sep:
            continue
        try:
            parsed_count = int(float(count))
        except ValueError:
            continue
        if state and parsed_count > 0:
            counts[state] = parsed_count

    return counts


def _well_mode_label_offset(
    plot_df: pd.DataFrame,
    effective_count: float,
    top_fraction: float,
) -> float:
    close = (
        (plot_df["beta_group_effective_count"] - effective_count).abs().le(0.05)
        & (plot_df["dominant_beta_group_cell_fraction"] - top_fraction).abs().le(0.02)
    )
    rank = int(
        plot_df.loc[
            close
            & (
                plot_df["dominant_beta_group_cell_fraction"].gt(top_fraction)
                | (
                    plot_df["dominant_beta_group_cell_fraction"].eq(top_fraction)
                    & plot_df["beta_group_effective_count"].lt(effective_count)
                )
            )
        ].shape[0]
    )
    offsets = (-0.018, 0.018, -0.036, 0.036)
    return offsets[rank % len(offsets)] if int(close.sum()) > 1 else 0.0


def _state_color_lookup(states: list[str]) -> dict[str, str]:
    palette = {
        "Tap": "#dd1c77",
        "Tcm": "#2c7fb8",
        "Tefex": "#e6550d",
        "Tem": "#238b45",
        "Tex": "#756bb1",
        "Tnp": "#969696",
        "Tprol": "#cb181d",
        "Treg-like": "#8c6d31",
    }
    return {state: palette.get(state, "#bdbdbd") for state in states}


def _structure_clinical_label(row: dict[str, object]) -> str:
    return (
        f"{int(row['candidate_rank'])}. {row['ls_epitope']} / "
        f"{row['viral_antigen_species']} {row['viral_epitope']}"
    )


def _structure_decoy_clone_label(row: dict[str, object]) -> str:
    clone = _clone_label(row["ls_clone_id"])
    if str(row["best_decoy_viral_antigen_species"]):
        best = f"{row['best_decoy_viral_antigen_species']} {row['best_decoy_viral_epitope']}"
    else:
        best = f"{row['best_viral_antigen_species']} {row['best_viral_epitope']}"

    return f"{clone}\n{row['ls_epitope']} -> {best}"


def _structure_decoy_signal_color(signal: object) -> str:
    return {
        "all_observed_beat_decoys": "#238b45",
        "some_observed_decoy_ge": "#cb181d",
        "decoys_only": "#bdbdbd",
        "not_tested": "#f0f0f0",
    }.get(str(signal), "#bdbdbd")


def plot_positive_clones(positive_clones: pd.DataFrame) -> Figure:
    """Plot exact viral reuse counts by LS clone."""
    plot_df = positive_clones.sort_values(
        ["positive_count", "ls_clone_id"],
        ascending=[True, False],
    )
    labels = [
        f"{row.ls_epitope}\n{row.ls_hla}\n{row.ls_clone_id.rsplit(':', 1)[-1]}"
        for row in plot_df.itertuples()
    ]

    return _barh(
        values=plot_df["positive_count"].tolist(),
        labels=labels,
        color="#2c7fb8",
        xlabel="Exact viral CDR3-beta hits",
        title="Lynch syndrome TCRs with viral exact-reuse hits",
        annotate=lambda value: f"{int(value)}",
        xmax=max(3, int(plot_df["positive_count"].max()) + 1),
    )


def plot_positive_viral_species(positive_viral_species: pd.DataFrame) -> Figure:
    """Plot exact viral reuse counts by viral species."""
    plot_df = positive_viral_species.sort_values(
        ["positive_count", "viral_antigen_species"],
        ascending=[True, False],
    )

    return _barh(
        values=plot_df["positive_count"].tolist(),
        labels=plot_df["viral_antigen_species"].tolist(),
        color="#31a354",
        xlabel="Exact viral CDR3-beta hits",
        title="Viral species among exact-reuse positives",
        annotate=lambda value: f"{int(value)}",
        xmax=max(3, int(plot_df["positive_count"].max()) + 1),
    )


def plot_baseline_leaderboard(baseline_leaderboard: pd.DataFrame) -> Figure:
    """Plot average precision by non-TCR benchmark score."""
    plot_df = baseline_leaderboard.sort_values(
        ["average_precision", "score_name"],
        ascending=[True, False],
    )
    labels = [label.removeprefix("score_") for label in plot_df["score_name"]]

    return _barh(
        values=plot_df["average_precision"].tolist(),
        labels=labels,
        color="#756bb1",
        xlabel="Average precision",
        title="Peptide-only benchmark sanity scores",
        annotate=lambda value: f"{value:.3f}",
        xmax=1.05,
    )


def _barh(
    values: list[float],
    labels: list[str],
    color: Color,
    xlabel: str,
    title: str,
    annotate: Callable[[float], str],
    xmax: float,
) -> Figure:
    _use_matplotlib_agg()

    import matplotlib.pyplot as plt

    figure_height = max(2.8, 0.52 * len(labels) + 1.35)
    figure, axis = plt.subplots(figsize=(7.2, figure_height), layout="constrained")
    axis.barh(range(len(values)), values, color=color, height=0.62)

    axis.set_yticks(range(len(labels)), labels=labels)
    axis.set_xlim(0, xmax)
    axis.set_xlabel(xlabel)
    axis.set_title(title, pad=12, weight="bold")
    axis.grid(axis="x", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    for index, value in enumerate(values):
        axis.text(
            value + xmax * 0.02,
            index,
            annotate(value),
            va="center",
            ha="left",
            fontsize=9,
        )

    return figure


def _use_matplotlib_agg() -> None:
    import matplotlib

    matplotlib.use("Agg")
