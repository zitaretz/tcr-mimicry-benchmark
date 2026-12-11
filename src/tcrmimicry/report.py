"""Small report tables for LS-vs-viral outputs."""

from __future__ import annotations

import pandas as pd

from tcrmimicry.baselines import BENCHMARK_LEADERBOARD_SCORE_COLUMNS

REPORT_OVERVIEW_COLUMNS = (
    "ls_clones",
    "positive_ls_clones",
    "positive_examples",
    "control_examples",
    "positive_hla_match_count",
    "control_hla_match_count",
    "positive_viral_species",
    "positive_peptide_edit_similarity_median",
    "control_peptide_edit_similarity_median",
    "best_baseline_score",
    "best_average_precision",
    "best_roc_auc",
)

REPORT_POSITIVE_CLONE_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "positive_count",
    "positive_hla_match_count",
    "control_count",
)

REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS = (
    "viral_antigen_species",
    "positive_count",
    "unique_ls_clones",
    "unique_viral_peptides",
    "median_peptide_edit_similarity",
)

REPORT_BASELINE_LEADERBOARD_COLUMNS = (
    "rank",
    "score_name",
    "average_precision",
    "roc_auc",
    "precision_at_positives",
    "positive_median",
    "negative_median",
)

NEIGHBOR_TOP_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "neighbor_rank",
    "viral_antigen_species",
    "viral_epitope",
    "viral_source_record",
    "viral_hla",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
    "trbv_match",
    "trbj_match",
    "peptide_edit_similarity",
)

NEIGHBOR_CLONE_SUMMARY_COLUMNS = (
    "ls_clone_id",
    "ls_epitope",
    "ls_hla",
    "neighbor_count",
    "closest_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "trbv_match_count",
    "trbj_match_count",
    "unique_viral_species",
    "unique_viral_peptides",
)

NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS = (
    "viral_antigen_species",
    "neighbor_count",
    "unique_ls_clones",
    "unique_viral_peptides",
    "closest_cdr3b_edit_distance",
    "median_cdr3b_edit_similarity",
    "median_peptide_edit_similarity",
)

CANDIDATE_REPORT_COLUMNS = (
    "rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_hla",
    "viral_antigen_species",
    "viral_epitope",
    "viral_hla",
    "best_cdr3b_edit_distance",
    "best_cdr3b_edit_similarity",
    "best_peptide_edit_similarity",
    "same_trbv",
    "same_trbj",
    "exact_cdr3b_reuse",
    "likely_public_cmv",
    "chain_context_level",
    "tcr_pmhc_model_ready",
    "missing_inputs",
    "interpretation",
)

CANDIDATE_MISSING_INPUT_COLUMNS = (
    "missing_input",
    "candidate_count",
)

DENG_BOLTZ_DECISION_SUMMARY_COLUMNS = (
    "rank",
    "candidate_id",
    "ls_clone_id",
    "pair",
    "viral_antigen_species",
    "sample_count",
    "native_ls_vs_viral_cdr3b_pos_j",
    "native_ls_vs_viral_cdr3b_pair_j",
    "ls_tcr_to_viral_iptm",
    "ls_tcr_to_viral_cdr3b_pos_j_to_native",
    "ls_tcr_to_viral_cdr3b_pair_j_to_native",
    "viral_tcr_to_ls_iptm",
    "viral_tcr_to_ls_cdr3b_pos_j_to_native",
    "viral_tcr_to_ls_cdr3b_pair_j_to_native",
    "min_crossdock_iptm",
    "mean_cdr3b_pos_j",
    "min_exact_cdr3b_pair_j",
    "interpretation",
)

BOLTZ_CASE_FIGURES = (
    (
        "Native RNF43-3/YFV overlay",
        "../figures/ls_viral_boltz_first_pair_overlay.png",
    ),
    (
        "Native CDR3-peptide contact footprint",
        "../figures/ls_viral_boltz_first_contact_footprint.png",
    ),
    (
        "Native and cross-docked CDR3-peptide contacts",
        "../figures/ls_viral_boltz_native_cross_dock_contacts.png",
    ),
)

MODEL_INPUT_SUMMARY_COLUMNS = (
    "target_context",
    "model_input_status",
    "model_count",
    "candidate_count",
)

READY_MODEL_INPUT_COLUMNS = (
    "model_input_id",
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "alphafold3_json",
    "multichain_fasta",
)

READY_MODEL_PAIR_COLUMNS = (
    "selection_rank",
    "selected_for_first_batch",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "ls_model_input_id",
    "viral_model_input_id",
    "ls_peptide",
    "viral_peptide",
    "hla",
    "ls_alphafold3_json",
    "viral_alphafold3_json",
    "ls_multichain_fasta",
    "viral_multichain_fasta",
)

TOP_READY_MODEL_INPUT_COLUMNS = (
    "selection_rank",
    "batch_name",
    *READY_MODEL_INPUT_COLUMNS,
)

BLOCKED_MODEL_INPUT_COLUMNS = (
    "model_id",
    "candidate_id",
    "target_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_label",
    "peptide",
    "hla",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "missing_inputs",
)

MODEL_CONTEXT_ORDER = {
    "ls": 0,
    "viral": 1,
}

MODEL_INPUT_STATUS_ORDER = {
    "ready": 0,
    "missing_inputs": 1,
}


def build_candidate_report(
    candidate_shortlist: pd.DataFrame,
    structure_readiness: pd.DataFrame,
) -> pd.DataFrame:
    """Build a compact report from candidate shortlist and readiness rows."""
    if candidate_shortlist.empty:
        return pd.DataFrame(columns=CANDIDATE_REPORT_COLUMNS)

    readiness_columns = [
        "candidate_id",
        "chain_context_level",
        "tcr_pmhc_model_ready",
        "missing_inputs",
    ]
    report = candidate_shortlist.merge(
        structure_readiness.loc[:, readiness_columns],
        on="candidate_id",
        how="left",
    ).sort_values(
        [
            "triage_score",
            "best_cdr3b_edit_distance",
            "best_peptide_edit_similarity",
            "candidate_id",
        ],
        ascending=[False, True, False, True],
    )
    report = report.assign(
        rank=range(1, len(report) + 1),
        interpretation=lambda df: [
            _candidate_interpretation(row) for row in df.to_dict("records")
        ],
    )

    return report.loc[:, CANDIDATE_REPORT_COLUMNS].reset_index(drop=True)


def render_candidate_markdown(
    candidate_report: pd.DataFrame,
    max_rows: int = 10,
) -> str:
    """Render a readable Markdown report for ranked LS-vs-viral candidates."""
    if max_rows <= 0:
        raise ValueError("max_rows must be positive.")

    lines = [
        "# LS-vs-viral candidate report",
        "",
    ]
    if candidate_report.empty:
        lines.append("No LS-vs-viral candidates passed the shortlist filters.")
        return "\n".join(lines) + "\n"

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Candidate pairs: {len(candidate_report)}",
            f"- Exact CDR3-beta reuse pairs: {_count_bool(candidate_report, 'exact_cdr3b_reuse')}",
            f"- Same-HLA pairs: {_count_same_hla(candidate_report)}",
            f"- Public CMV NLVPMVATV pairs: {_count_bool(candidate_report, 'likely_public_cmv')}",
            f"- TCR-pMHC model-ready pairs: {_count_bool(candidate_report, 'tcr_pmhc_model_ready')}",
            "",
            "## Top candidates",
            "",
            "| Rank | LS clone | Viral target | HLA | CDR3-beta | Evidence | Modeling |",
            "| ---: | --- | --- | --- | --- | --- | --- |",
        ]
    )

    for row in candidate_report.head(max_rows).to_dict("records"):
        lines.append(_candidate_markdown_row(row))

    missing_inputs = summarize_missing_modeling_inputs(candidate_report)
    lines.extend(
        [
            "",
            "## Missing modeling inputs",
            "",
        ]
    )
    if missing_inputs.empty:
        lines.append("- None")
    else:
        lines.extend(
            [
                "| Missing input | Candidate pairs |",
                "| --- | ---: |",
            ]
        )
        for row in missing_inputs.to_dict("records"):
            lines.append(
                "| "
                + " | ".join(
                    [
                        _markdown_cell(row["missing_input"]),
                        str(row["candidate_count"]),
                    ]
                )
                + " |"
            )

    return "\n".join(lines) + "\n"


def summarize_missing_modeling_inputs(candidate_report: pd.DataFrame) -> pd.DataFrame:
    """Count missing structure-modeling inputs across candidate rows."""
    if candidate_report.empty:
        return pd.DataFrame(columns=CANDIDATE_MISSING_INPUT_COLUMNS)

    missing = []
    for value in candidate_report["missing_inputs"]:
        missing.extend(part.strip() for part in _text(value).split(";") if part.strip())

    if not missing:
        return pd.DataFrame(columns=CANDIDATE_MISSING_INPUT_COLUMNS)

    return (
        pd.Series(missing, name="missing_input")
        .value_counts()
        .rename_axis("missing_input")
        .reset_index(name="candidate_count")
        .loc[:, CANDIDATE_MISSING_INPUT_COLUMNS]
        .sort_values(["candidate_count", "missing_input"], ascending=[False, True])
        .reset_index(drop=True)
    )


def build_deng_boltz_decision_summary(
    native_overlap: pd.DataFrame,
    cross_dock_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize Deng native and cross-dock footprints in one row per pair."""
    if native_overlap.empty or cross_dock_summary.empty:
        return pd.DataFrame(columns=DENG_BOLTZ_DECISION_SUMMARY_COLUMNS)

    context_column = (
        "structure_context"
        if "structure_context" in cross_dock_summary.columns
        else "target_context"
    )
    cross_by_key = {
        (str(row["candidate_id"]), str(row[context_column])): row
        for row in cross_dock_summary.to_dict("records")
    }

    rows = []
    for row in native_overlap.to_dict("records"):
        ls_to_viral = cross_by_key.get(
            (str(row["candidate_id"]), "ls_tcr_on_viral_pmhc")
        )
        viral_to_ls = cross_by_key.get(
            (str(row["candidate_id"]), "viral_tcr_on_ls_pmhc")
        )
        if ls_to_viral is None or viral_to_ls is None:
            continue

        native_pos = float(row["cdr3b_peptide_position_jaccard"])
        ls_to_viral_pos = float(
            ls_to_viral["cdr3b_peptide_position_jaccard_to_native_source"]
        )
        viral_to_ls_pos = float(
            viral_to_ls["cdr3b_peptide_position_jaccard_to_native_source"]
        )
        min_iptm = min(float(ls_to_viral["iptm"]), float(viral_to_ls["iptm"]))
        min_pair = min(
            float(row["cdr3b_position_pair_jaccard"]),
            float(ls_to_viral["cdr3b_position_pair_jaccard_to_native_source"]),
            float(viral_to_ls["cdr3b_position_pair_jaccard_to_native_source"]),
        )
        mean_pos = (native_pos + ls_to_viral_pos + viral_to_ls_pos) / 3

        rows.append(
            {
                "rank": int(row["selection_rank"]),
                "candidate_id": row["candidate_id"],
                "ls_clone_id": row["ls_clone_id"],
                "pair": f"{row['ls_epitope']} / {row['viral_antigen_species']}",
                "viral_antigen_species": row["viral_antigen_species"],
                "sample_count": int(row.get("sample_count", 0)),
                "native_ls_vs_viral_cdr3b_pos_j": native_pos,
                "native_ls_vs_viral_cdr3b_pair_j": float(
                    row["cdr3b_position_pair_jaccard"]
                ),
                "ls_tcr_to_viral_iptm": float(ls_to_viral["iptm"]),
                "ls_tcr_to_viral_cdr3b_pos_j_to_native": ls_to_viral_pos,
                "ls_tcr_to_viral_cdr3b_pair_j_to_native": float(
                    ls_to_viral["cdr3b_position_pair_jaccard_to_native_source"]
                ),
                "viral_tcr_to_ls_iptm": float(viral_to_ls["iptm"]),
                "viral_tcr_to_ls_cdr3b_pos_j_to_native": viral_to_ls_pos,
                "viral_tcr_to_ls_cdr3b_pair_j_to_native": float(
                    viral_to_ls["cdr3b_position_pair_jaccard_to_native_source"]
                ),
                "min_crossdock_iptm": min_iptm,
                "mean_cdr3b_pos_j": mean_pos,
                "min_exact_cdr3b_pair_j": min_pair,
                "interpretation": _deng_boltz_decision_call(
                    row["viral_antigen_species"],
                    mean_pos,
                ),
            }
        )

    if not rows:
        return pd.DataFrame(columns=DENG_BOLTZ_DECISION_SUMMARY_COLUMNS)

    return (
        pd.DataFrame(rows, columns=DENG_BOLTZ_DECISION_SUMMARY_COLUMNS)
        .sort_values("rank")
        .reset_index(drop=True)
    )


def render_deng_boltz_cross_dock_markdown(decision: pd.DataFrame) -> str:
    """Render a compact Deng RNF43 Boltz cross-dock report."""
    lines = [
        "# Deng RNF43 Boltz cross-dock decision summary",
        "",
    ]
    if decision.empty:
        lines.append("No completed Deng RNF43 cross-dock pairs are available yet.")
        return "\n".join(lines) + "\n"

    lines.extend(
        [
            "| Pair | Deng samples | Native CDR3-beta J | LS TCR to viral ipTM / J | Viral TCR to RNF43 ipTM / J | Call |",
            "| --- | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for row in decision.to_dict("records"):
        lines.append(
            f"| {_markdown_cell(row['pair'])} "
            f"| {int(row['sample_count'])} "
            f"| {_format_float(row['native_ls_vs_viral_cdr3b_pos_j'])} "
            f"| {_format_float(row['ls_tcr_to_viral_iptm'])} / "
            f"{_format_float(row['ls_tcr_to_viral_cdr3b_pos_j_to_native'])} "
            f"| {_format_float(row['viral_tcr_to_ls_iptm'])} / "
            f"{_format_float(row['viral_tcr_to_ls_cdr3b_pos_j_to_native'])} "
            f"| {_markdown_cell(row['interpretation'])} |"
        )

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "- The CMV C2 RNF43-3 pair is the strongest structural footprint match, but it is a public CMV case.",
            "- The SARS-CoV-2 RNF43-3 pair is the clean non-CMV case and remains partial: both cross-docks complete, but CDR3-beta only preserves a central peptide-position footprint.",
            "- Exact CDR3-beta-residue by peptide-position Jaccards are low across all candidates, so these Boltz models support a shifted central-footprint mimicry hypothesis rather than identical TCR geometry.",
        ]
    )
    return "\n".join(lines) + "\n"


def render_boltz_case_markdown(
    native_cross_dock_geometry: pd.DataFrame,
    pair_geometry: pd.DataFrame,
    contact_overlap: pd.DataFrame,
    cross_dock_summary: pd.DataFrame | None = None,
    figure_paths: tuple[tuple[str, str], ...] = BOLTZ_CASE_FIGURES,
) -> str:
    """Render a readable Markdown summary for a completed Boltz structure case."""
    lines = [
        "# RNF43-3 / YFV Boltz structure report",
        "",
    ]
    if native_cross_dock_geometry.empty:
        lines.append("No completed native/cross-dock Boltz case is available yet.")
        return "\n".join(lines) + "\n"

    cross_dock_summary = (
        pd.DataFrame() if cross_dock_summary is None else cross_dock_summary
    )
    case = native_cross_dock_geometry.iloc[0].to_dict()
    native_contexts = native_cross_dock_geometry.loc[
        native_cross_dock_geometry["source_tcr_context"].eq(
            native_cross_dock_geometry["target_pmhc_context"]
        )
    ]
    cross_dock_contexts = native_cross_dock_geometry.loc[
        ~native_cross_dock_geometry["source_tcr_context"].eq(
            native_cross_dock_geometry["target_pmhc_context"]
        )
    ]
    pair_row = {} if pair_geometry.empty else pair_geometry.iloc[0].to_dict()
    overlap_row = {} if contact_overlap.empty else contact_overlap.iloc[0].to_dict()

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Candidate: {_markdown_cell(case['candidate_id'])}",
            f"- Target: {_markdown_cell(case['ls_epitope'])} vs {_markdown_cell(case['viral_antigen_species'])}",
            f"- HLA: {_markdown_cell(case['hla'])}",
            f"- Completed native contexts: {len(native_contexts)}",
            f"- Completed cross-dock contexts: {len(cross_dock_contexts)}",
            *_boltz_pair_bullets(pair_row, overlap_row),
            "",
            "## Structure contexts",
            "",
            "| Structure | Peptide | Confidence | ipTM | CDR3-alpha contacts | CDR3-beta contacts | CDR3-beta peptide positions |",
            "| --- | --- | ---: | ---: | ---: | ---: | --- |",
        ]
    )

    for row in native_cross_dock_geometry.to_dict("records"):
        lines.append(_boltz_context_markdown_row(row))

    if not cross_dock_summary.empty:
        lines.extend(
            [
                "",
                "## Cross-dock contact preservation",
                "",
                "| Cross-dock | CDR3-beta move vs native | Target peptide RMSD vs native | CDR3-beta contacts | Shared CDR3-beta peptide positions | CDR3-beta position Jaccard |",
                "| --- | ---: | ---: | ---: | --- | ---: |",
            ]
        )
        for row in cross_dock_summary.to_dict("records"):
            lines.append(_boltz_cross_dock_markdown_row(row))

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "- The native RNF43-3 and native YFV models are aligned on HLA/B2M so the peptide and CDR3-beta positions can be compared in the same scaffold frame.",
            "- The two cross-docks swap only the pMHC target: RNF43-3 TCR on YFV pMHC and YFV TCR on RNF43-3 pMHC.",
            "- Contacts in the swapped structures show that both predicted TCR poses still place CDR3-beta over central peptide positions.",
            "- These predictions are a structural triage signal; they do not prove TCR cross-reactivity without binding or activation data.",
            "",
            "## Figures",
            "",
        ]
    )
    for label, path in figure_paths:
        lines.append(f"![{label}]({path})")
        lines.append("")

    return "\n".join(lines).rstrip() + "\n"


def _deng_boltz_decision_call(
    viral_antigen_species: object,
    mean_cdr3b_pos_j: float,
) -> str:
    if str(viral_antigen_species) == "SARS-CoV-2":
        return "clean non-CMV, partial structural mimicry"
    if mean_cdr3b_pos_j >= 0.8:
        return "strong footprint mimicry, public CMV control"
    return "intermediate footprint mimicry, public CMV control"


def render_boltz_atlas_markdown(
    native_cross_dock_geometry: pd.DataFrame,
    pair_geometry: pd.DataFrame,
    contact_overlap: pd.DataFrame,
    cross_dock_summary: pd.DataFrame,
) -> str:
    """Render a compact multi-candidate Boltz structure atlas."""
    lines = [
        "# LS-vs-viral Boltz structure atlas",
        "",
    ]
    if native_cross_dock_geometry.empty:
        lines.append("No completed native/cross-dock Boltz cases are available yet.")
        return "\n".join(lines) + "\n"

    native_contexts = native_cross_dock_geometry.loc[
        native_cross_dock_geometry["source_tcr_context"].eq(
            native_cross_dock_geometry["target_pmhc_context"]
        )
    ]
    cross_dock_contexts = native_cross_dock_geometry.loc[
        ~native_cross_dock_geometry["source_tcr_context"].eq(
            native_cross_dock_geometry["target_pmhc_context"]
        )
    ]
    overlap_by_candidate = {
        str(row["candidate_id"]): row
        for row in contact_overlap.to_dict("records")
    }

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Completed candidate pairs: {native_cross_dock_geometry['candidate_id'].nunique()}",
            f"- Completed native contexts: {len(native_contexts)}",
            f"- Completed cross-dock contexts: {len(cross_dock_contexts)}",
            "",
            "## Native LS-vs-viral geometry",
            "",
            "| Rank | Target | HLA | Peptide RMSD | CDR3-beta move | Shared CDR3-beta peptide positions | Position Jaccard |",
            "| ---: | --- | --- | ---: | ---: | --- | ---: |",
        ]
    )
    for row in pair_geometry.to_dict("records"):
        overlap_row = overlap_by_candidate.get(str(row["candidate_id"]), {})
        lines.append(_boltz_atlas_native_markdown_row(row, overlap_row))

    lines.extend(
        [
            "",
            "## Cross-dock contact preservation",
            "",
            "| Rank | Cross-dock | ipTM | CDR3-beta move vs native | Target peptide RMSD vs native | CDR3-beta contacts | Shared CDR3-beta peptide positions | Position Jaccard |",
            "| ---: | --- | ---: | ---: | ---: | ---: | --- | ---: |",
        ]
    )
    for row in cross_dock_summary.to_dict("records"):
        lines.append(_boltz_atlas_cross_dock_markdown_row(row))

    return "\n".join(lines).rstrip() + "\n"


def render_boltz_decoy_null_markdown(
    decoy_null: pd.DataFrame,
    title: str = "LS-vs-viral Boltz decoy null",
    figure_path: str = "../figures/ls_viral_boltz_decoy_null.png",
) -> str:
    """Render a compact observed-vs-decoy Boltz null report."""
    lines = [
        f"# {title}",
        "",
    ]
    if decoy_null.empty:
        lines.append("No Boltz decoy-null rows are available yet.")
        return "\n".join(lines) + "\n"

    completed = decoy_null.loc[decoy_null["observed_cross_dock_completed"].map(_bool)]
    beat_all = completed.loc[completed["iptm_decoys_ge_observed"].eq(0)]
    decoy_count = int(decoy_null["completed_decoy_count"].sum())

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Completed wrong-pMHC decoys: {decoy_count}",
            f"- Source-TCR decoy groups: {len(decoy_null)}",
            f"- Groups with an observed LS/viral cross-dock: {len(completed)}",
            f"- Observed cross-docks beating every matched decoy by ipTM: {len(beat_all)}",
            "",
            f"![Boltz decoy null]({figure_path})",
            "",
            "## Observed cross-docks",
            "",
            "| Rank | Cross-dock | Observed ipTM | Decoy median | Decoy max | Decoys >= observed | Empirical p>= |",
            "| ---: | --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )
    for row in completed.to_dict("records"):
        lines.append(_boltz_decoy_null_markdown_row(row))

    lines.extend(
        [
            "",
            "The empirical p>= value is an add-one tail count over this small matched wrong-pMHC set, so the first-batch decoys are a calibration check rather than a powered statistical test.",
        ]
    )
    return "\n".join(lines).rstrip() + "\n"


def render_structure_decoy_clinical_markdown(
    context: pd.DataFrame,
    figure_path: str = "../figures/ls_viral_boltz_decoy_clinical_context.png",
) -> str:
    """Render Boltz wrong-pMHC decoy calls with LS clinical annotations."""
    lines = [
        "# Boltz decoy specificity with LS clinical context",
        "",
    ]
    if context.empty:
        lines.append("No Boltz decoy clinical-context rows are available yet.")
        return "\n".join(lines) + "\n"

    observed = context.loc[context["observed_decoy_group_count"].gt(0)]
    beat_all = observed.loc[
        observed["boltz_decoy_signal"].eq("all_observed_beat_decoys")
    ]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Candidates with matched wrong-pMHC decoys: {len(context)}",
            f"- Candidates with observed LS/viral cross-docks: {len(observed)}",
            f"- Candidates whose observed cross-docks all beat decoys: {len(beat_all)}",
            f"- MMRd CRC-associated candidates in this view: {_count_bool(context, 'mmrd_crc_associated')}",
            "",
            f"![Boltz decoy clinical context]({figure_path})",
            "",
            "## Candidate context",
            "",
            "| Rank | Candidate | Beat/observed | Decoys | Clinical counts | MMRd CRC | Public |",
            "| ---: | --- | ---: | ---: | --- | --- | --- |",
        ]
    )
    for row in context.to_dict("records"):
        lines.append(_structure_decoy_clinical_markdown_row(row))

    return "\n".join(lines).rstrip() + "\n"


def render_structure_decoy_clone_clinical_markdown(
    context: pd.DataFrame,
    figure_path: str = "../figures/ls_viral_boltz_decoy_clone_clinical_context.png",
) -> str:
    """Render clone-level Boltz wrong-pMHC calls with LS clinical annotations."""
    lines = [
        "# Clone-level Boltz decoy specificity with LS clinical context",
        "",
    ]
    if context.empty:
        lines.append("No clone-level Boltz decoy clinical rows are available yet.")
        return "\n".join(lines) + "\n"

    observed = context.loc[
        pd.to_numeric(
            context["observed_decoy_candidate_count"],
            errors="coerce",
        ).gt(0)
    ]
    beat_all = context.loc[
        context["boltz_decoy_signal"].eq("all_observed_beat_decoys")
    ]
    blood_count = int(
        pd.to_numeric(context["survivor_blood_count"], errors="coerce").sum()
        + pd.to_numeric(context["previvor_blood_count"], errors="coerce").sum()
    )
    tissue_count = int(
        pd.to_numeric(context["tumor_adca_count"], errors="coerce").sum()
        + pd.to_numeric(context["premalignant_ta_count"], errors="coerce").sum()
    )

    lines.extend(
        [
            "## At a glance",
            "",
            f"- LS clones in this view: {context['ls_clone_id'].nunique()}",
            f"- Clones with Boltz-observed LS/viral cross-docks: {len(observed)}",
            f"- Clones with at least one observed candidate beating every matched decoy: {len(beat_all)}",
            f"- Survivor/previvor blood observations across these clones: {blood_count}",
            f"- Tumor/TA observations across these clones: {tissue_count}",
            "",
            f"![Clone-level Boltz decoy clinical context]({figure_path})",
            "",
            "## Clone context",
            "",
            "| LS clone | Best tested viral target | Boltz signal | Clinical counts | Candidate counts | MMRd CRC | Public |",
            "| --- | --- | --- | --- | ---: | --- | --- |",
        ]
    )
    for row in context.to_dict("records"):
        lines.append(_structure_decoy_clone_clinical_markdown_row(row))

    return "\n".join(lines).rstrip() + "\n"


def render_structure_decoy_evidence_atlas_markdown(atlas: pd.DataFrame) -> str:
    """Render a ranked LS/viral Boltz evidence atlas."""
    lines = [
        "# LS-vs-viral Boltz evidence atlas",
        "",
    ]
    if atlas.empty:
        lines.append("No LS-vs-viral Boltz evidence rows are available yet.")
        return "\n".join(lines) + "\n"

    observed = atlas.loc[
        pd.to_numeric(atlas["observed_direction_count"], errors="coerce").gt(0)
    ]
    supported = atlas.loc[atlas["support_call"].eq("observed_beats_decoys")]
    contested = atlas.loc[atlas["support_call"].eq("observed_contested")]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Candidates with matched wrong-pMHC decoys: {len(atlas)}",
            f"- Candidates with observed LS/viral cross-docks: {len(observed)}",
            f"- Best-supported candidates: {len(supported)}",
            f"- Contested observed candidates: {len(contested)}",
            "",
            "## Best-supported structural mimicry cases",
            "",
            "| Rank | LS/viral target | Clone | Support | ipTM margin | CDR3b Jaccard | Clinical |",
            "| ---: | --- | --- | --- | --- | --- | --- |",
        ]
    )
    for row in supported.to_dict("records"):
        lines.append(_structure_decoy_evidence_atlas_markdown_row(row))

    if not contested.empty:
        lines.extend(
            [
                "",
                "## Contested observed cross-docks",
                "",
                "| Rank | LS/viral target | Clone | Support | ipTM margin | CDR3b Jaccard | Clinical |",
                "| ---: | --- | --- | --- | --- | --- | --- |",
            ]
        )
        for row in contested.to_dict("records"):
            lines.append(_structure_decoy_evidence_atlas_markdown_row(row))

    decoys_only = atlas.loc[atlas["support_call"].eq("decoys_only")]
    if not decoys_only.empty:
        lines.extend(
            [
                "",
                "## Decoy-only candidates",
                "",
                "| Rank | LS/viral target | Clone | Support | ipTM margin | CDR3b Jaccard | Clinical |",
                "| ---: | --- | --- | --- | --- | --- | --- |",
            ]
        )
        for row in decoys_only.to_dict("records"):
            lines.append(_structure_decoy_evidence_atlas_markdown_row(row))

    return "\n".join(lines).rstrip() + "\n"


def render_clinical_source_enrichment_markdown(enrichment: pd.DataFrame) -> str:
    """Render clinical blood/tissue source skew for LS-vs-viral clone subsets."""
    lines = [
        "# LS-vs-viral clinical source enrichment",
        "",
    ]
    if enrichment.empty:
        lines.append("No clinical source-enrichment rows are available yet.")
        return "\n".join(lines) + "\n"

    background = enrichment.iloc[0]
    lines.extend(
        [
            "## At a glance",
            "",
            (
                "- All recurrent LS clonotypes are "
                f"{_format_float(background['blood_fraction'])} blood by overlap "
                f"count ({int(background['blood_count_sum'])} blood vs "
                f"{int(background['tissue_count_sum'])} tissue)."
            ),
            "- Odds ratios below compare each subset to that full recurrent-clonotype source skew.",
            "",
            "![Clinical source enrichment](../figures/ls_viral_clinical_source_enrichment.png)",
            "",
            "## Source skew",
            "",
            "| Group | Clones | Blood | Tissue | Blood fraction | Odds ratio vs recurrent | Fisher p |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in enrichment.to_dict("records"):
        lines.append(_clinical_source_enrichment_markdown_row(row))

    lines.extend(
        [
            "",
            "Counts are aggregate source-overlap counts from Duzagac supplement tables, not independent patient-level observations, so this is a calibration view rather than a powered clinical test.",
        ]
    )
    return "\n".join(lines).rstrip() + "\n"


def render_clinical_overlap_markdown(
    candidate_clinical_overlap: pd.DataFrame,
    clinical_clone_summary: pd.DataFrame,
    clinical_group_summary: pd.DataFrame,
    max_rows: int = 10,
) -> str:
    """Render a readable Markdown report for LS-vs-viral clinical overlap."""
    if max_rows <= 0:
        raise ValueError("max_rows must be positive.")

    lines = [
        "# LS-vs-viral clinical overlap report",
        "",
    ]
    if clinical_clone_summary.empty:
        lines.append("No LS-vs-viral clinical overlap rows are available yet.")
        return "\n".join(lines) + "\n"

    exact = clinical_clone_summary.loc[
        clinical_clone_summary["has_exact_cdr3b_reuse"].map(_bool)
    ]
    structure_ready = clinical_clone_summary.loc[
        clinical_clone_summary["has_structure_ready_candidate"].map(_bool)
    ]
    exact_mmrd = exact.loc[exact["mmrd_crc_associated"].map(_bool)]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Validated LS clones: {clinical_clone_summary['ls_clone_id'].nunique()}",
            f"- LS-vs-viral candidate pairs: {len(candidate_clinical_overlap)}",
            f"- Clones with exact viral CDR3-beta reuse: {len(exact)}",
            f"- Clones with structure-ready viral candidates: {len(structure_ready)}",
            f"- MMRd CRC-associated exact-reuse clones: {len(exact_mmrd)}",
            "",
            "## Exact reuse versus near-only clones",
            "",
            "| Group | Clones | Candidates | Structure-ready clones | Survivor blood | Previvor blood | ADCA | TA | MMRd CRC | Public |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in clinical_group_summary.to_dict("records"):
        lines.append(_clinical_group_markdown_row(row))

    lines.extend(
        [
            "",
            "## Top LS-vs-viral candidates",
            "",
            "| Rank | LS clone | Viral target | CDR3-beta | Survivor / previvor | ADCA / TA | MMRd CRC |",
            "| ---: | --- | --- | --- | ---: | ---: | --- |",
        ]
    )
    for row in candidate_clinical_overlap.head(max_rows).to_dict("records"):
        lines.append(_clinical_candidate_markdown_row(row))

    return "\n".join(lines).rstrip() + "\n"


def render_duzagac_single_cell_markdown(
    antigen_status_summary: pd.DataFrame,
    antigen_enrichment: pd.DataFrame,
    clonotype_state_enrichment: pd.DataFrame,
) -> str:
    """Render a Markdown report for the Duzagac single-cell LS mimicry check."""
    lines = [
        "# Duzagac single-cell LS mimicry report",
        "",
    ]
    if antigen_status_summary.empty:
        lines.append("No Duzagac antigen-vs-pan-T status rows are available yet.")
        return "\n".join(lines) + "\n"

    powered_hits = int(antigen_status_summary["powered_hit_comparison_count"].sum())
    positive_clonotype = int(
        antigen_status_summary["positive_powered_clonotype_comparisons"].sum()
    )
    positive_cell = int(
        antigen_status_summary["positive_powered_cell_comparisons"].sum()
    )
    powered_comparisons = int(
        antigen_status_summary["powered_comparison_count"].sum()
    )
    comparisons = int(antigen_status_summary["comparison_count"].sum())

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Patient/epitope comparisons: {comparisons}",
            f"- Powered clonotype comparisons: {powered_comparisons}",
            f"- Powered comparisons with viral-neighbor hits: {powered_hits}",
            (
                "- Powered hit comparisons positive at clonotype level: "
                f"{positive_clonotype}/{powered_hits}"
            ),
            (
                "- Powered hit comparisons positive at cell level: "
                f"{positive_cell}/{powered_hits}"
            ),
            "",
            "## By LS status",
            "",
            "| LS status | Patients | Powered patients | Powered hits | Positive clonotype | Median log2 OR, clonotypes | Median log2 OR, cells |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in antigen_status_summary.to_dict("records"):
        lines.append(_duzagac_status_markdown_row(row))

    if not antigen_enrichment.empty:
        top = antigen_enrichment.copy()
        top["clonotype_comparison_powered"] = top[
            "clonotype_comparison_powered"
        ].map(_bool)
        for column in (
            "log2_viral_neighbor_clonotype_odds_ratio",
            "antigen_viral_neighbor_cells",
            "pan_t_viral_neighbor_cells",
            "antigen_viral_neighbor_clonotypes",
            "pan_t_viral_neighbor_clonotypes",
        ):
            top[column] = pd.to_numeric(top[column], errors="coerce").fillna(0.0)
        top = top.loc[
            top["clonotype_comparison_powered"]
            & top[
                [
                    "antigen_viral_neighbor_cells",
                    "pan_t_viral_neighbor_cells",
                    "antigen_viral_neighbor_clonotypes",
                    "pan_t_viral_neighbor_clonotypes",
                ]
            ]
            .sum(axis=1)
            .gt(0)
        ].sort_values(
            "log2_viral_neighbor_clonotype_odds_ratio",
            ascending=False,
        )
        if not top.empty:
            lines.extend(
                [
                    "",
                    "## Strongest powered antigen-vs-pan-T rows",
                    "",
                    "| Patient | Status | Epitope | Antigen/pan-T clonotypes | Viral clonotypes | log2 OR |",
                    "| --- | --- | --- | ---: | ---: | ---: |",
                ]
            )
            for row in top.head(5).to_dict("records"):
                lines.append(_duzagac_antigen_row(row))

    if not clonotype_state_enrichment.empty:
        top_state = clonotype_state_enrichment.copy()
        top_state["log2_pseudocount_odds_ratio"] = pd.to_numeric(
            top_state["log2_pseudocount_odds_ratio"],
            errors="coerce",
        ).fillna(0.0)
        top_state = top_state.sort_values(
            "log2_pseudocount_odds_ratio",
            ascending=False,
        )
        lines.extend(
            [
                "",
                "## Clonotype state check",
                "",
                "| State | Viral-neighbor | Other recurrent | log2 OR | Fisher p |",
                "| --- | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in top_state.head(5).to_dict("records"):
            lines.append(_duzagac_state_row(row))

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The antigen-vs-pan-T view is patient matched, clonotype collapsed, and filtered to comparisons with at least 20 clonotypes on both sides. It asks whether recurrent viral-neighbor LS TCR-beta groups are broader in the antigen-sorted well than in that same patient's pan-T background.",
            "",
            "This is not a clinical outcome test: the cohort has three previvors and three survivors, and the matching is exact CDR3-beta/V/J reuse against recurrent LS beta groups rather than prospective paired alpha-beta specificity validation.",
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_crc_gse164522_markdown(
    sample_summary: pd.DataFrame,
    overlap: pd.DataFrame,
    beta_group_summary: pd.DataFrame,
) -> str:
    """Render a Markdown report for the GSE164522 generic CRC background check."""
    lines = [
        "# GSE164522 CRC background overlap",
        "",
    ]
    if sample_summary.empty and overlap.empty and beta_group_summary.empty:
        lines.append("No GSE164522 CRC overlap rows are available yet.")
        return "\n".join(lines) + "\n"

    sample_count = _unique_count(sample_summary, "sample_id")
    patient_count = _unique_count(sample_summary, "patient_id")
    paired_cell_count = _int_sum(sample_summary, "cell_count")
    overlap_cell_count = _int_sum(overlap, "cell_count")
    hit_groups = _positive_crc_summary_rows(beta_group_summary)
    viral_hit_groups = (
        int(hit_groups["has_viral_neighbor"].map(_bool).sum())
        if not hit_groups.empty
        else 0
    )
    tumor_hits = (
        overlap.loc[overlap["tissue"].isin(_CRC_TUMOR_TISSUES)]
        if not overlap.empty
        else overlap
    )

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Patient-by-tissue samples: {sample_count}",
            f"- CRC patients: {patient_count}",
            f"- Paired alpha-beta cells: {paired_cell_count}",
            (
                "- Exact LS beta-group overlaps: "
                f"{len(overlap)} rows covering {overlap_cell_count} cells"
            ),
            (
                "- Recurrent LS beta groups with GSE164522 support: "
                f"{len(hit_groups)}"
            ),
            f"- Viral-neighbor supported hit groups: {viral_hit_groups}/{len(hit_groups)}",
            f"- Tumour-compartment hit cells: {_int_sum(tumor_hits, 'cell_count')}",
            "",
            (
                "`GSE164522` is a generic CRC paired-VDJ tissue/PBMC background; "
                "it is not MMRd/LS-specific and has no HLA or outcome labels."
            ),
        ]
    )

    if not overlap.empty:
        lines.extend(
            [
                "",
                "## Tissue Breakdown",
                "",
                "| Tissue | Exact rows | Cells |",
                "| --- | ---: | ---: |",
            ]
        )
        for row in _crc_overlap_by_tissue(overlap).to_dict("records"):
            lines.append(
                f"| {_markdown_cell(row['tissue'])} "
                f"| {int(row['exact_rows'])} "
                f"| {int(row['cell_count'])} |"
            )

    if not hit_groups.empty:
        top = hit_groups.sort_values(
            ["crc_gse164522_cell_count", "crc_gse164522_patient_count"],
            ascending=[False, False],
        )
        lines.extend(
            [
                "",
                "## Matched LS Beta Groups",
                "",
                "| Epitope | HLA | CDR3-beta/V/J | Best viral | Cells | Samples | Patients | Tissues |",
                "| --- | --- | --- | --- | ---: | ---: | ---: | --- |",
            ]
        )
        for row in top.to_dict("records"):
            lines.append(_crc_beta_group_markdown_row(row))

    if not overlap.empty:
        matched = overlap.copy()
        matched["cell_count"] = pd.to_numeric(
            matched["cell_count"], errors="coerce"
        ).fillna(0)
        matched = matched.sort_values(
            ["cell_count", "patient_id", "sample_id"],
            ascending=[False, True, True],
        )
        lines.extend(
            [
                "",
                "## Matched CRC Clonotypes",
                "",
                "| Patient | Tissue | LS epitope | CDR3-alpha/V/J | CDR3-beta/V/J | Best viral | Cells |",
                "| --- | --- | --- | --- | --- | --- | ---: |",
            ]
        )
        for row in matched.to_dict("records"):
            lines.append(_crc_overlap_markdown_row(row))

    return "\n".join(lines) + "\n"


def render_recurrent_viral_neighbor_markdown(
    clinical_summary: pd.DataFrame,
    feature_enrichment: pd.DataFrame,
    max_rows: int = 10,
) -> str:
    """Render the broad recurrent-clonotype viral-neighbor clinical report."""
    lines = [
        "# Broad recurrent LS viral-neighbor scan",
        "",
    ]
    if clinical_summary.empty:
        lines.append("No recurrent LS viral-neighbor rows are available yet.")
        return "\n".join(lines) + "\n"

    has_neighbor = clinical_summary.loc[
        clinical_summary["has_viral_neighbor"].map(_bool)
    ]
    has_exact = clinical_summary.loc[
        clinical_summary["has_exact_viral_cdr3b_reuse"].map(_bool)
    ]
    near_only = has_neighbor.loc[
        ~has_neighbor["has_exact_viral_cdr3b_reuse"].map(_bool)
    ]

    lines.extend(
        [
            "## At a glance",
            "",
            (
                f"- HLA-typed recurrent LS clonotype rows: {len(clinical_summary)}"
            ),
            f"- Rows with an exact/near viral CDR3-beta neighbor: {len(has_neighbor)}",
            f"- Rows with exact viral CDR3-beta reuse: {len(has_exact)}",
            f"- Rows with edit-distance 1-2 viral neighbors only: {len(near_only)}",
            "",
            "![Broad recurrent viral-neighbor feature enrichment](../figures/ls_recurrent_viral_feature_enrichment.png)",
            "",
            "## Viral-neighbor versus background features",
            "",
            "| Feature | Viral-neighbor +/n | No-neighbor +/n | Viral-neighbor fraction | No-neighbor fraction | Odds ratio | Fisher p |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in feature_enrichment.to_dict("records"):
        lines.append(_recurrent_feature_enrichment_markdown_row(row))

    top = (
        has_neighbor.sort_values(
            [
                "nearest_cdr3b_edit_distance",
                "best_cdr3b_edit_similarity",
                "best_peptide_edit_similarity",
                "epitope_id",
                "clonotype_id",
            ],
            ascending=[True, False, False, True, True],
        )
        .drop_duplicates(
            [
                "epitope_id",
                "cdr3b",
                "best_viral_antigen_species",
                "best_viral_epitope",
            ]
        )
        .head(max_rows)
        .to_dict("records")
    )

    lines.extend(
        [
            "",
            "## Top recurrent-neighbor rows",
            "",
            "| LS epitope | LS CDR3-beta | Best viral target | CDR3-beta distance | Peptide similarity | Clinical flags |",
            "| --- | --- | --- | ---: | ---: | --- |",
        ]
    )
    for row in top:
        lines.append(_recurrent_neighbor_markdown_row(row))

    lines.extend(
        [
            "",
            "Rows are recurrent LS clonotype rows from Table S5 after restricting to epitopes with an HLA assignment. Exact/near means a same-HLA viral CDR3-beta within edit distance 2 in the public viral reference.",
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_stratified_null_markdown(null: pd.DataFrame) -> str:
    """Render the broad recurrent viral-neighbor matched null report."""
    lines = [
        "# Broad recurrent viral-neighbor stratified null",
        "",
    ]
    if null.empty:
        lines.append("No recurrent viral-neighbor stratified-null rows are available yet.")
        return "\n".join(lines) + "\n"

    first = null.iloc[0]
    lines.extend(
        [
            "## At a glance",
            "",
            (
                f"- Viral-neighbor rows held fixed: "
                f"{int(first['viral_neighbor_total'])}"
            ),
            (
                f"- Shuffled strata: {int(first['stratum_count'])} "
                "HLA x CDR3-beta-length x publicness bins"
            ),
            (
                f"- Variable strata: {int(first['variable_stratum_count'])}"
            ),
            f"- Matched permutations: {int(first['permutation_count'])}",
            "",
            "![Broad recurrent viral-neighbor stratified null](../figures/ls_recurrent_viral_stratified_null.png)",
            "",
            "## Matched null",
            "",
            "| Feature | Observed +/n | Observed fraction | Null median fraction | Null 5-95% | Empirical p >= observed |",
            "| --- | ---: | ---: | ---: | --- | ---: |",
        ]
    )

    for row in null.to_dict("records"):
        lines.append(_recurrent_stratified_null_markdown_row(row))

    lines.extend(
        [
            "",
            "The null shuffles viral-neighbor labels only within rows sharing the same HLA, CDR3-beta length, and LS publicness flag. It therefore tests whether the broad clinical signal is still high after preserving those simple sequence/publicness strata.",
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_beta_group_markdown(
    beta_groups: pd.DataFrame,
    feature_enrichment: pd.DataFrame,
    stratified_null: pd.DataFrame,
    max_rows: int = 10,
) -> str:
    """Render the epitope-specific beta-group viral-neighbor report."""
    lines = [
        "# Broad recurrent LS viral-neighbor beta groups",
        "",
    ]
    if beta_groups.empty:
        lines.append("No recurrent viral-neighbor beta-group rows are available yet.")
        return "\n".join(lines) + "\n"

    has_neighbor = beta_groups.loc[beta_groups["has_viral_neighbor"].map(_bool)]
    has_exact = beta_groups.loc[beta_groups["has_exact_viral_cdr3b_reuse"].map(_bool)]
    collapsed_rows = int(
        pd.to_numeric(
            beta_groups["recurrent_row_count"],
            errors="coerce",
        ).fillna(0).sum()
    )

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Epitope-specific TCR-beta groups: {len(beta_groups)}",
            f"- Recurrent LS rows collapsed: {collapsed_rows}",
            f"- Beta groups with an exact/near viral CDR3-beta neighbor: {len(has_neighbor)}",
            f"- Beta groups with exact viral CDR3-beta reuse: {len(has_exact)}",
            "",
            "![Beta-group viral-neighbor stratified null](../figures/ls_recurrent_viral_beta_group_stratified_null.png)",
            "",
            "## Grouped viral-neighbor versus background features",
            "",
            "| Feature | Viral-neighbor +/n | No-neighbor +/n | Viral-neighbor fraction | No-neighbor fraction | Odds ratio | Fisher p |",
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in feature_enrichment.to_dict("records"):
        lines.append(_recurrent_feature_enrichment_markdown_row(row))

    lines.extend(
        [
            "",
            "## Grouped matched null",
            "",
            "| Feature | Observed +/n | Observed fraction | Null median fraction | Null 5-95% | Empirical p >= observed |",
            "| --- | ---: | ---: | ---: | --- | ---: |",
        ]
    )
    for row in stratified_null.to_dict("records"):
        lines.append(_recurrent_stratified_null_markdown_row(row))

    top = (
        has_neighbor.sort_values(
            [
                "nearest_cdr3b_edit_distance",
                "best_cdr3b_edit_similarity",
                "best_peptide_edit_similarity",
                "epitope_id",
                "cdr3b",
            ],
            ascending=[True, False, False, True, True],
        )
        .head(max_rows)
        .to_dict("records")
    )

    lines.extend(
        [
            "",
            "## Top beta groups",
            "",
            "| LS epitope | LS CDR3-beta | TRBV/TRBJ | Rows / samples / alphas | Best viral target | CDR3-beta distance | Clinical flags |",
            "| --- | --- | --- | ---: | --- | ---: | --- |",
        ]
    )
    for row in top:
        lines.append(_recurrent_beta_group_markdown_row(row))

    lines.extend(
        [
            "",
            "Groups are epitope-specific HLA x CDR3-beta x TRBV x TRBJ bins. This collapses repeated Table S5 rows before comparing exact/near public viral neighbors with the non-neighbor background.",
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_target_markdown(
    target_summary: pd.DataFrame,
    max_rows: int = 12,
) -> str:
    """Render the best viral-target summary for recurrent LS beta groups."""
    lines = [
        "# Recurrent LS viral target strata",
        "",
    ]
    if target_summary.empty:
        lines.append("No recurrent LS viral-target rows are available yet.")
        return "\n".join(lines) + "\n"

    target_summary = target_summary.copy()
    target_summary["viral_target"] = (
        target_summary["viral_antigen_species"].astype(str)
        + " "
        + target_summary["viral_epitope"].astype(str)
    )
    target_totals = (
        target_summary.groupby(
            ["viral_antigen_species", "viral_epitope", "viral_target"],
            sort=False,
        )
        .agg(
            beta_group_count=("beta_group_count", "sum"),
            exact_beta_group_count=("exact_beta_group_count", "sum"),
            blood_beta_group_count=("blood_beta_group_count", "sum"),
            public_beta_group_count=("public_beta_group_count", "sum"),
        )
        .reset_index()
        .sort_values(
            [
                "beta_group_count",
                "exact_beta_group_count",
                "viral_antigen_species",
                "viral_epitope",
            ],
            ascending=[False, False, True, True],
        )
    )

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Viral target strata: {len(target_totals)}",
            (
                f"- Best-neighbor beta groups counted: "
                f"{int(target_totals['beta_group_count'].sum())}"
            ),
            "",
            "![Recurrent viral-target summary](../figures/ls_recurrent_viral_target_summary.png)",
            "",
            "## Top best viral targets",
            "",
            "| Viral target | Beta groups | Exact reuse | Any blood | Public |",
            "| --- | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in target_totals.head(max_rows).to_dict("records"):
        lines.append(
            f"| {_markdown_cell(row['viral_target'])} "
            f"| {int(row['beta_group_count'])} "
            f"| {int(row['exact_beta_group_count'])} "
            f"| {int(row['blood_beta_group_count'])} "
            f"| {int(row['public_beta_group_count'])} |"
        )

    lines.extend(
        [
            "",
            "Each LS beta group contributes once through its best same-HLA public viral CDR3-beta neighbor.",
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_species_sensitivity_markdown(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
    max_rows: int = 12,
) -> str:
    """Render the viral-species withholding sensitivity summary."""
    lines = [
        "# Recurrent LS viral-species sensitivity",
        "",
    ]
    if sensitivity.empty:
        lines.append("No recurrent LS viral-species sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        lines.append("No recurrent LS viral-species sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df["_baseline"] = plot_df["withheld_species"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_species"],
        ascending=[False, False, True],
    )
    baseline = plot_df.iloc[0]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Beta groups tested: {int(baseline['beta_group_total'])}",
            (
                f"- Baseline exact/near viral-neighbor beta groups: "
                f"{int(baseline['viral_neighbor_total'])}"
            ),
            (
                f"- Viral species withheld: "
                f"{int(plot_df['withheld_species'].ne('none').sum())}"
            ),
            "",
            "![Recurrent viral-species sensitivity](../figures/ls_recurrent_viral_species_sensitivity.png)",
            "",
            "## Any-blood matched null",
            "",
            "| Withheld species | Viral beta groups | Lost vs all | Observed any blood | Null median | Empirical p |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in plot_df.head(max_rows).to_dict("records"):
        lines.append(_recurrent_species_sensitivity_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "For each row, neighbors from the withheld species were removed before "
                "collapsing Table S5 rows to epitope-specific TCR-beta groups and "
                "rerunning the HLA, CDR3-beta length, and publicness-matched null."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_epitope_sensitivity_markdown(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
    max_rows: int = 12,
) -> str:
    """Render the LS-epitope withholding sensitivity summary."""
    lines = [
        "# Recurrent LS epitope sensitivity",
        "",
    ]
    if sensitivity.empty:
        lines.append("No recurrent LS epitope-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        lines.append("No recurrent LS epitope-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df["_baseline"] = plot_df["withheld_epitope"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_epitope"],
        ascending=[False, False, True],
    )
    baseline = plot_df.iloc[0]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Beta groups tested: {int(baseline['beta_group_total'])}",
            (
                f"- Baseline exact/near viral-neighbor beta groups: "
                f"{int(baseline['viral_neighbor_total'])}"
            ),
            (
                f"- LS epitopes withheld: "
                f"{int(plot_df['withheld_epitope'].ne('none').sum())}"
            ),
            "",
            "![Recurrent viral-epitope sensitivity](../figures/ls_recurrent_viral_epitope_sensitivity.png)",
            "",
            "## Any-blood matched null",
            "",
            "| Withheld epitope | Viral beta groups | Lost vs all | Observed any blood | Null median | Empirical p |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in plot_df.head(max_rows).to_dict("records"):
        lines.append(_recurrent_epitope_sensitivity_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "For each row, LS beta groups from the withheld neoepitope were "
                "removed before rerunning the HLA, CDR3-beta length, and "
                "publicness-matched null."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_sample_sensitivity_markdown(
    sensitivity: pd.DataFrame,
    feature_support: pd.DataFrame,
    feature_id: str = "any_blood",
    max_rows: int = 12,
) -> str:
    """Render the sample-withholding sensitivity summary."""
    lines = [
        "# Recurrent LS sample sensitivity",
        "",
    ]
    if sensitivity.empty:
        lines.append("No recurrent LS sample-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        lines.append("No recurrent LS sample-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df["_baseline"] = plot_df["withheld_sample_id"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_sample_id"],
        ascending=[False, False, True],
    )
    baseline = plot_df.iloc[0]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Beta groups tested: {int(baseline['beta_group_total'])}",
            (
                f"- Baseline exact/near viral-neighbor beta groups: "
                f"{int(baseline['viral_neighbor_total'])}"
            ),
            (
                f"- Discovery samples withheld: "
                f"{int(plot_df['withheld_sample_id'].ne('none').sum())}"
            ),
            "",
            "![Recurrent viral-sample sensitivity](../figures/ls_recurrent_viral_sample_sensitivity.png)",
            "",
            "## Any-blood matched null",
            "",
            "| Withheld sample | Viral beta groups | Lost vs all | Observed any blood | Null median | Empirical p |",
            "| --- | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in plot_df.head(max_rows).to_dict("records"):
        lines.append(_recurrent_sample_sensitivity_markdown_row(row))

    if not feature_support.empty:
        lines.extend(
            [
                "",
                "## Clinical feature support",
                "",
                "| Table | Feature | Positive entries | Viral-neighbor positives | Support |",
                "| --- | --- | ---: | ---: | --- |",
            ]
        )
        support = feature_support.sort_values(["table_level", "feature_id"])
        for row in support.to_dict("records"):
            lines.append(_recurrent_feature_support_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "For each sample-withholding row, Table S5 rows from that discovery "
                "sample were removed before collapsing to epitope-specific "
                "TCR-beta groups and rerunning the HLA, CDR3-beta length, and "
                "publicness-matched null."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_vdjdb_sensitivity_markdown(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
) -> str:
    """Render the VDJdb-confidence sensitivity summary."""
    lines = [
        "# Recurrent LS VDJdb confidence sensitivity",
        "",
    ]
    if sensitivity.empty:
        lines.append("No recurrent LS VDJdb-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        lines.append("No recurrent LS VDJdb-sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = plot_df.sort_values("min_vdjdb_score")
    baseline = plot_df.iloc[0]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Beta groups tested: {int(baseline['beta_group_total'])}",
            (
                f"- Baseline exact/near viral-neighbor beta groups: "
                f"{int(baseline['viral_neighbor_total'])}"
            ),
            f"- VDJdb score cutoffs tested: {len(plot_df)}",
            "",
            (
                "![Recurrent viral VDJdb sensitivity]"
                "(../figures/ls_recurrent_viral_vdjdb_sensitivity.png)"
            ),
            "",
            "## Any-blood matched null",
            "",
            (
                "| Minimum VDJdb score | Retained viral neighbors | Viral beta groups | "
                "Lost vs all | Observed any blood | Null median | Empirical p |"
            ),
            "| ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in plot_df.to_dict("records"):
        lines.append(_recurrent_vdjdb_sensitivity_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "For each cutoff, viral TCR records below the VDJdb score were "
                "removed before relabeling every LS beta group by its best "
                "remaining same-HLA viral neighbor."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_target_sensitivity_markdown(
    sensitivity: pd.DataFrame,
    feature_id: str = "any_blood",
    max_rows: int = 13,
) -> str:
    """Render the viral-target withholding sensitivity summary."""
    lines = [
        "# Recurrent LS viral-target sensitivity",
        "",
    ]
    if sensitivity.empty:
        lines.append("No recurrent LS viral-target sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df = sensitivity.loc[sensitivity["feature_id"].eq(feature_id)].copy()
    if plot_df.empty:
        lines.append("No recurrent LS viral-target sensitivity rows are available yet.")
        return "\n".join(lines) + "\n"

    plot_df["_baseline"] = plot_df["withheld_viral_target"].eq("none")
    plot_df = plot_df.sort_values(
        ["_baseline", "lost_viral_neighbor_beta_groups", "withheld_viral_target"],
        ascending=[False, False, True],
    )
    baseline = plot_df.iloc[0]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Beta groups tested: {int(baseline['beta_group_total'])}",
            (
                f"- Baseline exact/near viral-neighbor beta groups: "
                f"{int(baseline['viral_neighbor_total'])}"
            ),
            (
                f"- Viral targets withheld: "
                f"{int(plot_df['withheld_viral_target'].ne('none').sum())}"
            ),
            "",
            (
                "![Recurrent viral-target sensitivity]"
                "(../figures/ls_recurrent_viral_target_sensitivity.png)"
            ),
            "",
            "## Any-blood matched null",
            "",
            (
                "| Withheld viral target | Retained viral targets | Viral beta "
                "groups | Lost vs all | Observed any blood | Null median | "
                "Empirical p |"
            ),
            "| --- | ---: | ---: | ---: | ---: | ---: | ---: |",
        ]
    )

    for row in plot_df.head(max_rows).to_dict("records"):
        lines.append(_recurrent_target_sensitivity_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "For each row, neighbors from the withheld viral species-epitope "
                "target were removed before relabeling every LS beta group by "
                "its best remaining same-HLA viral neighbor."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_sample_burden_markdown(
    sample_burden: pd.DataFrame,
    max_rows: int = 12,
) -> str:
    """Render the discovery-sample recurrent viral-neighbor burden summary."""
    lines = [
        "# Recurrent LS sample burden",
        "",
    ]
    if sample_burden.empty:
        lines.append("No recurrent LS sample-burden rows are available yet.")
        return "\n".join(lines) + "\n"

    sample_burden = sample_burden.sort_values(
        ["viral_neighbor_beta_group_total", "sample_id"],
        ascending=[False, True],
    )
    total_beta_groups = int(sample_burden["beta_group_total"].sum())
    viral_beta_groups = int(sample_burden["viral_neighbor_beta_group_total"].sum())
    exact_beta_groups = int(sample_burden["exact_beta_group_total"].sum())

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Discovery samples: {len(sample_burden)}",
            f"- Sample-level recurrent beta groups: {total_beta_groups}",
            f"- Sample-level exact/near viral-neighbor beta groups: {viral_beta_groups}",
            f"- Sample-level exact viral CDR3-beta reuse groups: {exact_beta_groups}",
            "",
            "![Recurrent viral sample burden](../figures/ls_recurrent_viral_sample_burden.png)",
            "",
            "## Sample burden",
            "",
            "| Sample | Beta groups | Viral neighbors | Exact reuse | Top LS epitope | Top viral species |",
            "| --- | ---: | ---: | ---: | --- | --- |",
        ]
    )

    for row in sample_burden.head(max_rows).to_dict("records"):
        lines.append(_recurrent_sample_burden_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "Sample rows are still discovery-sample summaries, not "
                "longitudinal clinical-outcome records."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def render_recurrent_viral_endpoint_readiness_markdown(
    readiness: pd.DataFrame,
) -> str:
    """Render current and missing clinical endpoint support for the LS scan."""
    lines = [
        "# Recurrent LS clinical endpoint readiness",
        "",
    ]
    if readiness.empty:
        lines.append("No recurrent LS clinical endpoint-readiness rows are available yet.")
        return "\n".join(lines) + "\n"

    available = readiness.loc[
        readiness["endpoint_status"].map(str).str.startswith("source_annotation")
    ]
    missing = readiness.loc[
        readiness["endpoint_status"].map(str).eq("missing_outcome_data")
    ]
    supported = available.loc[
        available["endpoint_status"].eq("source_annotation_supported")
    ]

    lines.extend(
        [
            "## At a glance",
            "",
            f"- Source-annotation endpoints tested: {len(available)}",
            f"- Well-supported source-annotation endpoints: {len(supported)}",
            f"- Missing donor-outcome endpoints: {len(missing)}",
            "",
            "## Readiness table",
            "",
            "| Endpoint | Status | Current unit | Viral-neighbor positives | Needed next |",
            "| --- | --- | --- | ---: | --- |",
        ]
    )

    for row in readiness.to_dict("records"):
        lines.append(_recurrent_endpoint_readiness_markdown_row(row))

    lines.extend(
        [
            "",
            (
                "Rows marked `source_annotation_*` are beta-group summaries from "
                "the Duzagac recurrent TCR tables. They are not donor-matched "
                "incidence, relapse, survival, or viral-exposure endpoints."
            ),
        ]
    )

    return "\n".join(lines).rstrip() + "\n"


def build_model_input_report(model_inputs: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Build compact inspection tables for TCR-pMHC model inputs."""
    return {
        "summary": summarize_model_inputs(model_inputs),
        "ready": select_ready_model_inputs(model_inputs),
        "blocked": select_blocked_model_inputs(model_inputs),
    }


def summarize_model_inputs(model_inputs: pd.DataFrame) -> pd.DataFrame:
    """Count model inputs by context and readiness status."""
    if model_inputs.empty:
        return pd.DataFrame(columns=MODEL_INPUT_SUMMARY_COLUMNS)

    return (
        model_inputs.groupby(
            ["target_context", "model_input_status"],
            dropna=False,
        )
        .agg(
            model_count=("model_id", "size"),
            candidate_count=("candidate_id", "nunique"),
        )
        .reset_index()
        .assign(
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
            _status_order=lambda df: df["model_input_status"].map(
                MODEL_INPUT_STATUS_ORDER
            ),
        )
        .sort_values(["_context_order", "_status_order", "target_context"])
        .loc[:, MODEL_INPUT_SUMMARY_COLUMNS]
        .reset_index(drop=True)
    )


def select_ready_model_inputs(model_inputs: pd.DataFrame) -> pd.DataFrame:
    """Select runnable model inputs with their AF3 JSON and FASTA paths."""
    if model_inputs.empty:
        return pd.DataFrame(columns=READY_MODEL_INPUT_COLUMNS)

    return _sort_model_inputs(
        model_inputs.loc[model_inputs["model_input_status"].eq("ready")]
    ).loc[:, READY_MODEL_INPUT_COLUMNS]


def select_blocked_model_inputs(model_inputs: pd.DataFrame) -> pd.DataFrame:
    """Select model inputs that still lack at least one sequence."""
    if model_inputs.empty:
        return pd.DataFrame(columns=BLOCKED_MODEL_INPUT_COLUMNS)

    return _sort_model_inputs(
        model_inputs.loc[model_inputs["model_input_status"].ne("ready")]
    ).loc[:, BLOCKED_MODEL_INPUT_COLUMNS]


def build_top_ready_model_report(
    ready_model_inputs: pd.DataFrame,
    max_pairs: int = 4,
    batch_name: str = "first_boltz_af3_smoke",
) -> dict[str, pd.DataFrame]:
    """Build paired and selected-batch tables for runnable model inputs."""
    ready_pairs = build_ready_model_pairs(
        ready_model_inputs,
        max_pairs=max_pairs,
    )
    return {
        "ready_pairs": ready_pairs,
        "top_ready_model_inputs": select_top_ready_model_inputs(
            ready_model_inputs,
            ready_pairs,
            batch_name=batch_name,
        ),
    }


def build_ready_model_pairs(
    ready_model_inputs: pd.DataFrame,
    max_pairs: int = 4,
) -> pd.DataFrame:
    """Pair candidates with both LS and viral model inputs ready to run."""
    if max_pairs <= 0:
        raise ValueError("max_pairs must be positive.")
    if ready_model_inputs.empty:
        return pd.DataFrame(columns=READY_MODEL_PAIR_COLUMNS)

    ls_rows = ready_model_inputs.loc[ready_model_inputs["target_context"].eq("ls")]
    viral_rows = ready_model_inputs.loc[
        ready_model_inputs["target_context"].eq("viral")
    ]
    pairs = ls_rows.merge(
        viral_rows,
        on="candidate_id",
        how="inner",
        suffixes=("_ls", "_viral"),
    )
    if pairs.empty:
        return pd.DataFrame(columns=READY_MODEL_PAIR_COLUMNS)

    pairs = (
        pairs.assign(
            candidate_tier=lambda df: df["candidate_tier_ls"],
            triage_score=lambda df: pd.to_numeric(df["triage_score_ls"]),
            ls_clone_id=lambda df: df["ls_clone_id_ls"],
            ls_epitope=lambda df: df["ls_epitope_ls"],
            viral_antigen_species=lambda df: df["viral_antigen_species_ls"],
            ls_model_input_id=lambda df: df["model_input_id_ls"],
            viral_model_input_id=lambda df: df["model_input_id_viral"],
            ls_peptide=lambda df: df["peptide_ls"],
            viral_peptide=lambda df: df["peptide_viral"],
            hla=lambda df: df["hla_ls"],
            ls_alphafold3_json=lambda df: df["alphafold3_json_ls"],
            viral_alphafold3_json=lambda df: df["alphafold3_json_viral"],
            ls_multichain_fasta=lambda df: df["multichain_fasta_ls"],
            viral_multichain_fasta=lambda df: df["multichain_fasta_viral"],
        )
        .sort_values(
            ["triage_score", "candidate_id"],
            ascending=[False, True],
        )
        .reset_index(drop=True)
        .assign(
            selection_rank=lambda df: range(1, len(df) + 1),
            selected_for_first_batch=lambda df: df["selection_rank"].le(max_pairs),
        )
    )

    return pairs.loc[:, READY_MODEL_PAIR_COLUMNS]


def select_top_ready_model_inputs(
    ready_model_inputs: pd.DataFrame,
    ready_pairs: pd.DataFrame,
    batch_name: str = "first_boltz_af3_smoke",
) -> pd.DataFrame:
    """Select paired LS and viral model inputs for the configured modeling batch."""
    if ready_model_inputs.empty or ready_pairs.empty:
        return pd.DataFrame(columns=TOP_READY_MODEL_INPUT_COLUMNS)

    first_batch_pairs = ready_pairs.loc[
        ready_pairs["selected_for_first_batch"].map(_bool),
        ["candidate_id", "selection_rank"],
    ]
    if first_batch_pairs.empty:
        return pd.DataFrame(columns=TOP_READY_MODEL_INPUT_COLUMNS)

    return (
        ready_model_inputs.merge(
            first_batch_pairs,
            on="candidate_id",
            how="inner",
        )
        .assign(
            batch_name=batch_name,
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
        )
        .sort_values(["selection_rank", "_context_order"])
        .loc[:, TOP_READY_MODEL_INPUT_COLUMNS]
        .reset_index(drop=True)
    )


def build_benchmark_report(
    clone_summary: pd.DataFrame,
    viral_species_summary: pd.DataFrame,
    peptide_quantiles: pd.DataFrame,
    baseline_metrics: pd.DataFrame,
) -> dict[str, pd.DataFrame]:
    """Build compact report tables from benchmark summary outputs."""
    return {
        "overview": summarize_overview(
            clone_summary,
            viral_species_summary,
            peptide_quantiles,
            baseline_metrics,
        ),
        "positive_clones": summarize_positive_clones(clone_summary),
        "positive_viral_species": summarize_positive_viral_species(
            viral_species_summary
        ),
        "baseline_leaderboard": build_baseline_leaderboard(baseline_metrics),
    }


def summarize_overview(
    clone_summary: pd.DataFrame,
    viral_species_summary: pd.DataFrame,
    peptide_quantiles: pd.DataFrame,
    baseline_metrics: pd.DataFrame,
) -> pd.DataFrame:
    """Summarize the benchmark into one row for the v0.1 report."""
    if clone_summary.empty:
        return pd.DataFrame(columns=REPORT_OVERVIEW_COLUMNS)

    positive_species = _positive_rows(viral_species_summary)
    positive_peptides = _label_row(peptide_quantiles, label=1)
    control_peptides = _label_row(peptide_quantiles, label=0)
    best_baseline = build_baseline_leaderboard(baseline_metrics).head(1)

    best_score = best_baseline.iloc[0] if not best_baseline.empty else None

    return pd.DataFrame(
        [
            {
                "ls_clones": len(clone_summary),
                "positive_ls_clones": int(
                    clone_summary["positive_count"].astype(int).gt(0).sum()
                ),
                "positive_examples": int(clone_summary["positive_count"].sum()),
                "control_examples": int(clone_summary["control_count"].sum()),
                "positive_hla_match_count": int(
                    clone_summary["positive_hla_match_count"].sum()
                ),
                "control_hla_match_count": int(
                    clone_summary["control_hla_match_count"].sum()
                ),
                "positive_viral_species": len(positive_species),
                "positive_peptide_edit_similarity_median": _optional_float(
                    positive_peptides,
                    "peptide_edit_similarity_median",
                ),
                "control_peptide_edit_similarity_median": _optional_float(
                    control_peptides,
                    "peptide_edit_similarity_median",
                ),
                "best_baseline_score": (
                    best_score["score_name"] if best_score is not None else ""
                ),
                "best_average_precision": (
                    best_score["average_precision"] if best_score is not None else None
                ),
                "best_roc_auc": best_score["roc_auc"] if best_score is not None else None,
            }
        ],
        columns=REPORT_OVERVIEW_COLUMNS,
    )


def summarize_positive_clones(clone_summary: pd.DataFrame) -> pd.DataFrame:
    """Keep LS clones that contributed exact-reuse positives."""
    if clone_summary.empty:
        return pd.DataFrame(columns=REPORT_POSITIVE_CLONE_COLUMNS)

    return (
        clone_summary.loc[clone_summary["positive_count"].astype(int).gt(0)]
        .loc[:, REPORT_POSITIVE_CLONE_COLUMNS]
        .sort_values(["positive_count", "ls_clone_id"], ascending=[False, True])
        .reset_index(drop=True)
    )


def summarize_positive_viral_species(
    viral_species_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Keep viral species observed among exact-reuse positives."""
    if viral_species_summary.empty:
        return pd.DataFrame(columns=REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS)

    positive_species = _positive_rows(viral_species_summary).rename(
        columns={"rows": "positive_count"}
    )
    return (
        positive_species.loc[:, REPORT_POSITIVE_VIRAL_SPECIES_COLUMNS]
        .sort_values(
            ["positive_count", "viral_antigen_species"],
            ascending=[False, True],
        )
        .reset_index(drop=True)
    )


def build_baseline_leaderboard(baseline_metrics: pd.DataFrame) -> pd.DataFrame:
    """Rank peptide-only benchmark scores by average precision."""
    if baseline_metrics.empty:
        return pd.DataFrame(columns=REPORT_BASELINE_LEADERBOARD_COLUMNS)

    leaderboard_scores = baseline_metrics.loc[
        baseline_metrics["score_name"].isin(BENCHMARK_LEADERBOARD_SCORE_COLUMNS)
    ]
    if leaderboard_scores.empty:
        return pd.DataFrame(columns=REPORT_BASELINE_LEADERBOARD_COLUMNS)

    leaderboard = (
        leaderboard_scores.sort_values(
            ["average_precision", "roc_auc", "score_name"],
            ascending=[False, False, True],
        )
        .reset_index(drop=True)
        .assign(rank=lambda df: range(1, len(df) + 1))
    )

    return leaderboard.loc[:, REPORT_BASELINE_LEADERBOARD_COLUMNS]


def build_neighbor_report(
    neighbors: pd.DataFrame,
    top_n_per_clone: int = 3,
) -> dict[str, pd.DataFrame]:
    """Build compact report tables from LS-vs-viral neighbor rows."""
    return {
        "top_neighbors": select_top_neighbors(
            neighbors,
            top_n_per_clone=top_n_per_clone,
        ),
        "clone_summary": summarize_neighbors_by_clone(neighbors),
        "viral_species_summary": summarize_neighbors_by_viral_species(neighbors),
    }


def select_top_neighbors(
    neighbors: pd.DataFrame,
    top_n_per_clone: int = 3,
) -> pd.DataFrame:
    """Keep the nearest viral TCR neighbors for each LS TCR."""
    if top_n_per_clone <= 0:
        raise ValueError("top_n_per_clone must be positive.")
    if neighbors.empty:
        return pd.DataFrame(columns=NEIGHBOR_TOP_COLUMNS)

    top_neighbors = neighbors.loc[
        pd.to_numeric(neighbors["neighbor_rank"]).le(top_n_per_clone)
    ]
    return (
        top_neighbors.loc[:, NEIGHBOR_TOP_COLUMNS]
        .sort_values(["ls_clone_id", "neighbor_rank"])
        .reset_index(drop=True)
    )


def summarize_neighbors_by_clone(neighbors: pd.DataFrame) -> pd.DataFrame:
    """Summarize nearest viral TCR neighborhoods for each LS clone."""
    if neighbors.empty:
        return pd.DataFrame(columns=NEIGHBOR_CLONE_SUMMARY_COLUMNS)

    return (
        neighbors.groupby(["ls_clone_id", "ls_epitope", "ls_hla"], dropna=False)
        .agg(
            neighbor_count=("neighbor_id", "size"),
            closest_cdr3b_edit_distance=("cdr3b_edit_distance", "min"),
            best_cdr3b_edit_similarity=("cdr3b_edit_similarity", "max"),
            best_peptide_edit_similarity=("peptide_edit_similarity", "max"),
            trbv_match_count=("trbv_match", _sum_bool),
            trbj_match_count=("trbj_match", _sum_bool),
            unique_viral_species=("viral_antigen_species", "nunique"),
            unique_viral_peptides=("viral_peptide", "nunique"),
        )
        .reset_index()
        .loc[:, NEIGHBOR_CLONE_SUMMARY_COLUMNS]
        .sort_values(
            [
                "closest_cdr3b_edit_distance",
                "best_peptide_edit_similarity",
                "ls_clone_id",
            ],
            ascending=[True, False, True],
        )
        .reset_index(drop=True)
    )


def summarize_neighbors_by_viral_species(neighbors: pd.DataFrame) -> pd.DataFrame:
    """Summarize nearest-neighbor rows by viral antigen species."""
    if neighbors.empty:
        return pd.DataFrame(columns=NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS)

    return (
        neighbors.groupby("viral_antigen_species", dropna=False)
        .agg(
            neighbor_count=("neighbor_id", "size"),
            unique_ls_clones=("ls_clone_id", "nunique"),
            unique_viral_peptides=("viral_peptide", "nunique"),
            closest_cdr3b_edit_distance=("cdr3b_edit_distance", "min"),
            median_cdr3b_edit_similarity=("cdr3b_edit_similarity", "median"),
            median_peptide_edit_similarity=("peptide_edit_similarity", "median"),
        )
        .reset_index()
        .loc[:, NEIGHBOR_VIRAL_SPECIES_SUMMARY_COLUMNS]
        .sort_values(
            ["neighbor_count", "unique_ls_clones", "viral_antigen_species"],
            ascending=[False, False, True],
        )
        .reset_index(drop=True)
    )


def _positive_rows(df: pd.DataFrame) -> pd.DataFrame:
    return df.loc[df["label"].astype(int).eq(1)]


def _label_row(df: pd.DataFrame, label: int) -> pd.Series:
    matches = df.loc[df["label"].astype(int).eq(label)]
    if matches.empty:
        return pd.Series(dtype=object)

    return matches.iloc[0]


def _optional_float(row: pd.Series, column: str) -> float | None:
    if row.empty or pd.isna(row[column]):
        return None

    return float(row[column])


def _sum_bool(values: pd.Series) -> int:
    return int(
        values.map(_bool).sum()
    )


def _candidate_interpretation(row: dict[str, object]) -> str:
    if _bool(row["likely_public_cmv"]):
        return "deprioritized public CMV NLVPMVATV beta-neighbor"
    if _bool(row["exact_cdr3b_reuse"]) and _bool(row["same_trbv"]) and _bool(row["same_trbj"]):
        return "exact beta reuse with matching TRBV/TRBJ"
    if _bool(row["exact_cdr3b_reuse"]):
        return "exact beta reuse"
    if _bool(row["same_trbv"]) and _bool(row["same_trbj"]):
        return "near beta neighbor with matching TRBV/TRBJ"
    if _bool(row["same_trbj"]):
        return "near beta neighbor with matching TRBJ"

    return "near beta neighbor"


def _candidate_markdown_row(row: dict[str, object]) -> str:
    values = [
        str(row["rank"]),
        _clone_label(row["ls_clone_id"]),
        f"{row['viral_antigen_species']} {row['viral_epitope']}",
        _hla_label(row),
        _cdr3b_label(row),
        row["interpretation"],
        _modeling_label(row),
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _boltz_context_markdown_row(row: dict[str, object]) -> str:
    values = [
        row["structure_label"],
        row["peptide"],
        _format_float(row["structure_confidence"]),
        _format_float(row["iptm"]),
        str(int(row["cdr3a_contact_count"])),
        str(int(row["cdr3b_contact_count"])),
        row["cdr3b_peptide_positions"],
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _boltz_cross_dock_markdown_row(row: dict[str, object]) -> str:
    values = [
        row["structure_label"],
        f"{_format_float(row['cdr3b_centroid_distance_to_native_source'])} A",
        f"{_format_float(row['peptide_ca_rmsd_to_native_target'])} A",
        (
            f"{int(row['cdr3b_contact_count'])}/"
            f"{int(row['native_source_cdr3b_contact_count'])}"
        ),
        row["shared_cdr3b_peptide_positions"],
        _format_float(row["cdr3b_peptide_position_jaccard_to_native_source"]),
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _boltz_atlas_native_markdown_row(
    row: dict[str, object],
    overlap_row: dict[str, object],
) -> str:
    values = [
        str(int(row["selection_rank"])),
        f"{row['ls_epitope']} vs {row['viral_antigen_species']}",
        row["hla"],
        f"{_format_float(row['peptide_ca_rmsd'])} A",
        f"{_format_float(row['cdr3b_centroid_distance'])} A",
        overlap_row.get("shared_cdr3b_peptide_positions", ""),
        _format_float(overlap_row.get("cdr3b_peptide_position_jaccard")),
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _boltz_atlas_cross_dock_markdown_row(row: dict[str, object]) -> str:
    values = [
        str(int(row["selection_rank"])),
        row["structure_label"],
        _format_float(row["iptm"]),
        f"{_format_float(row['cdr3b_centroid_distance_to_native_source'])} A",
        f"{_format_float(row['peptide_ca_rmsd_to_native_target'])} A",
        (
            f"{int(row['cdr3b_contact_count'])}/"
            f"{int(row['native_source_cdr3b_contact_count'])}"
        ),
        row["shared_cdr3b_peptide_positions"],
        _format_float(row["cdr3b_peptide_position_jaccard_to_native_source"]),
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _clinical_group_markdown_row(row: dict[str, object]) -> str:
    values = [
        row["exact_cdr3b_reuse_status"],
        str(int(row["clone_count"])),
        str(int(row["candidate_count_sum"])),
        str(int(row["structure_ready_clone_count"])),
        str(int(row["survivor_blood_count_sum"])),
        str(int(row["previvor_blood_count_sum"])),
        str(int(row["tumor_adca_count_sum"])),
        str(int(row["premalignant_ta_count_sum"])),
        str(int(row["mmrd_crc_associated_count"])),
        str(int(row["public_count"])),
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _clinical_candidate_markdown_row(row: dict[str, object]) -> str:
    values = [
        str(int(row["candidate_rank"])),
        _clone_label(row["ls_clone_id"]),
        f"{row['viral_antigen_species']} {row['viral_epitope']}",
        _cdr3b_label(row),
        f"{int(row['survivor_blood_count'])} / {int(row['previvor_blood_count'])}",
        f"{int(row['tumor_adca_count'])} / {int(row['premalignant_ta_count'])}",
        "yes" if _bool(row["mmrd_crc_associated"]) else "no",
    ]
    return "| " + " | ".join(_markdown_cell(value) for value in values) + " |"


def _boltz_pair_bullets(
    pair_row: dict[str, object],
    overlap_row: dict[str, object],
) -> list[str]:
    bullets = []
    if pair_row:
        bullets.extend(
            [
                (
                    "- Native peptide C-alpha RMSD after HLA/B2M alignment: "
                    f"{_format_float(pair_row['peptide_ca_rmsd'])} A"
                ),
                (
                    "- Native CDR3-beta centroid distance after HLA/B2M "
                    f"alignment: {_format_float(pair_row['cdr3b_centroid_distance'])} A"
                ),
            ]
        )

    if overlap_row:
        bullets.extend(
            [
                (
                    "- Native CDR3-beta shared peptide positions: "
                    f"{_markdown_cell(overlap_row['shared_cdr3b_peptide_positions'])}"
                ),
                (
                    "- Native CDR3-beta peptide-position Jaccard: "
                    f"{_format_float(overlap_row['cdr3b_peptide_position_jaccard'])}"
                ),
            ]
        )

    return bullets


def _sort_model_inputs(model_inputs: pd.DataFrame) -> pd.DataFrame:
    return (
        model_inputs.assign(
            _context_order=lambda df: df["target_context"].map(MODEL_CONTEXT_ORDER),
        )
        .sort_values(
            ["triage_score", "candidate_id", "_context_order"],
            ascending=[False, True, True],
        )
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def _clone_label(value: object) -> str:
    return _text(value).rsplit(":", 1)[-1]


def _hla_label(row: dict[str, object]) -> str:
    ls_hla = _text(row["ls_hla"])
    viral_hla = _text(row["viral_hla"])
    if ls_hla == viral_hla:
        return viral_hla

    return f"{ls_hla} vs {viral_hla}"


def _cdr3b_label(row: dict[str, object]) -> str:
    distance = int(row["best_cdr3b_edit_distance"])
    if distance == 0:
        return "exact"

    return f"edit {distance}; similarity {float(row['best_cdr3b_edit_similarity']):.3f}"


def _modeling_label(row: dict[str, object]) -> str:
    if _bool(row["tcr_pmhc_model_ready"]):
        return f"{row['chain_context_level']}; ready"

    return f"{row['chain_context_level']}; missing {_text(row['missing_inputs'])}"


def _markdown_cell(value: object) -> str:
    return _text(value).replace("\\", "\\\\").replace("|", "\\|").replace("*", "\\*")


def _format_float(value: object, digits: int = 3) -> str:
    if pd.isna(value):
        return ""

    return f"{float(value):.{digits}f}"


def _boltz_decoy_null_markdown_row(row: dict[str, object]) -> str:
    cross_dock = (
        f"{row['source_tcr_label']} TCR on "
        f"{'viral' if row['target_pmhc_context'] == 'viral' else row['ls_epitope']} pMHC"
    )
    return (
        f"| {int(row['selection_rank'])} "
        f"| {_markdown_cell(cross_dock)} "
        f"| {_format_float(row['observed_iptm'])} "
        f"| {_format_float(row['decoy_iptm_median'])} "
        f"| {_format_float(row['decoy_iptm_max'])} "
        f"| {int(row['iptm_decoys_ge_observed'])}/{int(row['completed_decoy_count'])} "
        f"| {_format_float(row['empirical_iptm_p_ge'])} |"
    )


def _structure_decoy_clinical_markdown_row(row: dict[str, object]) -> str:
    candidate = (
        f"{row['ls_epitope']} / {row['viral_antigen_species']} "
        f"{row['viral_epitope']}"
    )
    observed = int(row["observed_decoy_group_count"])
    beat_all = int(row["observed_beat_all_decoy_count"])
    beat = f"{beat_all}/{observed}" if observed else "decoys only"
    clinical = (
        f"S {int(row['survivor_blood_count'])}; "
        f"P {int(row['previvor_blood_count'])}; "
        f"ADCA {int(row['tumor_adca_count'])}; "
        f"TA {int(row['premalignant_ta_count'])}"
    )
    return (
        f"| {int(row['candidate_rank'])} "
        f"| {_markdown_cell(candidate)} "
        f"| {beat} "
        f"| {int(row['completed_decoy_count'])} "
        f"| {_markdown_cell(clinical)} "
        f"| {'yes' if _bool(row['mmrd_crc_associated']) else 'no'} "
        f"| {'yes' if _bool(row['is_public']) else 'no'} |"
    )


def _structure_decoy_clone_clinical_markdown_row(row: dict[str, object]) -> str:
    if _text(row["best_decoy_viral_antigen_species"]):
        viral = (
            f"{row['best_decoy_viral_antigen_species']} "
            f"{row['best_decoy_viral_epitope']}"
        )
    else:
        viral = "not Boltz-tested"

    clinical = (
        f"S {int(row['survivor_blood_count'])}; "
        f"P {int(row['previvor_blood_count'])}; "
        f"ADCA {int(row['tumor_adca_count'])}; "
        f"TA {int(row['premalignant_ta_count'])}"
    )
    candidates = (
        f"{int(row['decoy_candidate_count'])}/"
        f"{int(row['candidate_count'])}"
    )
    clone = _markdown_cell(str(row["ls_clone_id"]).rsplit(":", 1)[-1])
    return (
        f"| {clone} "
        f"| {_markdown_cell(viral)} "
        f"| {_markdown_cell(_decoy_signal_label(row['boltz_decoy_signal']))} "
        f"| {_markdown_cell(clinical)} "
        f"| {candidates} "
        f"| {'yes' if _bool(row['mmrd_crc_associated']) else 'no'} "
        f"| {'yes' if _bool(row['is_public']) else 'no'} |"
    )


def _structure_decoy_evidence_atlas_markdown_row(row: dict[str, object]) -> str:
    target = (
        f"{row['ls_epitope']} / {row['viral_antigen_species']} "
        f"{row['viral_epitope']}"
    )
    clone = _markdown_cell(str(row["ls_clone_id"]).rsplit(":", 1)[-1])
    support = (
        f"{int(row['supported_direction_count'])}/"
        f"{int(row['observed_direction_count'])} observed; "
        f"{_format_count(row['completed_decoy_count'], 'decoy')}"
    )
    margin = _format_float_range(
        row["worst_observed_iptm_margin"],
        row["best_observed_iptm_margin"],
    )
    jaccard = (
        f"{_format_float_or_na(row['ls_tcr_on_viral_cdr3b_jaccard'])} / "
        f"{_format_float_or_na(row['viral_tcr_on_ls_cdr3b_jaccard'])}"
    )
    clinical = (
        f"blood {int(row['survivor_previvor_blood_count'])}; "
        f"tumor/TA {int(row['tumor_ta_count'])}; "
        f"MMRd CRC {'yes' if _bool(row['mmrd_crc_associated']) else 'no'}"
    )
    return (
        f"| {int(row['candidate_rank'])} "
        f"| {_markdown_cell(target)} "
        f"| {clone} "
        f"| {_markdown_cell(support)} "
        f"| {margin} "
        f"| {jaccard} "
        f"| {_markdown_cell(clinical)} |"
    )


def _format_count(value: object, singular: str) -> str:
    count = int(value)
    suffix = "" if count == 1 else "s"
    return f"{count} {singular}{suffix}"


def _format_float_or_na(value: object, digits: int = 3) -> str:
    formatted = _format_float(value, digits=digits)
    return formatted if formatted else "n/a"


def _format_float_range(low: object, high: object, digits: int = 3) -> str:
    low_text = _format_float(low, digits=digits)
    high_text = _format_float(high, digits=digits)
    if not low_text and not high_text:
        return "n/a"
    if low_text == high_text:
        return low_text

    return f"{low_text} to {high_text}"


_CRC_TUMOR_TISSUES = frozenset(("primary tumor", "metastasis tumor"))


def _crc_overlap_by_tissue(overlap: pd.DataFrame) -> pd.DataFrame:
    by_tissue = overlap.copy()
    by_tissue["cell_count"] = pd.to_numeric(
        by_tissue["cell_count"], errors="coerce"
    ).fillna(0)
    return (
        by_tissue.groupby("tissue", as_index=False)
        .agg(
            exact_rows=("sample_id", "size"),
            cell_count=("cell_count", "sum"),
        )
        .sort_values(["cell_count", "exact_rows", "tissue"], ascending=[False, False, True])
        .reset_index(drop=True)
    )


def _positive_crc_summary_rows(summary: pd.DataFrame) -> pd.DataFrame:
    if summary.empty:
        return summary

    hits = summary.copy()
    hits["crc_gse164522_cell_count"] = pd.to_numeric(
        hits["crc_gse164522_cell_count"], errors="coerce"
    ).fillna(0)
    for column in ("crc_gse164522_sample_count", "crc_gse164522_patient_count"):
        hits[column] = pd.to_numeric(hits[column], errors="coerce").fillna(0)

    return hits.loc[hits["crc_gse164522_cell_count"].gt(0)].reset_index(drop=True)


def _crc_beta_group_markdown_row(row: dict[str, object]) -> str:
    beta = _tcr_key(row, "cdr3b", "trbv", "trbj")
    viral = _viral_label(row)
    return (
        f"| {_markdown_cell(row['epitope_id'])} "
        f"| {_markdown_cell(row['hla'])} "
        f"| `{_markdown_cell(beta)}` "
        f"| {_markdown_cell(viral)} "
        f"| {int(row['crc_gse164522_cell_count'])} "
        f"| {int(row['crc_gse164522_sample_count'])} "
        f"| {int(row['crc_gse164522_patient_count'])} "
        f"| {_markdown_cell(row['crc_gse164522_tissues'])} |"
    )


def _crc_overlap_markdown_row(row: dict[str, object]) -> str:
    alpha = _tcr_key(row, "cdr3a", "trav", "traj")
    beta = _tcr_key(row, "cdr3b", "trbv", "trbj")
    viral = _viral_label(row)
    return (
        f"| {_markdown_cell(row['patient_id'])} "
        f"| {_markdown_cell(row['tissue'])} "
        f"| {_markdown_cell(row['epitope_id'])} "
        f"| `{_markdown_cell(alpha)}` "
        f"| `{_markdown_cell(beta)}` "
        f"| {_markdown_cell(viral)} "
        f"| {int(row['cell_count'])} |"
    )


def _tcr_key(row: dict[str, object], cdr3: str, v_gene: str, j_gene: str) -> str:
    return " / ".join(_text(row[column]) or "-" for column in (cdr3, v_gene, j_gene))


def _viral_label(row: dict[str, object]) -> str:
    species = _text(row.get("best_viral_antigen_species"))
    epitope = _text(row.get("best_viral_epitope"))
    if not species and not epitope:
        return "none"
    return " ".join(value for value in (species, epitope) if value)


def _unique_count(table: pd.DataFrame, column: str) -> int:
    if table.empty or column not in table:
        return 0

    return int(table[column].dropna().map(_text).loc[lambda values: values.ne("")].nunique())


def _int_sum(table: pd.DataFrame, column: str) -> int:
    if table.empty or column not in table:
        return 0

    return int(pd.to_numeric(table[column], errors="coerce").fillna(0).sum())


def _clinical_source_enrichment_markdown_row(row: dict[str, object]) -> str:
    return (
        f"| {_markdown_cell(row['group_label'])} "
        f"| {int(row['clone_count'])} "
        f"| {int(row['blood_count_sum'])} "
        f"| {int(row['tissue_count_sum'])} "
        f"| {_format_float(row['blood_fraction'])} "
        f"| {_format_float(row['odds_ratio_vs_recurrent'])} "
        f"| {_format_float(row['fisher_p_vs_recurrent'])} |"
    )


def _recurrent_feature_enrichment_markdown_row(row: dict[str, object]) -> str:
    viral_counts = (
        f"{int(row['viral_neighbor_positive'])}/"
        f"{int(row['viral_neighbor_total'])}"
    )
    non_neighbor_counts = (
        f"{int(row['non_neighbor_positive'])}/"
        f"{int(row['non_neighbor_total'])}"
    )
    return (
        f"| {_markdown_cell(row['feature_label'])} "
        f"| {viral_counts} "
        f"| {non_neighbor_counts} "
        f"| {_format_float(row['viral_neighbor_fraction'])} "
        f"| {_format_float(row['non_neighbor_fraction'])} "
        f"| {_format_float(row['odds_ratio'])} "
        f"| {_format_float(row['fisher_p'])} |"
    )


def _recurrent_neighbor_markdown_row(row: dict[str, object]) -> str:
    flags = []
    if int(row["survivor_blood_count"]) > 0 or int(row["previvor_blood_count"]) > 0:
        flags.append(
            f"blood {int(row['survivor_blood_count'])}+{int(row['previvor_blood_count'])}"
        )
    if int(row["tumor_adca_count"]) > 0 or int(row["premalignant_ta_count"]) > 0:
        flags.append(
            f"tissue {int(row['tumor_adca_count'])}+{int(row['premalignant_ta_count'])}"
        )
    if int(row["mmrd_crc_overlap_count"]) > 0:
        flags.append(f"MMRd CRC {int(row['mmrd_crc_overlap_count'])}")
    if _bool(row["is_public"]):
        flags.append("public")
    if _bool(row["is_dual_reactive"]):
        flags.append("dual")

    return (
        f"| {_markdown_cell(row['epitope_id'])} "
        f"| `{_markdown_cell(row['cdr3b'])}` "
        f"| {_markdown_cell(row['best_viral_antigen_species'])} "
        f"{_markdown_cell(row['best_viral_epitope'])} "
        f"| {int(row['nearest_cdr3b_edit_distance'])} "
        f"| {_format_float(row['best_peptide_edit_similarity'])} "
        f"| {_markdown_cell(', '.join(flags) if flags else 'none')} |"
    )


def _recurrent_stratified_null_markdown_row(row: dict[str, object]) -> str:
    viral_neighbor_total = int(row["viral_neighbor_total"])
    null_low = (
        float(row["null_p05_positive"]) / viral_neighbor_total
        if viral_neighbor_total
        else float("nan")
    )
    null_high = (
        float(row["null_p95_positive"]) / viral_neighbor_total
        if viral_neighbor_total
        else float("nan")
    )
    return (
        f"| {_markdown_cell(row['feature_label'])} "
        f"| {int(row['observed_positive'])}/{viral_neighbor_total} "
        f"| {_format_float(row['observed_fraction'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(null_low)}-{_format_float(null_high)} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_species_sensitivity_markdown_row(row: dict[str, object]) -> str:
    withheld = (
        "none"
        if row["withheld_species"] == "none"
        else _markdown_cell(row["withheld_species"])
    )
    return (
        f"| {withheld} "
        f"| {int(row['viral_neighbor_total'])} "
        f"| {int(row['lost_viral_neighbor_beta_groups'])} "
        f"| {int(row['observed_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_epitope_sensitivity_markdown_row(row: dict[str, object]) -> str:
    withheld = (
        "none"
        if row["withheld_epitope"] == "none"
        else _markdown_cell(row["withheld_epitope"])
    )
    return (
        f"| {withheld} "
        f"| {int(row['viral_neighbor_total'])} "
        f"| {int(row['lost_viral_neighbor_beta_groups'])} "
        f"| {int(row['observed_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_target_sensitivity_markdown_row(row: dict[str, object]) -> str:
    withheld = (
        "none"
        if row["withheld_viral_target"] == "none"
        else _markdown_cell(row["withheld_viral_target"])
    )
    return (
        f"| {withheld} "
        f"| {int(row['retained_viral_target_count'])} "
        f"| {int(row['viral_neighbor_total'])} "
        f"| {int(row['lost_viral_neighbor_beta_groups'])} "
        f"| {int(row['observed_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_sample_sensitivity_markdown_row(row: dict[str, object]) -> str:
    withheld = (
        "none"
        if row["withheld_sample_id"] == "none"
        else _markdown_cell(row["withheld_sample_id"])
    )
    return (
        f"| {withheld} "
        f"| {int(row['viral_neighbor_total'])} "
        f"| {int(row['lost_viral_neighbor_beta_groups'])} "
        f"| {int(row['observed_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_vdjdb_sensitivity_markdown_row(row: dict[str, object]) -> str:
    return (
        f"| {int(row['min_vdjdb_score'])} "
        f"| {int(row['retained_neighbor_count'])} "
        f"| {int(row['viral_neighbor_total'])} "
        f"| {int(row['lost_viral_neighbor_beta_groups'])} "
        f"| {int(row['observed_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_format_float(row['null_median_fraction'])} "
        f"| {_format_float(row['empirical_p_ge'])} |"
    )


def _recurrent_feature_support_markdown_row(row: dict[str, object]) -> str:
    return (
        f"| {_markdown_cell(row['table_level'])} "
        f"| {_markdown_cell(row['feature_label'])} "
        f"| {int(row['feature_positive_total'])}/{int(row['entry_total'])} "
        f"| {int(row['viral_neighbor_positive'])}/{int(row['viral_neighbor_total'])} "
        f"| {_markdown_cell(row['support_status'])} |"
    )


def _recurrent_sample_burden_markdown_row(row: dict[str, object]) -> str:
    return (
        f"| {_markdown_cell(row['sample_id'])} "
        f"| {int(row['beta_group_total'])} "
        f"| {int(row['viral_neighbor_beta_group_total'])} "
        f"| {int(row['exact_beta_group_total'])} "
        f"| {_markdown_cell(row['top_ls_epitope'])} "
        f"| {_markdown_cell(row['top_viral_species'])} |"
    )


def _recurrent_endpoint_readiness_markdown_row(row: dict[str, object]) -> str:
    return (
        f"| {_markdown_cell(row['endpoint_label'])} "
        f"| {_markdown_cell(row['endpoint_status'])} "
        f"| {_markdown_cell(row['analysis_unit'])} "
        f"| {int(row['viral_neighbor_positive'])} "
        f"| {_markdown_cell(row['needed_next'])} |"
    )


def _recurrent_beta_group_markdown_row(row: dict[str, object]) -> str:
    flags = []
    if int(row["survivor_blood_count"]) > 0 or int(row["previvor_blood_count"]) > 0:
        flags.append(
            f"blood {int(row['survivor_blood_count'])}+{int(row['previvor_blood_count'])}"
        )
    if int(row["tumor_adca_count"]) > 0 or int(row["premalignant_ta_count"]) > 0:
        flags.append(
            f"tissue {int(row['tumor_adca_count'])}+{int(row['premalignant_ta_count'])}"
        )
    if int(row["mmrd_crc_overlap_count"]) > 0:
        flags.append(f"MMRd CRC {int(row['mmrd_crc_overlap_count'])}")
    if _bool(row["is_public"]):
        flags.append("public")
    if _bool(row["is_dual_reactive"]):
        flags.append("dual")

    row_counts = (
        f"{int(row['recurrent_row_count'])}/"
        f"{int(row['sample_count'])}/"
        f"{int(row['unique_cdr3a_count'])}"
    )
    trbv_trbj = "/".join(
        value if value else "-"
        for value in (_text(row["trbv"]), _text(row["trbj"]))
    )
    return (
        f"| {_markdown_cell(row['epitope_id'])} "
        f"| `{_markdown_cell(row['cdr3b'])}` "
        f"| {_markdown_cell(trbv_trbj)} "
        f"| {row_counts} "
        f"| {_markdown_cell(row['best_viral_antigen_species'])} "
        f"{_markdown_cell(row['best_viral_epitope'])} "
        f"| {int(row['nearest_cdr3b_edit_distance'])} "
        f"| {_markdown_cell(', '.join(flags) if flags else 'none')} |"
    )


def _duzagac_status_markdown_row(row: dict[str, object]) -> str:
    powered_hits = int(row["powered_hit_comparison_count"])
    return (
        f"| {_markdown_cell(row['ls_status'])} "
        f"| {int(row['patient_count'])} "
        f"| {int(row['powered_patient_count'])} "
        f"| {powered_hits}/{int(row['powered_comparison_count'])} "
        f"| {int(row['positive_powered_clonotype_comparisons'])}/{powered_hits} "
        f"| {_format_float(row['median_powered_log2_clonotype_odds_ratio'])} "
        f"| {_format_float(row['median_powered_log2_cell_odds_ratio'])} |"
    )


def _duzagac_antigen_row(row: dict[str, object]) -> str:
    total = (
        f"{int(row['antigen_paired_clonotypes'])}/"
        f"{int(row['pan_t_paired_clonotypes'])}"
    )
    viral = (
        f"{int(row['antigen_viral_neighbor_clonotypes'])}/"
        f"{int(row['pan_t_viral_neighbor_clonotypes'])}"
    )
    return (
        f"| {_markdown_cell(row['patient_id'])} "
        f"| {_markdown_cell(row['ls_status'])} "
        f"| {_markdown_cell(row['epitope_id'])} "
        f"| {total} "
        f"| {viral} "
        f"| {_format_float(row['log2_viral_neighbor_clonotype_odds_ratio'])} |"
    )


def _duzagac_state_row(row: dict[str, object]) -> str:
    return (
        f"| {_markdown_cell(row['dominant_cell_state'])} "
        f"| {int(row['viral_neighbor_state_clonotypes'])} "
        f"| {int(row['other_recurrent_state_clonotypes'])} "
        f"| {_format_float(row['log2_pseudocount_odds_ratio'])} "
        f"| {_format_float(row['fisher_exact_p_value'])} |"
    )


def _decoy_signal_label(signal: object) -> str:
    return {
        "all_observed_beat_decoys": "any observed beats decoys",
        "some_observed_decoy_ge": "decoy >= observed",
        "decoys_only": "decoys only",
        "not_tested": "not tested",
    }.get(str(signal), _text(signal))


def _count_bool(df: pd.DataFrame, column: str) -> int:
    return int(df[column].map(_bool).sum())


def _count_same_hla(df: pd.DataFrame) -> int:
    return int(df["ls_hla"].map(_text).eq(df["viral_hla"].map(_text)).sum())


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
