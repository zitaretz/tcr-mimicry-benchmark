from pathlib import Path

import pandas as pd

from tcrmimicry.figures import (
    FIGURE_OUTPUTS,
    LITERATURE_FIGURE_OUTPUTS,
    NEIGHBOR_FIGURE_OUTPUTS,
    build_literature_case_figures,
    build_neighbor_figures,
    build_report_figures,
    save_literature_case_figures,
    save_neighbor_figures,
    save_report_figures,
)


def test_build_report_figures_returns_all_figures() -> None:
    figures = build_report_figures(
        positive_clones=_positive_clones(),
        positive_viral_species=_positive_viral_species(),
        baseline_leaderboard=_baseline_leaderboard(),
    )

    assert set(figures) == set(FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_report_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_report_figures(
        positive_clones=_positive_clones(),
        positive_viral_species=_positive_viral_species(),
        baseline_leaderboard=_baseline_leaderboard(),
    )

    paths = save_report_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(
        FIGURE_OUTPUTS.values()
    )
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_literature_case_figures_returns_all_figures() -> None:
    figures = build_literature_case_figures(_literature_pair_scores())

    assert set(figures) == set(LITERATURE_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_literature_case_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_literature_case_figures(_literature_pair_scores())

    paths = save_literature_case_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(LITERATURE_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(
        LITERATURE_FIGURE_OUTPUTS.values()
    )
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def test_build_neighbor_figures_returns_all_figures() -> None:
    figures = build_neighbor_figures(
        neighbor_clone_summary=_neighbor_clone_summary(),
        neighbor_viral_species_summary=_neighbor_viral_species_summary(),
    )

    assert set(figures) == set(NEIGHBOR_FIGURE_OUTPUTS)
    assert all(len(figure.axes) == 1 for figure in figures.values())
    assert all(figure.axes[0].patches for figure in figures.values())

    _close_figures(figures)


def test_save_neighbor_figures_writes_pngs(tmp_path: Path) -> None:
    figures = build_neighbor_figures(
        neighbor_clone_summary=_neighbor_clone_summary(),
        neighbor_viral_species_summary=_neighbor_viral_species_summary(),
    )

    paths = save_neighbor_figures(figures, tmp_path, dpi=72)

    assert set(paths) == set(NEIGHBOR_FIGURE_OUTPUTS)
    assert sorted(path.name for path in paths.values()) == sorted(
        NEIGHBOR_FIGURE_OUTPUTS.values()
    )
    assert all(path.stat().st_size > 1_000 for path in paths.values())

    _close_figures(figures)


def _close_figures(figures: dict[str, object]) -> None:
    for figure in figures.values():
        figure.clf()


def _positive_clones() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": ["ls:clone-a", "ls:clone-b"],
            "ls_epitope": ["RNF43-3", "TGFBR2-4"],
            "ls_hla": ["HLA-A*02:01", "HLA-B*07:02"],
            "positive_count": [2, 1],
            "positive_hla_match_count": [1, 0],
            "control_count": [100, 100],
        }
    )


def _positive_viral_species() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "viral_antigen_species": ["HBV", "YFV"],
            "positive_count": [2, 1],
            "unique_ls_clones": [2, 1],
            "unique_viral_peptides": [1, 1],
            "median_peptide_edit_similarity": [0.09, 0],
        }
    )


def _baseline_leaderboard() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "rank": [1, 2, 3],
            "score_name": [
                "score_cdr3b_edit_similarity",
                "score_cdr3_mean_similarity",
                "score_peptide_edit_similarity",
            ],
            "average_precision": [1.0, 0.44, 0.004],
            "roc_auc": [1.0, 0.96, 0.35],
            "precision_at_positives": [1, 0.5, 0],
            "positive_median": [1, 0.57, 0.09],
            "negative_median": [0.47, 0.34, 0.11],
        }
    )


def _literature_pair_scores() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "pair_id": [
                "magea3_ttn_a3a",
                "yfv_ns4b_melana_bovay_2018",
            ],
            "epitope_a": ["EVDPIGHLY", "LLWNGPMAV"],
            "hla_a": ["HLA-A*01:01", "HLA-A*02:01"],
            "epitope_b": ["ESDPIVAQY", "ELAGIGILTV"],
            "label": [1, 0],
            "peptide_edit_similarity": [0.56, 0.3],
        }
    )


def _neighbor_clone_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "ls_clone_id": ["ls:clone-a", "ls:clone-b", "ls:clone-c"],
            "ls_epitope": ["RNF43-3", "TGFBR2-4", "BMPR2"],
            "ls_hla": ["HLA-A*02:01", "HLA-B*07:02", "HLA-B*07:02"],
            "neighbor_count": [25, 25, 25],
            "closest_cdr3b_edit_distance": [1, 2, 3],
            "best_cdr3b_edit_similarity": [0.92, 0.86, 0.8],
            "best_peptide_edit_similarity": [0.5, 0.4, 0.3],
            "trbv_match_count": [1, 2, 0],
            "trbj_match_count": [10, 3, 5],
            "unique_viral_species": [3, 4, 2],
            "unique_viral_peptides": [5, 6, 3],
        }
    )


def _neighbor_viral_species_summary() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "viral_antigen_species": ["CMV", "EBV", "InfluenzaA"],
            "neighbor_count": [14, 8, 3],
            "unique_ls_clones": [4, 3, 1],
            "unique_viral_peptides": [3, 2, 1],
            "closest_cdr3b_edit_distance": [1, 2, 2],
            "median_cdr3b_edit_similarity": [0.8, 0.7, 0.6],
            "median_peptide_edit_similarity": [0.1, 0.2, 0.3],
        }
    )
