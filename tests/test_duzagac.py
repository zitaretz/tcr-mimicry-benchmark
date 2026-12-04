from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tcrmimicry.duzagac import (
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS,
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS,
    DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_COLUMNS,
    DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS,
    DUZAGAC_ANTIGEN_PAN_T_COLUMNS,
    DUZAGAC_ANTIGEN_PAN_T_STATUS_COLUMNS,
    DUZAGAC_BETA_GROUP_MATCH_COLUMNS,
    DUZAGAC_BETA_GROUP_SAMPLE_SUMMARY_COLUMNS,
    DUZAGAC_BETA_GROUP_STATUS_SUMMARY_COLUMNS,
    DUZAGAC_GEX_SAMPLE_BRIDGE_COLUMNS,
    DUZAGAC_PAIRED_TCR_COLUMNS,
    DUZAGAC_SAMPLE_COLUMNS,
    DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS,
    DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS,
    DUZAGAC_TCR_STATE_COLUMNS,
    DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS,
    DUZAGAC_TCR_STATE_SUMMARY_COLUMNS,
    build_duzagac_antigen_beta_group_driver_state_enrichment,
    build_duzagac_antigen_beta_group_driver_states,
    build_duzagac_antigen_beta_group_drivers,
    build_duzagac_antigen_pan_t_enrichment,
    build_duzagac_beta_group_matches,
    build_duzagac_gex_sample_bridge,
    build_duzagac_gex_state_readiness,
    build_duzagac_single_cell_sample_manifest,
    build_duzagac_tcr_clonotype_state_enrichment,
    build_duzagac_tcr_clonotype_states,
    build_duzagac_tcr_state_enrichment,
    build_duzagac_tcr_state_join,
    ftp_to_https,
    normalize_10x_vdj_contigs,
    resolve_duzagac_seurat_download,
    summarize_duzagac_antigen_beta_group_well_modes,
    summarize_duzagac_antigen_pan_t_by_status,
    summarize_duzagac_beta_group_matches_by_sample,
    summarize_duzagac_beta_group_matches_by_status,
    summarize_duzagac_paired_tcrs,
    summarize_duzagac_tcr_states,
)


def test_build_sample_manifest_links_sctcr_to_scrna_samples() -> None:
    manifest = build_duzagac_single_cell_sample_manifest(
        pd.DataFrame(
            [
                _sample("GSE313248", "GSM_RNA_1", "Patient P1 BMPR2 antigen-specific T cells"),
                _sample("GSE313246", "GSM_TCR_1", "scTCR_Patient P1 BMPR2 antigen-specific T cells"),
                _sample("GSE313248", "GSM_RNA_2", "Patient P1 pan-T cells"),
                _sample("GSE313246", "GSM_TCR_2", "scTCR_Patient P1 pan-T cells"),
            ]
        ),
        pd.DataFrame(
            [
                _file("GSM_TCR_1", "GSM_TCR_1_clonotypes.csv.gz"),
                _file("GSM_TCR_1", "GSM_TCR_1_filtered_contig_annotations.csv.gz"),
                _file("GSM_TCR_2", "GSM_TCR_2_clonotypes.csv.gz"),
                _file("GSM_TCR_2", "GSM_TCR_2_filtered_contig_annotations.csv.gz"),
            ]
        ),
    )

    assert list(manifest.columns) == list(DUZAGAC_SAMPLE_COLUMNS)
    assert manifest.loc[0, "sample_accession"] == "GSM_TCR_1"
    assert manifest.loc[0, "gex_sample_accession"] == "GSM_RNA_1"
    assert manifest.loc[0, "patient_id"] == "P1"
    assert manifest.loc[0, "ls_status"] == "Previvor"
    assert manifest.loc[0, "sort_type"] == "antigen_specific"
    assert manifest.loc[0, "epitope_id"] == "BMPR2"
    assert manifest.loc[1, "sort_type"] == "pan_t"


def test_normalize_10x_vdj_contigs_keeps_one_productive_pair_per_barcode() -> None:
    paired = normalize_10x_vdj_contigs(
        contigs=pd.DataFrame(
            [
                _contig("BC1", "TRA", "TRAV1", "TRAJ1", "caass", 4, "sample0_clonotype1"),
                _contig("BC1", "TRA", "TRAV2", "TRAJ2", "dropme", 1, "sample0_clonotype1"),
                _contig("BC1", "TRB", "TRBV1", "TRBJ1", "casst", 7, "sample0_clonotype1"),
                _contig("BC2", "TRB", "TRBV2", "TRBJ2", "cassb", 8, "sample0_clonotype2"),
                {
                    **_contig("BC3", "TRB", "TRBV3", "TRBJ3", "cassc", 9, "sample0_clonotype3"),
                    "productive": False,
                },
            ]
        ),
        clonotypes=pd.DataFrame(
            [
                {
                    "clonotype_id": "sample0_clonotype1",
                    "frequency": 2,
                    "proportion": 0.5,
                }
            ]
        ),
        sample={
            "sample_accession": "GSM_TCR_1",
            "gex_sample_accession": "GSM_RNA_1",
            "patient_id": "P1",
            "ls_status": "Previvor",
            "sort_type": "antigen_specific",
            "epitope_id": "BMPR2",
        },
    )

    assert list(paired.columns) == list(DUZAGAC_PAIRED_TCR_COLUMNS)
    assert len(paired) == 1
    assert paired.loc[0, "cell_id"] == "GSM_TCR_1:BC1"
    assert paired.loc[0, "cdr3a"] == "CAASS"
    assert paired.loc[0, "cdr3b"] == "CASST"
    assert paired.loc[0, "tra_umis"] == 4
    assert paired.loc[0, "trb_umis"] == 7
    assert paired.loc[0, "clonotype_frequency"] == 2


def test_summarize_duzagac_paired_tcrs_counts_top_clone_fraction() -> None:
    manifest = pd.DataFrame(
        [
            {
                "sample_accession": "GSM_TCR_1",
                "gex_sample_accession": "GSM_RNA_1",
                "patient_id": "P1",
                "ls_status": "Previvor",
                "sort_type": "antigen_specific",
                "epitope_id": "BMPR2",
                "sample_title": "scTCR_Patient P1 BMPR2 antigen-specific T cells",
                "clonotypes_file": "clonotypes.csv.gz",
                "contigs_file": "contigs.csv.gz",
            }
        ]
    )
    paired = pd.DataFrame(
        [
            _paired("cell1", "clone1", "CA", "CB1"),
            _paired("cell2", "clone1", "CA", "CB1"),
            _paired("cell3", "clone2", "CA", "CB2"),
        ]
    )

    summary = summarize_duzagac_paired_tcrs(manifest, paired)

    assert summary.loc[0, "paired_cell_count"] == 3
    assert summary.loc[0, "paired_clonotype_count"] == 2
    assert summary.loc[0, "paired_alpha_beta_count"] == 2
    assert summary.loc[0, "top_clonotype_cell_count"] == 2
    assert summary.loc[0, "top_clonotype_cell_fraction"] == 2 / 3


def test_build_duzagac_beta_group_matches_scores_recurrent_exact_keys() -> None:
    matches = build_duzagac_beta_group_matches(
        paired_tcrs=pd.DataFrame(
            [
                {
                    **_paired("cell1", "clone1", "CA", "CB1"),
                    "cdr3b": " CASST ",
                    "trbv": "TRBV1",
                    "trbj": "TRBJ1",
                    "epitope_id": "BMPR2",
                },
                {
                    **_paired("cell2", "clone2", "CA", "CB2"),
                    "cdr3b": "CASSX",
                    "trbv": "TRBV2",
                    "trbj": "TRBJ2",
                    "epitope_id": "BMPR2",
                },
            ]
        ),
        beta_groups=pd.DataFrame(
            [
                {
                    "beta_group_id": "group-a",
                    "epitope_id": "BMPR2",
                    "hla": "HLA-B*07:02",
                    "cdr3b": "CASST",
                    "trbv": "TRBV1",
                    "trbj": "TRBJ1",
                    "has_viral_neighbor": True,
                    "has_exact_viral_cdr3b_reuse": False,
                    "viral_neighbor_count": 2,
                    "exact_viral_cdr3b_reuse_count": 0,
                    "unique_viral_species": 1,
                    "best_viral_antigen_species": "CMV",
                    "best_viral_epitope": "TPRVTGGGAM",
                }
            ]
        ),
    )

    assert list(matches.columns) == list(DUZAGAC_BETA_GROUP_MATCH_COLUMNS)
    assert len(matches) == 1
    assert matches.loc[0, "cell_id"] == "cell1"
    assert matches.loc[0, "beta_group_id"] == "group-a"
    assert bool(matches.loc[0, "same_sort_epitope"]) is True
    assert matches.loc[0, "best_viral_antigen_species"] == "CMV"


def test_summarize_duzagac_beta_group_matches_counts_cells_and_groups() -> None:
    matches = pd.DataFrame(
        [
            {
                **_match("cell1", "clone1", "group-a"),
                "has_viral_neighbor": True,
                "has_exact_viral_cdr3b_reuse": False,
            },
            {
                **_match("cell2", "clone2", "group-b"),
                "has_viral_neighbor": False,
                "has_exact_viral_cdr3b_reuse": False,
            },
            {
                **_match("cell3", "clone3", "group-c"),
                "has_viral_neighbor": True,
                "has_exact_viral_cdr3b_reuse": True,
            },
        ]
    )

    sample_score = summarize_duzagac_beta_group_matches_by_sample(
        sample_summary=pd.DataFrame(
            [
                {
                    "sample_accession": "GSM_TCR_1",
                    "gex_sample_accession": "GSM_RNA_1",
                    "patient_id": "P1",
                    "ls_status": "Previvor",
                    "sort_type": "antigen_specific",
                    "epitope_id": "BMPR2",
                    "paired_cell_count": 4,
                    "paired_clonotype_count": 4,
                }
            ]
        ),
        matches=matches,
    )
    status_score = summarize_duzagac_beta_group_matches_by_status(sample_score)

    assert list(sample_score.columns) == list(DUZAGAC_BETA_GROUP_SAMPLE_SUMMARY_COLUMNS)
    assert sample_score.loc[0, "recurrent_match_cells"] == 3
    assert sample_score.loc[0, "viral_neighbor_match_cells"] == 2
    assert sample_score.loc[0, "exact_viral_reuse_match_cells"] == 1
    assert sample_score.loc[0, "viral_neighbor_beta_groups"] == 2
    assert sample_score.loc[0, "viral_neighbor_match_cell_fraction"] == 0.5

    assert list(status_score.columns) == list(DUZAGAC_BETA_GROUP_STATUS_SUMMARY_COLUMNS)
    assert status_score.loc[0, "viral_neighbor_positive_samples"] == 1
    assert status_score.loc[0, "viral_neighbor_match_cells"] == 2


def test_build_duzagac_antigen_pan_t_enrichment_uses_target_specific_pan_t_matches() -> None:
    enrichment = build_duzagac_antigen_pan_t_enrichment(
        sample_scores=pd.DataFrame(
            [
                _sample_score(
                    "GSM_ANTIGEN",
                    "P1",
                    "antigen_specific",
                    "BMPR2",
                    10,
                    paired_clonotype_count=5,
                ),
                _sample_score(
                    "GSM_PAN",
                    "P1",
                    "pan_t",
                    "",
                    100,
                    paired_clonotype_count=20,
                ),
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_ANTIGEN:BC1", "clone1", "group-a"),
                    "sample_accession": "GSM_ANTIGEN",
                    "beta_group_epitope_id": "BMPR2",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_ANTIGEN:BC2", "clone2", "group-b"),
                    "sample_accession": "GSM_ANTIGEN",
                    "beta_group_epitope_id": "RNF43-3",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_PAN:BC1", "clone3", "group-c"),
                    "sample_accession": "GSM_PAN",
                    "sort_type": "pan_t",
                    "sort_epitope_id": "",
                    "same_sort_epitope": False,
                    "beta_group_epitope_id": "BMPR2",
                    "has_viral_neighbor": True,
                    "has_exact_viral_cdr3b_reuse": True,
                },
            ]
        ),
    )

    assert list(enrichment.columns) == list(DUZAGAC_ANTIGEN_PAN_T_COLUMNS)
    assert len(enrichment) == 1
    assert enrichment.loc[0, "antigen_viral_neighbor_cells"] == 1
    assert enrichment.loc[0, "pan_t_viral_neighbor_cells"] == 1
    assert enrichment.loc[0, "pan_t_exact_viral_reuse_cells"] == 1
    assert not enrichment.loc[0, "antigen_clonotype_powered"]
    assert enrichment.loc[0, "pan_t_clonotype_powered"]
    assert not enrichment.loc[0, "clonotype_comparison_powered"]
    assert enrichment.loc[0, "antigen_viral_neighbor_clonotypes"] == 1
    assert enrichment.loc[0, "pan_t_viral_neighbor_clonotypes"] == 1
    assert enrichment.loc[0, "antigen_exact_viral_reuse_clonotypes"] == 0
    assert enrichment.loc[0, "pan_t_exact_viral_reuse_clonotypes"] == 1
    assert enrichment.loc[0, "pan_t_viral_neighbor_cell_fraction"] == 0.01
    assert enrichment.loc[0, "pan_t_viral_neighbor_clonotype_fraction"] == 0.05
    assert enrichment.loc[0, "viral_neighbor_cell_fraction_delta"] == pytest.approx(0.09)
    assert enrichment.loc[0, "viral_neighbor_clonotype_fraction_delta"] == pytest.approx(
        0.15
    )
    assert enrichment.loc[0, "viral_neighbor_cell_fraction_fold"] > 1
    assert enrichment.loc[0, "viral_neighbor_clonotype_fraction_fold"] > 1


def test_summarize_duzagac_antigen_pan_t_by_status_uses_powered_hits() -> None:
    summary = summarize_duzagac_antigen_pan_t_by_status(
        pd.DataFrame(
            [
                _antigen_pan_t_status_row(
                    "P1",
                    "Previvor",
                    powered=True,
                    hit_count=1,
                    clonotype_log2=2.0,
                    cell_log2=-1.0,
                ),
                _antigen_pan_t_status_row(
                    "P2",
                    "Previvor",
                    powered=True,
                    hit_count=1,
                    clonotype_log2=4.0,
                    cell_log2=1.0,
                ),
                _antigen_pan_t_status_row(
                    "P3",
                    "Previvor",
                    powered=False,
                    hit_count=1,
                    clonotype_log2=10.0,
                    cell_log2=10.0,
                ),
                _antigen_pan_t_status_row(
                    "S1",
                    "Survivor",
                    powered=True,
                    hit_count=0,
                    clonotype_log2=0.0,
                    cell_log2=0.0,
                ),
            ]
        )
    )

    assert list(summary.columns) == list(DUZAGAC_ANTIGEN_PAN_T_STATUS_COLUMNS)
    previvor = summary.loc[summary["ls_status"].eq("Previvor")].iloc[0]
    assert previvor["patient_count"] == 3
    assert previvor["powered_comparison_count"] == 2
    assert previvor["powered_hit_comparison_count"] == 2
    assert previvor["positive_powered_clonotype_comparisons"] == 2
    assert previvor["positive_powered_cell_comparisons"] == 1
    assert previvor["median_powered_log2_clonotype_odds_ratio"] == 3.0

    survivor = summary.loc[summary["ls_status"].eq("Survivor")].iloc[0]
    assert survivor["powered_hit_comparison_count"] == 0
    assert survivor["median_powered_log2_clonotype_odds_ratio"] == 0.0


def test_build_duzagac_antigen_beta_group_drivers_keeps_paired_alpha_detail() -> None:
    drivers = build_duzagac_antigen_beta_group_drivers(
        enrichment=pd.DataFrame(
            [
                {
                    "patient_id": "P1",
                    "ls_status": "Previvor",
                    "epitope_id": "BMPR2",
                    "antigen_sample_accession": "GSM_ANTIGEN",
                    "pan_t_sample_accession": "GSM_PAN",
                    "antigen_paired_cells": 10,
                    "pan_t_paired_cells": 100,
                }
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_ANTIGEN:BC1", "clone1", "group-a"),
                    "sample_accession": "GSM_ANTIGEN",
                    "cdr3a": "CA1",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_ANTIGEN:BC2", "clone1", "group-a"),
                    "sample_accession": "GSM_ANTIGEN",
                    "cdr3a": "CA1",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_ANTIGEN:BC3", "clone2", "group-a"),
                    "sample_accession": "GSM_ANTIGEN",
                    "cdr3a": "CA2",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_ANTIGEN:BC4", "clone3", "group-b"),
                    "sample_accession": "GSM_ANTIGEN",
                    "has_viral_neighbor": False,
                },
                {
                    **_match("GSM_PAN:BC1", "clone4", "group-a"),
                    "sample_accession": "GSM_PAN",
                    "sort_type": "pan_t",
                    "sort_epitope_id": "",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_PAN:BC2", "clone5", "group-c"),
                    "sample_accession": "GSM_PAN",
                    "sort_type": "pan_t",
                    "sort_epitope_id": "",
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_PAN:BC3", "clone6", "group-d"),
                    "sample_accession": "GSM_PAN",
                    "sort_type": "pan_t",
                    "sort_epitope_id": "",
                    "beta_group_epitope_id": "RNF43-3",
                    "has_viral_neighbor": True,
                },
            ]
        ),
    )

    assert list(drivers.columns) == list(DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_COLUMNS)
    assert list(drivers["beta_group_id"]) == ["group-a", "group-c"]

    group_a = drivers.loc[drivers["beta_group_id"].eq("group-a")].iloc[0]
    assert group_a["antigen_match_cells"] == 3
    assert group_a["pan_t_match_cells"] == 1
    assert group_a["antigen_match_clonotypes"] == 2
    assert group_a["antigen_unique_alpha_beta_count"] == 2
    assert group_a["antigen_dominant_alpha_beta_cells"] == 2
    assert group_a["antigen_dominant_alpha_beta_fraction"] == 2 / 3
    assert group_a["viral_neighbor_cell_fraction_delta"] == pytest.approx(0.29)
    assert group_a["log2_viral_neighbor_cell_odds_ratio"] > 0


def test_build_duzagac_antigen_beta_group_driver_states_summarizes_states() -> None:
    driver_states = build_duzagac_antigen_beta_group_driver_states(
        drivers=pd.DataFrame(
            [
                {
                    **_driver("group-a", antigen_match_cells=3),
                    "antigen_sample_accession": "GSM_TCR_1",
                }
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_TCR_1:BC1", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC2", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC3", "clone2", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC4", "clone3", "group-b"),
                    "has_viral_neighbor": True,
                },
            ]
        ),
        tcr_states=pd.DataFrame(
            [
                _state("GSM_TCR_1:BC1", "Tem"),
                _state("GSM_TCR_1:BC2", "Tem"),
                _state("GSM_TCR_1:BC3", "Tcm"),
                _state("GSM_TCR_1:BC4", "Tap"),
            ]
        ),
    )

    assert list(driver_states.columns) == list(
        DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_COLUMNS
    )
    assert len(driver_states) == 1
    assert driver_states.loc[0, "state_joined_cells"] == 3
    assert driver_states.loc[0, "state_joined_fraction"] == 1.0
    assert driver_states.loc[0, "unique_cell_states"] == 2
    assert driver_states.loc[0, "cell_state_counts"] == "Tem:2;Tcm:1"
    assert driver_states.loc[0, "dominant_cell_state"] == "Tem"
    assert driver_states.loc[0, "dominant_cell_state_fraction"] == 2 / 3


def test_build_duzagac_antigen_beta_group_driver_state_enrichment_uses_well_background() -> None:
    enrichment = build_duzagac_antigen_beta_group_driver_state_enrichment(
        drivers=pd.DataFrame(
            [
                {
                    **_driver("group-a", antigen_match_cells=3),
                    "antigen_sample_accession": "GSM_TCR_1",
                }
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_TCR_1:BC1", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC2", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC3", "clone2", "group-a"),
                    "has_viral_neighbor": True,
                },
            ]
        ),
        tcr_states=pd.DataFrame(
            [
                _state("GSM_TCR_1:BC1", "Tem"),
                _state("GSM_TCR_1:BC2", "Tem"),
                _state("GSM_TCR_1:BC3", "Tcm"),
                _state("GSM_TCR_1:BC4", "Tcm"),
                _state("GSM_TCR_1:BC5", "Tcm"),
            ]
        ),
    )

    assert list(enrichment.columns) == list(
        DUZAGAC_ANTIGEN_BETA_GROUP_DRIVER_STATE_ENRICHMENT_COLUMNS
    )
    assert len(enrichment) == 1
    assert enrichment.loc[0, "driver_state_joined_cells"] == 3
    assert enrichment.loc[0, "background_state_joined_cells"] == 2
    assert enrichment.loc[0, "dominant_cell_state"] == "Tem"
    assert enrichment.loc[0, "driver_dominant_state_cells"] == 2
    assert enrichment.loc[0, "background_dominant_state_cells"] == 0
    assert enrichment.loc[0, "driver_dominant_state_fraction"] == 2 / 3
    assert enrichment.loc[0, "dominant_state_log2_pseudocount_odds_ratio"] > 0


def test_summarize_duzagac_antigen_beta_group_well_modes_classifies_concentration() -> None:
    well_modes = summarize_duzagac_antigen_beta_group_well_modes(
        pd.DataFrame(
            [
                {
                    **_driver("group-a", antigen_match_cells=90),
                    "cdr3b": "CASSA",
                    "cell_state_counts": "Tem:60;Tcm:30",
                    "state_joined_cells": 90,
                    "dominant_cell_state": "Tem",
                    "dominant_cell_state_fraction": 60 / 90,
                },
                {
                    **_driver("group-b", antigen_match_cells=10),
                    "cdr3b": "CASSB",
                    "cell_state_counts": "Tcm:10",
                    "state_joined_cells": 10,
                    "dominant_cell_state": "Tcm",
                    "dominant_cell_state_fraction": 1.0,
                },
                {
                    **_driver("group-c", antigen_match_cells=40),
                    "patient_id": "P5",
                    "epitope_id": "RNF43-3",
                    "cdr3b": "CASSC",
                    "cell_state_counts": "Tex:30;Tem:10",
                    "state_joined_cells": 40,
                    "dominant_cell_state": "Tex",
                    "dominant_cell_state_fraction": 0.75,
                },
                {
                    **_driver("group-d", antigen_match_cells=35),
                    "patient_id": "P5",
                    "epitope_id": "RNF43-3",
                    "cdr3b": "CASSD",
                    "cell_state_counts": "Tem:35",
                    "state_joined_cells": 35,
                    "dominant_cell_state": "Tem",
                    "dominant_cell_state_fraction": 1.0,
                },
                {
                    **_driver("group-e", antigen_match_cells=25),
                    "patient_id": "P5",
                    "epitope_id": "RNF43-3",
                    "cdr3b": "CASSE",
                    "cell_state_counts": "Tefex:25",
                    "state_joined_cells": 25,
                    "dominant_cell_state": "Tefex",
                    "dominant_cell_state_fraction": 1.0,
                },
            ]
        )
    )

    assert list(well_modes.columns) == list(DUZAGAC_ANTIGEN_BETA_GROUP_WELL_MODE_COLUMNS)
    clone_dominated = well_modes.loc[well_modes["epitope_id"].eq("BMPR2")].iloc[0]
    assert clone_dominated["signal_mode"] == "clone_dominated"
    assert clone_dominated["viral_like_beta_groups"] == 2
    assert clone_dominated["viral_like_antigen_cells"] == 100
    assert clone_dominated["dominant_cdr3b"] == "CASSA"
    assert clone_dominated["dominant_beta_group_cell_fraction"] == 0.9
    assert clone_dominated["cell_state_counts"] == "Tem:60;Tcm:40"

    distributed = well_modes.loc[well_modes["epitope_id"].eq("RNF43-3")].iloc[0]
    assert distributed["signal_mode"] == "distributed"
    assert distributed["viral_like_beta_groups"] == 3
    assert distributed["unique_dominant_cell_states"] == 3
    assert distributed["dominant_beta_group_cell_fraction"] == 0.4
    assert distributed["beta_group_effective_count"] > 2


def test_build_duzagac_gex_state_readiness_links_vdj_to_seurat_object(
    tmp_path: Path,
) -> None:
    rds_path = tmp_path / "GSE313248_seurat_object.RDS"
    rds_path.write_text("toy")

    readiness = build_duzagac_gex_state_readiness(
        sample_summary=pd.DataFrame(
            [
                {
                    "sample_accession": "GSM_TCR_1",
                    "gex_sample_accession": "GSM_RNA_1",
                    "patient_id": "P1",
                    "ls_status": "Previvor",
                    "sort_type": "antigen_specific",
                    "epitope_id": "BMPR2",
                    "paired_cell_count": 42,
                }
            ]
        ),
        geo_samples=pd.DataFrame(
            [
                {
                    "series_accession": "GSE313248",
                    "sample_accession": "GSM_RNA_1",
                    "supplementary_file_count": 0,
                }
            ]
        ),
        supplementary_files=pd.DataFrame(
            [
                {
                    "series_accession": "GSE313248",
                    "record_type": "series",
                    "url": "ftp://example/GSE313248_seurat_object.RDS",
                    "filename": "GSE313248_seurat_object.RDS",
                }
            ]
        ),
        raw_dir=tmp_path,
    )

    assert readiness.loc[0, "paired_cell_count"] == 42
    assert readiness.loc[0, "gex_sample_in_geo"]
    assert readiness.loc[0, "seurat_object_cached"]
    assert readiness.loc[0, "ready_for_state_scoring"]
    assert (
        readiness.loc[0, "next_action"]
        == "Extract Seurat metadata and score T cell states"
    )


def test_duzagac_seurat_download_resolves_one_https_url(tmp_path: Path) -> None:
    url, out = resolve_duzagac_seurat_download(
        pd.DataFrame(
            [
                {
                    "seurat_object_url": (
                        "ftp://ftp.ncbi.nlm.nih.gov/geo/"
                        "GSE313248_seurat_object.RDS"
                    ),
                    "seurat_object_local_path": (
                        "data/raw/geo/supplementary/GSE313248_seurat_object.RDS"
                    ),
                }
            ]
        )
    )

    assert url == "https://ftp.ncbi.nlm.nih.gov/geo/GSE313248_seurat_object.RDS"
    assert out == Path("data/raw/geo/supplementary/GSE313248_seurat_object.RDS")


def test_ftp_to_https_leaves_other_urls_unchanged() -> None:
    assert ftp_to_https("https://example.test/file.rds") == "https://example.test/file.rds"


def test_build_duzagac_gex_sample_bridge_resolves_ambiguous_labels_by_barcode() -> None:
    bridge = build_duzagac_gex_sample_bridge(
        paired_tcrs=pd.DataFrame(
            [
                {
                    **_paired("GSM_TCR_1:BC1", "clone1", "CA", "CB1"),
                    "barcode": "BC1",
                    "sample_accession": "GSM_TCR_1",
                    "gex_sample_accession": "GSM_RNA_1",
                },
                {
                    **_paired("GSM_TCR_2:BC2", "clone2", "CA", "CB2"),
                    "barcode": "BC2",
                    "sample_accession": "GSM_TCR_2",
                    "gex_sample_accession": "GSM_RNA_2",
                },
            ]
        ),
        gex_cell_metadata=pd.DataFrame(
            [
                _gex_cell("SC1_1_BC2", "BMPR2", "SPECIFIC", "Previvor", "Tcm"),
                _gex_cell("SC1_2_BC1", "BMPR2", "SPECIFIC", "Previvor", "Tem"),
            ]
        ),
    )

    assert list(bridge.columns) == list(DUZAGAC_GEX_SAMPLE_BRIDGE_COLUMNS)
    assert bridge.loc[0, "gex_object_sample"] == "SC1_2"
    assert bridge.loc[0, "barcode_overlap"] == 1
    assert bridge.loc[1, "gex_object_sample"] == "SC1_1"
    assert bridge.loc[1, "candidate_gex_object_sample_count"] == 2


def test_build_duzagac_tcr_state_join_attaches_seurat_state_by_sample_barcode() -> None:
    states = build_duzagac_tcr_state_join(
        paired_tcrs=pd.DataFrame(
            [
                {
                    **_paired("GSM_TCR_1:BC1", "clone1", "CA", "CB1"),
                    "barcode": "BC1",
                }
            ]
        ),
        gex_cell_metadata=pd.DataFrame(
            [_gex_cell("SC1_1_BC1", "BMPR2", "SPECIFIC", "Previvor", "Tcm")]
        ),
    )

    assert list(states.columns) == list(DUZAGAC_TCR_STATE_COLUMNS)
    assert len(states) == 1
    assert states.loc[0, "gex_object_sample"] == "SC1_1"
    assert states.loc[0, "seurat_cell_id"] == "SC1_1_BC1"
    assert states.loc[0, "cell_state"] == "Tcm"
    assert states.loc[0, "state_joined"]


def test_summarize_duzagac_tcr_states_counts_viral_neighbors_by_state() -> None:
    summary = summarize_duzagac_tcr_states(
        tcr_states=pd.DataFrame(
            [
                {
                    **_state("GSM_TCR_1:BC1", "Tcm"),
                    "sample_clonotype_id": "clone1",
                },
                {
                    **_state("GSM_TCR_1:BC2", "Tem"),
                    "sample_clonotype_id": "clone2",
                },
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_TCR_1:BC1", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC2", "clone2", "group-b"),
                    "has_viral_neighbor": False,
                },
            ]
        ),
    )

    assert list(summary.columns) == list(DUZAGAC_TCR_STATE_SUMMARY_COLUMNS)
    tcm = summary.loc[summary["cell_state"].eq("Tcm")].iloc[0]
    assert tcm["state_joined_cell_count"] == 1
    assert tcm["recurrent_match_cells"] == 1
    assert tcm["viral_neighbor_match_cells"] == 1
    assert tcm["state_cell_fraction"] == 0.5


def test_build_duzagac_tcr_state_enrichment_compares_viral_to_other_recurrent() -> None:
    enrichment = build_duzagac_tcr_state_enrichment(
        tcr_states=pd.DataFrame(
            [
                _state("GSM_TCR_1:BC1", "Tem"),
                _state("GSM_TCR_1:BC2", "Tem"),
                _state("GSM_TCR_1:BC3", "Tcm"),
                _state("GSM_TCR_1:BC4", "Tcm"),
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_TCR_1:BC1", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC2", "clone2", "group-b"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC3", "clone3", "group-c"),
                    "has_viral_neighbor": False,
                },
                {
                    **_match("GSM_TCR_1:BC4", "clone4", "group-d"),
                    "has_viral_neighbor": False,
                },
            ]
        ),
    )

    assert list(enrichment.columns) == list(DUZAGAC_TCR_STATE_ENRICHMENT_COLUMNS)
    tem = enrichment.loc[enrichment["cell_state"].eq("Tem")].iloc[0]
    assert tem["viral_neighbor_state_cells"] == 2
    assert tem["other_recurrent_state_cells"] == 0
    assert tem["viral_neighbor_state_fraction"] == 1.0
    assert tem["pseudocount_odds_ratio"] > 1


def test_build_duzagac_tcr_clonotype_states_collapses_expanded_clones() -> None:
    clonotypes = build_duzagac_tcr_clonotype_states(
        tcr_states=pd.DataFrame(
            [
                _state_clone("GSM_TCR_1:BC1", "Tem", "clone1"),
                _state_clone("GSM_TCR_1:BC2", "Tem", "clone1"),
                _state_clone("GSM_TCR_1:BC3", "Tcm", "clone2"),
            ]
        ),
        matches=pd.DataFrame(
            [
                {
                    **_match("GSM_TCR_1:BC1", "clone1", "group-a"),
                    "has_viral_neighbor": True,
                },
                {
                    **_match("GSM_TCR_1:BC3", "clone2", "group-b"),
                    "has_viral_neighbor": False,
                },
            ]
        ),
    )

    assert list(clonotypes.columns) == list(DUZAGAC_TCR_CLONOTYPE_STATE_COLUMNS)
    assert len(clonotypes) == 2
    clone1 = clonotypes.loc[clonotypes["sample_clonotype_id"].eq("clone1")].iloc[0]
    assert clone1["paired_cell_count"] == 2
    assert clone1["viral_neighbor_match_cells"] == 1
    assert clone1["has_viral_neighbor"]
    assert clone1["dominant_cell_state"] == "Tem"
    assert clone1["dominant_cell_state_count"] == 2


def test_build_duzagac_tcr_clonotype_state_enrichment_uses_clonotypes() -> None:
    enrichment = build_duzagac_tcr_clonotype_state_enrichment(
        pd.DataFrame(
            [
                _clonotype_state("clone1", "Tem", True),
                _clonotype_state("clone2", "Tem", True),
                _clonotype_state("clone3", "Tcm", False),
                _clonotype_state("clone4", "Tcm", False),
            ]
        )
    )

    assert list(enrichment.columns) == list(
        DUZAGAC_TCR_CLONOTYPE_STATE_ENRICHMENT_COLUMNS
    )
    tem = enrichment.loc[enrichment["dominant_cell_state"].eq("Tem")].iloc[0]
    assert tem["viral_neighbor_state_clonotypes"] == 2
    assert tem["other_recurrent_state_clonotypes"] == 0
    assert tem["viral_neighbor_state_fraction"] == 1.0
    assert tem["pseudocount_odds_ratio"] > 1


def _sample(series_accession: str, sample_accession: str, title: str) -> dict[str, str]:
    return {
        "series_accession": series_accession,
        "sample_accession": sample_accession,
        "title": title,
    }


def _file(sample_accession: str, filename: str) -> dict[str, str]:
    return {
        "series_accession": "GSE313246",
        "sample_accession": sample_accession,
        "filename": filename,
    }


def _contig(
    barcode: str,
    chain: str,
    v_gene: str,
    j_gene: str,
    cdr3: str,
    umis: int,
    raw_clonotype_id: str,
) -> dict[str, object]:
    return {
        "barcode": barcode,
        "chain": chain,
        "v_gene": v_gene,
        "j_gene": j_gene,
        "cdr3": cdr3,
        "umis": umis,
        "reads": umis * 10,
        "length": 100,
        "contig_id": f"{barcode}_{chain}",
        "is_cell": True,
        "productive": True,
        "full_length": True,
        "high_confidence": True,
        "raw_clonotype_id": raw_clonotype_id,
    }


def _paired(
    cell_id: str,
    raw_clonotype_id: str,
    cdr3a: str,
    cdr3b: str,
) -> dict[str, object]:
    return {
        "cell_id": cell_id,
        "sample_accession": "GSM_TCR_1",
        "gex_sample_accession": "GSM_RNA_1",
        "patient_id": "P1",
        "ls_status": "Previvor",
        "sort_type": "antigen_specific",
        "epitope_id": "BMPR2",
        "barcode": cell_id,
        "sample_clonotype_id": f"GSM_TCR_1:{raw_clonotype_id}",
        "raw_clonotype_id": raw_clonotype_id,
        "clonotype_frequency": 1,
        "clonotype_proportion": 0.1,
        "trav": "TRAV1",
        "traj": "TRAJ1",
        "cdr3a": cdr3a,
        "trbv": "TRBV1",
        "trbj": "TRBJ1",
        "cdr3b": cdr3b,
        "tra_umis": 1,
        "trb_umis": 1,
        "tra_reads": 1,
        "trb_reads": 1,
    }


def _match(cell_id: str, clonotype_id: str, beta_group_id: str) -> dict[str, object]:
    return {
        **_paired(cell_id, clonotype_id, "CA", "CB"),
        "sort_epitope_id": "BMPR2",
        "beta_group_id": beta_group_id,
        "beta_group_epitope_id": "BMPR2",
        "beta_group_hla": "HLA-B*07:02",
        "same_sort_epitope": True,
        "viral_neighbor_count": 1,
        "exact_viral_cdr3b_reuse_count": 0,
        "unique_viral_species": 1,
        "best_viral_antigen_species": "CMV",
        "best_viral_epitope": "TPRVTGGGAM",
    }


def _sample_score(
    sample_accession: str,
    patient_id: str,
    sort_type: str,
    epitope_id: str,
    paired_cell_count: int,
    paired_clonotype_count: int | None = None,
) -> dict[str, object]:
    return {
        "sample_accession": sample_accession,
        "gex_sample_accession": sample_accession.replace("TCR", "RNA"),
        "patient_id": patient_id,
        "ls_status": "Previvor",
        "sort_type": sort_type,
        "epitope_id": epitope_id,
        "paired_cell_count": paired_cell_count,
        "paired_clonotype_count": paired_clonotype_count or paired_cell_count,
    }


def _antigen_pan_t_status_row(
    patient_id: str,
    ls_status: str,
    powered: bool,
    hit_count: int,
    clonotype_log2: float,
    cell_log2: float,
) -> dict[str, object]:
    return {
        "patient_id": patient_id,
        "ls_status": ls_status,
        "clonotype_comparison_powered": powered,
        "antigen_viral_neighbor_cells": hit_count,
        "pan_t_viral_neighbor_cells": 0,
        "antigen_viral_neighbor_clonotypes": hit_count,
        "pan_t_viral_neighbor_clonotypes": 0,
        "log2_viral_neighbor_clonotype_odds_ratio": clonotype_log2,
        "log2_viral_neighbor_cell_odds_ratio": cell_log2,
    }


def _driver(beta_group_id: str, antigen_match_cells: int) -> dict[str, object]:
    return {
        "patient_id": "P1",
        "ls_status": "Previvor",
        "epitope_id": "BMPR2",
        "antigen_sample_accession": "GSM_ANTIGEN",
        "pan_t_sample_accession": "GSM_PAN",
        "beta_group_id": beta_group_id,
        "beta_group_hla": "HLA-B*07:02",
        "cdr3b": "CB",
        "trbv": "TRBV1",
        "trbj": "TRBJ1",
        "best_viral_antigen_species": "CMV",
        "best_viral_epitope": "TPRVTGGGAM",
        "viral_neighbor_count": 1,
        "exact_viral_cdr3b_reuse_count": 0,
        "antigen_match_cells": antigen_match_cells,
        "pan_t_match_cells": 0,
        "antigen_match_clonotypes": 1,
        "pan_t_match_clonotypes": 0,
        "antigen_unique_alpha_beta_count": 1,
        "pan_t_unique_alpha_beta_count": 0,
        "antigen_dominant_alpha_beta_cells": antigen_match_cells,
        "antigen_dominant_alpha_beta_fraction": 1.0,
        "antigen_cell_fraction": 0.1,
        "pan_t_cell_fraction": 0.0,
        "viral_neighbor_cell_fraction_delta": 0.1,
        "viral_neighbor_cell_fraction_fold": 1.0,
        "viral_neighbor_cell_odds_ratio": 1.0,
        "log2_viral_neighbor_cell_odds_ratio": 0.0,
    }


def _gex_cell(
    seurat_cell_id: str,
    antigen_type: str,
    sort_type: str,
    status: str,
    cluster_name: str,
) -> dict[str, object]:
    return {
        "seurat_cell_id": seurat_cell_id,
        "Type": antigen_type,
        "Type_2": sort_type,
        "Status": status,
        "seurat_clusters": "1",
        "Cluster_Short_Name": cluster_name,
        "with_TCRseq": True,
    }


def _state(cell_id: str, cell_state: str) -> dict[str, object]:
    return {
        **_paired(cell_id, "clone1", "CA", "CB"),
        "gex_object_sample": "SC1_1",
        "seurat_cell_id": cell_id.replace("GSM_TCR_1:", "SC1_1_"),
        "seurat_cluster": "1",
        "cell_state": cell_state,
        "with_tcrseq": True,
        "state_joined": True,
    }


def _state_clone(
    cell_id: str,
    cell_state: str,
    sample_clonotype_id: str,
) -> dict[str, object]:
    return {
        **_state(cell_id, cell_state),
        "sample_clonotype_id": sample_clonotype_id,
        "raw_clonotype_id": sample_clonotype_id,
    }


def _clonotype_state(
    sample_clonotype_id: str,
    dominant_cell_state: str,
    has_viral_neighbor: bool,
) -> dict[str, object]:
    return {
        "sample_accession": "GSM_TCR_1",
        "gex_sample_accession": "GSM_RNA_1",
        "patient_id": "P1",
        "ls_status": "Previvor",
        "sort_type": "antigen_specific",
        "epitope_id": "BMPR2",
        "sample_clonotype_id": sample_clonotype_id,
        "raw_clonotype_id": sample_clonotype_id,
        "paired_cell_count": 1,
        "state_joined_cell_count": 1,
        "recurrent_match_cells": 1,
        "viral_neighbor_match_cells": int(has_viral_neighbor),
        "exact_viral_reuse_match_cells": 0,
        "has_recurrent_match": True,
        "has_viral_neighbor": has_viral_neighbor,
        "has_exact_viral_cdr3b_reuse": False,
        "cell_states": dominant_cell_state,
        "dominant_cell_state": dominant_cell_state,
        "dominant_cell_state_count": 1,
        "dominant_cell_state_fraction": 1.0,
    }
