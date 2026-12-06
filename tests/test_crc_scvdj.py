import pandas as pd

from tcrmimicry.crc_scvdj import (
    CRC_SCTCR_COLUMNS,
    CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS,
    CRC_SCTCR_LS_VIRAL_SUMMARY_COLUMNS,
    CRC_SCTCR_SAMPLE_COLUMNS,
    build_crc_sctcr_ls_viral_overlap,
    build_crc_sctcr_ls_viral_summary,
    build_crc_sctcr_sample_summary,
    normalize_gse164522_vdj,
)


def test_normalize_gse164522_vdj_keeps_productive_paired_cells() -> None:
    cells = normalize_gse164522_vdj(
        pd.DataFrame(
            {
                "productive_a": [True, True, False],
                "productive_b": [True, False, True],
                "chain_a": ["TRA", "TRA", "TRA"],
                "chain_b": ["TRB", "TRB", "TRB"],
                "Patient_a": ["P08", "P08", "P09"],
                "TISSUE_a": ["PT", "PT", "PBMC"],
                "TISSUE": ["primary tumor", "primary tumor", "PBMC"],
                "cdr3_a": [" caa ", "CAFAIL", "CAFAIL2"],
                "v_gene_a": ["TRAV1-1", "TRAV2", "TRAV3"],
                "j_gene_a": ["TRAJ1", "TRAJ2", "TRAJ3"],
                "cdr3_b": [" cass ", "CBFAIL", "CBFAIL2"],
                "v_gene_b": ["TRBV05-05", "TRBV6", "TRBV7"],
                "j_gene_b": ["TRBJ02-07", "TRBJ1", "TRBJ2"],
                "clone_state": ["NoClonal", "", ""],
            }
        )
    )

    assert list(cells.columns) == list(CRC_SCTCR_COLUMNS)
    assert cells.to_dict("records") == [
        {
            "sample_id": "P08_PT",
            "patient_id": "P08",
            "tissue_code": "PT",
            "tissue": "primary tumor",
            "cdr3a": "CAA",
            "trav": "TRAV1-1",
            "traj": "TRAJ1",
            "cdr3b": "CASS",
            "trbv": "TRBV5-5",
            "trbj": "TRBJ2-7",
            "clone_state": "NoClonal",
            "cell_count": 1,
        }
    ]


def test_build_crc_sctcr_sample_summary_counts_cells_by_patient_tissue() -> None:
    summary = build_crc_sctcr_sample_summary(
        pd.DataFrame(
            {
                "sample_id": ["P08_PT", "P08_PT", "P08_PBMC"],
                "patient_id": ["P08", "P08", "P08"],
                "tissue_code": ["PT", "PT", "PBMC"],
                "tissue": ["primary tumor", "primary tumor", "PBMC"],
                "cdr3a": ["CA1", "CA2", "CA3"],
                "trav": ["TRAV1", "TRAV2", "TRAV3"],
                "traj": ["TRAJ1", "TRAJ2", "TRAJ3"],
                "cdr3b": ["CB1", "CB2", "CB3"],
                "trbv": ["TRBV1", "TRBV2", "TRBV3"],
                "trbj": ["TRBJ1", "TRBJ2", "TRBJ3"],
                "clone_state": ["", "", ""],
                "cell_count": [2, 3, 5],
            }
        )
    )

    assert list(summary.columns) == list(CRC_SCTCR_SAMPLE_COLUMNS)
    assert summary["cell_count"].sum() == 10
    assert summary.loc[summary["sample_id"].eq("P08_PT"), "cell_count"].iloc[0] == 5


def test_crc_sctcr_overlap_and_summary_match_exact_beta_keys() -> None:
    overlap = build_crc_sctcr_ls_viral_overlap(
        cells=_cells(),
        beta_groups=_beta_groups(),
    )
    summary = build_crc_sctcr_ls_viral_summary(_beta_groups(), overlap)

    assert list(overlap.columns) == list(CRC_SCTCR_LS_VIRAL_OVERLAP_COLUMNS)
    assert overlap["sample_id"].tolist() == ["P08_PT"]
    assert overlap["cell_count"].tolist() == [2]

    assert list(summary.columns) == list(CRC_SCTCR_LS_VIRAL_SUMMARY_COLUMNS)
    assert summary["beta_group_id"].tolist() == ["group-a", "group-b"]

    hit = summary.loc[summary["beta_group_id"].eq("group-a")].iloc[0]
    assert hit["crc_gse164522_cell_count"] == 2
    assert hit["crc_gse164522_sample_count"] == 1
    assert hit["crc_gse164522_patient_count"] == 1
    assert hit["crc_gse164522_tissue_count"] == 1
    assert hit["crc_gse164522_tissues"] == "primary tumor"

    miss = summary.loc[summary["beta_group_id"].eq("group-b")].iloc[0]
    assert miss["crc_gse164522_cell_count"] == 0
    assert miss["crc_gse164522_sample_ids"] == ""


def _cells() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample_id": ["P08_PT", "P08_PBMC"],
            "patient_id": ["P08", "P08"],
            "tissue_code": ["PT", "PBMC"],
            "tissue": ["primary tumor", "PBMC"],
            "cdr3a": ["CAA", "CAB"],
            "trav": ["TRAV1", "TRAV2"],
            "traj": ["TRAJ1", "TRAJ2"],
            "cdr3b": ["CASSA", "CASSA"],
            "trbv": ["TCRBV05-05", "TRBV6"],
            "trbj": ["TCRBJ01-06", "TRBJ1-6"],
            "clone_state": ["NoClonal", "NoClonal"],
            "cell_count": [2, 1],
        }
    )


def _beta_groups() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "beta_group_id": ["group-a", "group-b"],
            "epitope_id": ["RNF43-3", "MSH3"],
            "hla": ["HLA-A*02:01", "HLA-A*02:01"],
            "cdr3b": ["CASSA", "CASSB"],
            "trbv": ["TRBV5-5", "TRBV7-2"],
            "trbj": ["TRBJ1-6", "TRBJ2-7"],
            "has_viral_neighbor": [True, False],
            "has_exact_viral_cdr3b_reuse": [True, False],
            "best_viral_antigen_species": ["YFV", ""],
            "best_viral_epitope": ["LLWNGPMAV", ""],
        }
    )
