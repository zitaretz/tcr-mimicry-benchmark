from __future__ import annotations

import pandas as pd

from tcrmimicry.duzagac import (
    DUZAGAC_PAIRED_TCR_COLUMNS,
    DUZAGAC_SAMPLE_COLUMNS,
    build_duzagac_single_cell_sample_manifest,
    normalize_10x_vdj_contigs,
    summarize_duzagac_paired_tcrs,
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
