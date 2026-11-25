import pandas as pd

from tcrmimicry.matches import (
    LS_VIRAL_EXACT_MATCH_COLUMNS,
    build_ls_viral_exact_matches,
)


def test_build_ls_viral_exact_matches_finds_beta_overlaps() -> None:
    matches = build_ls_viral_exact_matches(_ls_manifest(), _viral_tcrs())

    assert list(matches.columns) == list(LS_VIRAL_EXACT_MATCH_COLUMNS)
    assert matches["ls_clone_id"].tolist() == ["ls:clone-1", "ls:clone-1"]
    assert matches["viral_antigen_species"].tolist() == ["CMV", "EBV"]
    assert matches["viral_epitope"].tolist() == ["NLVPMVATV", "GLCTLVAML"]


def test_build_ls_viral_exact_matches_adds_secondary_exact_match_flags() -> None:
    matches = build_ls_viral_exact_matches(_ls_manifest(), _viral_tcrs())

    paired = matches.loc[matches["viral_antigen_species"].eq("CMV")].iloc[0]
    beta_only = matches.loc[matches["viral_antigen_species"].eq("EBV")].iloc[0]

    assert paired["sequence_match_level"] == "paired_cdr3"
    assert bool(paired["hla_match"]) is True
    assert bool(paired["cdr3a_match"]) is True
    assert bool(paired["trbv_match"]) is True
    assert bool(paired["trbj_match"]) is True

    assert beta_only["sequence_match_level"] == "cdr3b"
    assert bool(beta_only["hla_match"]) is False
    assert bool(beta_only["cdr3a_match"]) is False


def test_build_ls_viral_exact_matches_returns_empty_schema_without_hits() -> None:
    viral = _viral_tcrs()
    viral["cdr3b"] = "CASSEMPTY"

    matches = build_ls_viral_exact_matches(_ls_manifest(), viral)

    assert matches.empty
    assert list(matches.columns) == list(LS_VIRAL_EXACT_MATCH_COLUMNS)


def _ls_manifest() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "clone_id": "ls:clone-1",
                "cdr3a": "caasssntgklif",
                "trav": "TRAV12-2",
                "traj": "TRAJ42",
                "cdr3b": "cassirssyeqyf",
                "trbv": "TRBV7-2",
                "trbj": "TRBJ2-7",
                "epitope": "RNF43-3",
                "epitope_source": "RNF43",
                "hla": "HLA-A*02:01",
                "assay": "Jurkat reporter",
                "donor_id": "",
                "cohort": "Lynch syndrome",
                "tissue": "peripheral blood",
                "phenotype_label": "medium",
                "evidence_strength": "functional_validation",
                "reference": "Duzagac et al. 2026 Table S7",
            },
            {
                "clone_id": "ls:clone-2",
                "cdr3a": "CAVMISMATCH",
                "trav": "TRAV1-2",
                "traj": "TRAJ33",
                "cdr3b": "CASSNOHIT",
                "trbv": "TRBV6-5",
                "trbj": "TRBJ2-1",
                "epitope": "TGFBR2-4",
                "epitope_source": "TGFBR2",
                "hla": "HLA-B*07:02",
                "assay": "Jurkat reporter",
                "donor_id": "",
                "cohort": "Lynch syndrome",
                "tissue": "peripheral blood",
                "phenotype_label": "medium",
                "evidence_strength": "functional_validation",
                "reference": "Duzagac et al. 2026 Table S7",
            },
        ]
    )


def _viral_tcrs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:2",
                "complex_id": "2",
                "cdr3a": "CAVDIFFERENT",
                "trav": "TRAV1-1",
                "traj": "TRAJ1",
                "cdr3b": "CASSIRSSYEQYF",
                "trbv": "TRBV19",
                "trbj": "TRBJ1-1",
                "epitope": "GLCTLVAML",
                "epitope_source": "BMLF1",
                "antigen_species": "EBV",
                "hla": "HLA-B*08:01",
                "mhc_a": "HLA-B*08:01",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:2",
            },
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:1",
                "complex_id": "1",
                "cdr3a": "CAASSSNTGKLIF",
                "trav": "TRAV12-2",
                "traj": "TRAJ42",
                "cdr3b": "CASSIRSSYEQYF",
                "trbv": "TRBV7-2",
                "trbj": "TRBJ2-7",
                "epitope": "NLVPMVATV",
                "epitope_source": "pp65",
                "antigen_species": "CMV",
                "hla": "HLA-A*02:01",
                "mhc_a": "HLA-A*02:01",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 3,
                "reference": "PMID:1",
            },
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:3",
                "complex_id": "3",
                "cdr3a": "",
                "trav": "",
                "traj": "",
                "cdr3b": "CASSEMPTY",
                "trbv": "TRBV7-2",
                "trbj": "TRBJ2-7",
                "epitope": "GILGFVFTL",
                "epitope_source": "M1",
                "antigen_species": "InfluenzaA",
                "hla": "HLA-A*02:01",
                "mhc_a": "HLA-A*02:01",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:3",
            },
        ]
    )
