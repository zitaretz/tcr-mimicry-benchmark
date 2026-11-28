import pandas as pd

from tcrmimicry.matches import (
    LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS,
    LS_VIRAL_BENCHMARK_COLUMNS,
    LS_VIRAL_EXACT_MATCH_COLUMNS,
    LS_VIRAL_NEGATIVE_CONTROL_COLUMNS,
    LS_VIRAL_NEIGHBOR_COLUMNS,
    LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS,
    build_ls_recurrent_viral_neighbors,
    build_ls_viral_benchmark,
    build_ls_viral_exact_matches,
    build_ls_viral_negative_controls,
    build_ls_viral_neighbors,
    build_ls_viral_peptide_similarity,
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


def test_build_ls_viral_peptide_similarity_scores_exact_reuse_events() -> None:
    similarities = build_ls_viral_peptide_similarity(
        _peptide_exact_matches(),
        _ls_epitopes(),
    )

    same_length = similarities.iloc[0]
    longer_viral = similarities.iloc[1]

    assert list(similarities.columns) == list(LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS)
    assert same_length["ls_peptide"] == "TQLARFFPI"
    assert same_length["viral_peptide"] == "TQLVRFFPI"
    assert bool(same_length["peptide_same_length"]) is True
    assert same_length["peptide_length_delta"] == 0
    assert same_length["peptide_identity"] == 8 / 9
    assert same_length["peptide_edit_distance"] == 1
    assert same_length["peptide_edit_similarity"] == 8 / 9

    assert bool(longer_viral["peptide_same_length"]) is False
    assert longer_viral["peptide_length_delta"] == 1
    assert pd.isna(longer_viral["peptide_identity"])
    assert longer_viral["peptide_edit_similarity"] == 0.9


def test_build_ls_viral_peptide_similarity_requires_ls_peptides() -> None:
    epitopes = _ls_epitopes()
    epitopes["epitope_id"] = "OTHER"

    try:
        build_ls_viral_peptide_similarity(_peptide_exact_matches(), epitopes)
    except ValueError as error:
        assert "RNF43-3" in str(error)
    else:
        raise AssertionError("Expected a missing peptide error")


def test_build_ls_viral_negative_controls_samples_hla_matched_nonmatches() -> None:
    controls = build_ls_viral_negative_controls(
        _ls_manifest(),
        _viral_tcrs(),
        _ls_epitopes(),
        controls_per_clone=2,
        random_state=1,
    )

    assert list(controls.columns) == list(LS_VIRAL_NEGATIVE_CONTROL_COLUMNS)
    assert controls.groupby("ls_clone_id").size().to_dict() == {
        "ls:clone-1": 2,
        "ls:clone-2": 2,
    }
    assert controls["hla_match"].tolist() == [True, True, True, True]
    assert controls["cdr3b_match"].tolist() == [False, False, False, False]
    assert set(controls["ls_hla"] == controls["viral_hla"]) == {True}
    assert not set(controls["ls_cdr3b"]) & set(controls["viral_cdr3b"])


def test_build_ls_viral_negative_controls_is_deterministic() -> None:
    first = build_ls_viral_negative_controls(
        _ls_manifest(),
        _viral_tcrs(),
        _ls_epitopes(),
        controls_per_clone=2,
        random_state=1,
    )
    second = build_ls_viral_negative_controls(
        _ls_manifest(),
        _viral_tcrs(),
        _ls_epitopes(),
        controls_per_clone=2,
        random_state=1,
    )

    pd.testing.assert_frame_equal(first, second)


def test_build_ls_viral_negative_controls_returns_empty_schema_without_candidates() -> None:
    viral = _viral_tcrs()
    viral["hla"] = "HLA-C*01:02"

    controls = build_ls_viral_negative_controls(
        _ls_manifest(),
        viral,
        _ls_epitopes(),
        controls_per_clone=2,
    )

    assert controls.empty
    assert list(controls.columns) == list(LS_VIRAL_NEGATIVE_CONTROL_COLUMNS)


def test_build_ls_viral_neighbors_ranks_hla_matched_nonidentical_cdr3bs() -> None:
    viral = pd.DataFrame(
        [
            _viral_neighbor_row("vdjdb:exact", "CASSIRSSYEQYF"),
            _viral_neighbor_row(
                "vdjdb:near",
                "CASSIRSSYEQFF",
                antigen_species="CMV",
                vdjdb_score=1,
            ),
            _viral_neighbor_row(
                "vdjdb:other-hla",
                "CASSIRSSYEQFF",
                hla="HLA-B*08:01",
            ),
            _viral_neighbor_row(
                "vdjdb:far",
                "CASSNEGATIVEA",
                antigen_species="Adenovirus",
                vdjdb_score=3,
            ),
        ]
    )

    neighbors = build_ls_viral_neighbors(
        _ls_manifest().head(1),
        viral,
        _ls_epitopes(),
        neighbors_per_clone=2,
    )

    assert list(neighbors.columns) == list(LS_VIRAL_NEIGHBOR_COLUMNS)
    assert neighbors["viral_source_record"].tolist() == ["vdjdb:near", "vdjdb:far"]
    assert neighbors["neighbor_rank"].tolist() == [1, 2]

    nearest = neighbors.iloc[0]
    assert nearest["cdr3b_edit_distance"] == 1
    assert nearest["cdr3b_edit_similarity"] == 12 / 13
    assert nearest["cdr3b_length_delta"] == 0
    assert bool(nearest["hla_match"]) is True
    assert bool(nearest["cdr3b_match"]) is False
    assert nearest["ls_peptide"] == "TQLARFFPI"
    assert nearest["viral_peptide"] == "TQLVRFFPI"
    assert nearest["peptide_edit_distance"] == 1


def test_build_ls_viral_neighbors_returns_empty_schema_without_candidates() -> None:
    viral = pd.DataFrame(
        [
            _viral_neighbor_row("vdjdb:exact", "CASSIRSSYEQYF"),
            _viral_neighbor_row(
                "vdjdb:other-hla",
                "CASSIRSSYEQFF",
                hla="HLA-B*08:01",
            ),
        ]
    )

    neighbors = build_ls_viral_neighbors(
        _ls_manifest().head(1),
        viral,
        _ls_epitopes(),
    )

    assert neighbors.empty
    assert list(neighbors.columns) == list(LS_VIRAL_NEIGHBOR_COLUMNS)


def test_build_ls_viral_neighbors_rejects_nonpositive_neighbor_count() -> None:
    try:
        build_ls_viral_neighbors(
            _ls_manifest(),
            _viral_tcrs(),
            _ls_epitopes(),
            neighbors_per_clone=0,
        )
    except ValueError as error:
        assert "neighbors_per_clone" in str(error)
    else:
        raise AssertionError("Expected an invalid neighbors_per_clone error")


def test_build_ls_recurrent_viral_neighbors_keeps_exact_and_near_hits() -> None:
    viral = pd.DataFrame(
        [
            _viral_neighbor_row(
                "vdjdb:exact",
                "CASSIRSSYEQYF",
                antigen_species="YFV",
                vdjdb_score=2,
            ),
            _viral_neighbor_row(
                "vdjdb:near",
                "CASSIRSSYEQFF",
                antigen_species="CMV",
                vdjdb_score=1,
            ),
            _viral_neighbor_row(
                "vdjdb:other-hla",
                "CASSIRSSYEQFF",
                hla="HLA-B*08:01",
            ),
            _viral_neighbor_row("vdjdb:far", "CASSNEGATIVEA"),
        ]
    )

    neighbors = build_ls_recurrent_viral_neighbors(
        _recurrent_clonotypes().head(1),
        viral,
        _ls_epitopes(),
        max_cdr3b_edit_distance=1,
        neighbors_per_clonotype=2,
    )

    assert list(neighbors.columns) == list(LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)
    assert neighbors["viral_source_record"].tolist() == [
        "vdjdb:exact",
        "vdjdb:near",
    ]
    assert neighbors["cdr3b_edit_distance"].tolist() == [0, 1]
    assert neighbors["cdr3b_match"].tolist() == [True, False]
    assert neighbors["ls_clonotype_id"].tolist() == ["S1_RNF43-3_clonotype1"] * 2
    assert neighbors["ls_peptide"].tolist() == ["TQLARFFPI"] * 2


def test_build_ls_recurrent_viral_neighbors_returns_empty_schema_without_hits() -> None:
    neighbors = build_ls_recurrent_viral_neighbors(
        _recurrent_clonotypes(),
        pd.DataFrame(
            [
                _viral_neighbor_row(
                    "vdjdb:far",
                    "CASSNEGATIVEA",
                    hla="HLA-B*08:01",
                ),
            ]
        ),
        _ls_epitopes(),
        max_cdr3b_edit_distance=1,
    )

    assert neighbors.empty
    assert list(neighbors.columns) == list(LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)


def test_build_ls_recurrent_viral_neighbors_rejects_negative_edit_distance() -> None:
    try:
        build_ls_recurrent_viral_neighbors(
            _recurrent_clonotypes(),
            _viral_tcrs(),
            _ls_epitopes(),
            max_cdr3b_edit_distance=-1,
        )
    except ValueError as error:
        assert "max_cdr3b_edit_distance" in str(error)
    else:
        raise AssertionError("Expected an invalid max_cdr3b_edit_distance error")


def test_build_ls_viral_benchmark_stacks_positives_and_negatives() -> None:
    positives = build_ls_viral_peptide_similarity(
        _peptide_exact_matches(),
        _ls_epitopes(),
    )
    negatives = build_ls_viral_negative_controls(
        _ls_manifest(),
        _viral_tcrs(),
        _ls_epitopes(),
        controls_per_clone=2,
        random_state=1,
    )

    benchmark = build_ls_viral_benchmark(positives, negatives)

    assert list(benchmark.columns) == list(LS_VIRAL_BENCHMARK_COLUMNS)
    assert benchmark["label"].value_counts().to_dict() == {0: 4, 1: 2}
    assert benchmark["example_id"].is_unique
    assert set(benchmark.loc[benchmark["label"].eq(1), "example_type"]) == {
        "exact_cdr3b_reuse"
    }
    assert set(benchmark.loc[benchmark["label"].eq(0), "example_type"]) == {
        "hla_matched_cdr3b_mismatched"
    }
    assert benchmark.loc[benchmark["label"].eq(1), "cdr3b_match"].all()
    assert not benchmark.loc[benchmark["label"].eq(0), "cdr3b_match"].any()


def test_build_ls_viral_benchmark_returns_empty_schema_without_rows() -> None:
    benchmark = build_ls_viral_benchmark(
        pd.DataFrame(columns=LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS),
        pd.DataFrame(columns=LS_VIRAL_NEGATIVE_CONTROL_COLUMNS),
    )

    assert benchmark.empty
    assert list(benchmark.columns) == list(LS_VIRAL_BENCHMARK_COLUMNS)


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


def _ls_epitopes() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "source_workbook": "mmc3.xlsx",
                "source_sheet": "Table S2A",
                "peptide_type": "neoantigen",
                "epitope_id": "RNF43-3",
                "source_gene": "RNF43",
                "peptide": "TQLARFFPI",
                "peptide_length": 9,
                "hla": "HLA-A*02:01",
                "median_binding_affinity_nm": 71.841,
                "binding_stability_hours": 1.6621,
            },
            {
                "source_workbook": "mmc3.xlsx",
                "source_sheet": "Table S2A",
                "peptide_type": "neoantigen",
                "epitope_id": "TGFBR2-4",
                "source_gene": "TGFBR2",
                "peptide": "VPVALMSAM",
                "peptide_length": 9,
                "hla": "HLA-B*07:02",
                "median_binding_affinity_nm": 28.436,
                "binding_stability_hours": 3.7612,
            }
        ]
    )


def _recurrent_clonotypes() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "source_workbook": "mmc6.xlsx",
                "source_sheet": "Table S5",
                "clonotype_id": "S1_RNF43-3_clonotype1",
                "selected_tcr": "",
                "raw_neoag_specificity": "RNF43-3",
                "epitope_id": "RNF43-3",
                "sample_id": "S1",
                "trav": "TRAV12-2",
                "traj": "TRAJ42",
                "cdr3a": "CAASSSNTGKLIF",
                "trbv": "TRBV7-2",
                "trbj": "TRBJ2-7",
                "cdr3b": "CASSIRSSYEQYF",
                "survivor_blood_count": 1,
                "previvor_blood_count": 0,
                "tumor_adca_count": 0,
                "premalignant_ta_count": 0,
                "mmrd_crc_overlap_count": 0,
                "present_in_survivors": True,
                "present_in_previvors": False,
                "is_public": False,
                "is_dual_reactive": False,
                "dual_reactive_count": 0,
                "frequency": 1,
                "proportion": 0.1,
                "expansion_category": "",
            }
        ]
    )


def _peptide_exact_matches() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _peptide_match_row("match:1", viral_epitope="TQLVRFFPI"),
            _peptide_match_row("match:2", viral_epitope="TQLARFFPIV"),
        ]
    )


def _peptide_match_row(match_id: str, viral_epitope: str) -> dict[str, object]:
    row = {column: "" for column in LS_VIRAL_EXACT_MATCH_COLUMNS}
    row.update(
        {
            "match_id": match_id,
            "sequence_match_level": "cdr3b",
            "hla_match": True,
            "cdr3a_match": False,
            "trav_match": False,
            "traj_match": False,
            "trbv_match": True,
            "trbj_match": True,
            "ls_clone_id": "ls:clone-1",
            "ls_epitope": "RNF43-3",
            "ls_epitope_source": "RNF43",
            "ls_hla": "HLA-A*02:01",
            "ls_cdr3a": "CAASSSNTGKLIF",
            "ls_trav": "TRAV12-2",
            "ls_traj": "TRAJ42",
            "ls_cdr3b": "CASSIRSSYEQYF",
            "ls_trbv": "TRBV7-2",
            "ls_trbj": "TRBJ2-7",
            "viral_source_db": "VDJdb",
            "viral_source_record": "vdjdb:1",
            "viral_complex_id": "1",
            "viral_epitope": viral_epitope,
            "viral_epitope_source": "protein",
            "viral_antigen_species": "virus",
            "viral_hla": "HLA-A*02:01",
            "viral_mhc_a": "HLA-A*02:01",
            "viral_mhc_b": "B2M",
            "viral_cdr3b": "CASSIRSSYEQYF",
            "viral_trbv": "TRBV7-2",
            "viral_trbj": "TRBJ2-7",
            "viral_vdjdb_score": 3,
            "viral_reference": "PMID:1",
        }
    )
    return row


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
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:4",
                "complex_id": "4",
                "cdr3a": "CAVNEGATIVEA",
                "trav": "TRAV1-2",
                "traj": "TRAJ12",
                "cdr3b": "CASSNEGATIVEA",
                "trbv": "TRBV6-5",
                "trbj": "TRBJ1-1",
                "epitope": "TQLVRFFPI",
                "epitope_source": "protein",
                "antigen_species": "Adenovirus",
                "hla": "HLA-A*02:01",
                "mhc_a": "HLA-A*02:01",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:4",
            },
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:5",
                "complex_id": "5",
                "cdr3a": "CAVNEGATIVEB",
                "trav": "TRAV1-2",
                "traj": "TRAJ12",
                "cdr3b": "CASSNEGATIVEB",
                "trbv": "TRBV6-5",
                "trbj": "TRBJ1-1",
                "epitope": "TQLARFFPIV",
                "epitope_source": "protein",
                "antigen_species": "Adenovirus",
                "hla": "HLA-A*02:01",
                "mhc_a": "HLA-A*02:01",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:5",
            },
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:6",
                "complex_id": "6",
                "cdr3a": "CAVNEGATIVEC",
                "trav": "TRAV1-2",
                "traj": "TRAJ12",
                "cdr3b": "CASSNEGATIVEC",
                "trbv": "TRBV6-5",
                "trbj": "TRBJ1-1",
                "epitope": "VPVALMSAV",
                "epitope_source": "protein",
                "antigen_species": "Adenovirus",
                "hla": "HLA-B*07:02",
                "mhc_a": "HLA-B*07:02",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:6",
            },
            {
                "source_db": "VDJdb",
                "source_record": "vdjdb:7",
                "complex_id": "7",
                "cdr3a": "CAVNEGATIVED",
                "trav": "TRAV1-2",
                "traj": "TRAJ12",
                "cdr3b": "CASSNEGATIVED",
                "trbv": "TRBV6-5",
                "trbj": "TRBJ1-1",
                "epitope": "VPVALMSAM",
                "epitope_source": "protein",
                "antigen_species": "Adenovirus",
                "hla": "HLA-B*07:02",
                "mhc_a": "HLA-B*07:02",
                "mhc_b": "B2M",
                "mhc_class": "MHCI",
                "vdjdb_score": 1,
                "reference": "PMID:7",
            },
        ]
    )


def _viral_neighbor_row(
    source_record: str,
    cdr3b: str,
    *,
    hla: str = "HLA-A*02:01",
    antigen_species: str = "CMV",
    vdjdb_score: int = 1,
) -> dict[str, object]:
    return {
        "source_db": "VDJdb",
        "source_record": source_record,
        "complex_id": source_record.split(":")[-1],
        "cdr3a": "CAVNEIGHBOR",
        "trav": "TRAV1-1",
        "traj": "TRAJ1",
        "cdr3b": cdr3b,
        "trbv": "TRBV7-2",
        "trbj": "TRBJ2-7",
        "epitope": "TQLVRFFPI",
        "epitope_source": "protein",
        "antigen_species": antigen_species,
        "hla": hla,
        "mhc_a": hla,
        "mhc_b": "B2M",
        "mhc_class": "MHCI",
        "vdjdb_score": vdjdb_score,
        "reference": "PMID:neighbor",
    }
