import pandas as pd
import pytest

from tcrmimicry.signals import (
    CANDIDATE_SHORTLIST_COLUMNS,
    NEIGHBOR_SIGNAL_COLUMNS,
    build_candidate_shortlist,
    build_neighbor_signal,
)


def test_build_neighbor_signal_scores_closest_neighbors_against_controls() -> None:
    signal = build_neighbor_signal(_neighbors(), _benchmark_features())

    assert list(signal.columns) == list(NEIGHBOR_SIGNAL_COLUMNS)
    assert signal["ls_clone_id"].tolist() == ["clone-a", "clone-b"]

    clone_a = signal.iloc[0]
    assert clone_a["viral_source_record"] == "vdjdb:a1"
    assert clone_a["neighbor_cdr3b_edit_distance"] == 1
    assert clone_a["neighbor_cdr3b_edit_similarity"] == 0.95
    assert clone_a["control_count"] == 2
    assert clone_a["control_cdr3b_edit_distance_min"] == 4
    assert clone_a["control_cdr3b_edit_distance_median"] == 5.5
    assert clone_a["control_cdr3b_edit_similarity_max"] == 0.5
    assert clone_a["control_cdr3b_edit_similarity_median"] == 0.35
    assert clone_a["control_peptide_edit_similarity_max"] == 0.8
    assert clone_a["control_peptide_edit_similarity_median"] == 0.45
    assert clone_a["neighbor_cdr3b_distance_percentile"] == 1
    assert clone_a["neighbor_cdr3b_similarity_percentile"] == 1
    assert clone_a["neighbor_peptide_similarity_percentile"] == 0.5
    assert clone_a["cdr3b_similarity_over_control_median"] == pytest.approx(0.6)


def test_build_neighbor_signal_returns_empty_schema_without_neighbors() -> None:
    signal = build_neighbor_signal(pd.DataFrame(), _benchmark_features())

    assert signal.empty
    assert list(signal.columns) == list(NEIGHBOR_SIGNAL_COLUMNS)


def test_build_candidate_shortlist_triages_exact_and_near_neighbors() -> None:
    shortlist = build_candidate_shortlist(
        _candidate_neighbors(),
        _candidate_exact_matches(),
        _candidate_signal(),
    )

    assert list(shortlist.columns) == list(CANDIDATE_SHORTLIST_COLUMNS)
    assert shortlist["viral_antigen_species"].tolist() == ["EBV", "HBV", "CMV"]

    ebv = shortlist.iloc[0]
    assert ebv["candidate_tier"] == "exact_vj_reuse"
    assert ebv["viral_epitope"] == "RPPIFIRRL"
    assert ebv["best_cdr3b_edit_distance"] == 0
    assert ebv["best_cdr3b_edit_similarity"] == 1
    assert ebv["best_peptide_edit_similarity"] == 0.3
    assert ebv["best_neighbor_rank"] == 2
    assert ebv["supporting_neighbor_count"] == 1
    assert ebv["exact_cdr3b_reuse_count"] == 1
    assert ebv["neighbor_cdr3b_distance_percentile"] == 0.99
    assert ebv["strong_beta_neighborhood"]
    assert ebv["same_hla"]
    assert ebv["same_trbv"]
    assert ebv["same_trbj"]
    assert ebv["exact_cdr3b_reuse"]
    assert ebv["peptide_similar"]
    assert not ebv["likely_public_cmv"]
    assert ebv["structure_ready"]
    assert "exact CDR3b reuse" in ebv["candidate_reason"]

    hbv = shortlist.iloc[1]
    assert hbv["best_cdr3b_edit_distance"] == 0
    assert not hbv["same_hla"]
    assert pd.isna(hbv["best_neighbor_rank"])

    cmv = shortlist.iloc[2]
    assert cmv["candidate_tier"] == "deprioritize_public_cmv"
    assert cmv["likely_public_cmv"]


def test_build_candidate_shortlist_returns_empty_schema_without_events() -> None:
    shortlist = build_candidate_shortlist(
        neighbors=pd.DataFrame(),
        exact_matches=pd.DataFrame(),
        neighbor_signal=pd.DataFrame(),
    )

    assert shortlist.empty
    assert list(shortlist.columns) == list(CANDIDATE_SHORTLIST_COLUMNS)


def _neighbors() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _neighbor(
                clone_id="clone-a",
                source_record="vdjdb:a2",
                rank=2,
                cdr3b_distance=2,
                cdr3b_similarity=0.9,
                peptide_similarity=0.8,
            ),
            _neighbor(
                clone_id="clone-a",
                source_record="vdjdb:a1",
                rank=1,
                cdr3b_distance=1,
                cdr3b_similarity=0.95,
                peptide_similarity=0.4,
            ),
            _neighbor(
                clone_id="clone-b",
                source_record="vdjdb:b1",
                rank=1,
                cdr3b_distance=4,
                cdr3b_similarity=0.5,
                peptide_similarity=0.2,
            ),
        ]
    )


def _neighbor(
    clone_id: str,
    source_record: str,
    rank: int,
    cdr3b_distance: int,
    cdr3b_similarity: float,
    peptide_similarity: float,
) -> dict[str, object]:
    return {
        "neighbor_id": f"neighbor:{source_record}",
        "neighbor_rank": rank,
        "ls_clone_id": clone_id,
        "ls_epitope": "RNF43-3",
        "ls_hla": "HLA-A*02:01",
        "viral_source_record": source_record,
        "viral_antigen_species": "CMV",
        "viral_epitope": "NLVPMVATV",
        "viral_hla": "HLA-A*02:01",
        "cdr3b_edit_distance": cdr3b_distance,
        "cdr3b_edit_similarity": cdr3b_similarity,
        "peptide_edit_similarity": peptide_similarity,
    }


def _benchmark_features() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _control("clone-a", cdr3b_distance=4, cdr3b_similarity=0.5, peptide=0.8),
            _control("clone-a", cdr3b_distance=7, cdr3b_similarity=0.2, peptide=0.1),
            _control("clone-b", cdr3b_distance=4, cdr3b_similarity=0.5, peptide=0.3),
            _control("clone-b", cdr3b_distance=6, cdr3b_similarity=0.2, peptide=0.4),
            _control(
                "clone-a",
                cdr3b_distance=0,
                cdr3b_similarity=1,
                peptide=1,
                label=1,
            ),
        ]
    )


def _control(
    clone_id: str,
    cdr3b_distance: int,
    cdr3b_similarity: float,
    peptide: float,
    label: int = 0,
) -> dict[str, object]:
    return {
        "label": label,
        "ls_clone_id": clone_id,
        "cdr3b_edit_distance": cdr3b_distance,
        "cdr3b_edit_similarity": cdr3b_similarity,
        "peptide_edit_similarity": peptide,
    }


def _candidate_neighbors() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _candidate_neighbor(
                source_record="vdjdb:cmv",
                species="CMV",
                epitope="NLVPMVATV",
                rank=1,
                cdr3b_distance=1,
                cdr3b_similarity=0.92,
                peptide_similarity=0,
                hla_match=True,
                trbv_match=False,
                trbj_match=True,
            ),
            _candidate_neighbor(
                source_record="vdjdb:ebv-neighbor",
                species="EBV",
                epitope="RPPIFIRRL",
                rank=2,
                cdr3b_distance=2,
                cdr3b_similarity=0.88,
                peptide_similarity=0.3,
                hla_match=True,
                trbv_match=True,
                trbj_match=True,
            ),
            _candidate_neighbor(
                source_record="vdjdb:hiv",
                species="HIV-1",
                epitope="FLGKIWPSHK",
                rank=3,
                cdr3b_distance=3,
                cdr3b_similarity=0.78,
                peptide_similarity=0.2,
                hla_match=True,
                trbv_match=False,
                trbj_match=True,
            ),
            _candidate_neighbor(
                source_record="vdjdb:flu",
                species="InfluenzaA",
                epitope="GILGFVFTL",
                rank=4,
                cdr3b_distance=1,
                cdr3b_similarity=0.93,
                peptide_similarity=0.2,
                hla_match=True,
                trbv_match=True,
                trbj_match=True,
            ),
        ]
    )


def _candidate_exact_matches() -> pd.DataFrame:
    return pd.DataFrame(
        [
            _candidate_exact_match(
                source_record="vdjdb:ebv-exact",
                species="EBV",
                epitope="RPPIFIRRL",
                viral_hla="HLA-A*02:01",
                peptide_similarity=0.3,
                hla_match=True,
                trbv_match=True,
                trbj_match=True,
            ),
            _candidate_exact_match(
                source_record="vdjdb:hbv-exact",
                species="HBV",
                epitope="STLPETAVVRR",
                viral_hla="HLA-A*11:01",
                peptide_similarity=0.1,
                hla_match=False,
                trbv_match=False,
                trbj_match=True,
            ),
        ]
    )


def _candidate_signal() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "ls_clone_id": "clone-candidate",
                "viral_antigen_species": "EBV",
                "viral_epitope": "RPPIFIRRL",
                "viral_hla": "HLA-A*02:01",
                "neighbor_cdr3b_distance_percentile": 0.99,
                "neighbor_peptide_similarity_percentile": 0.7,
                "cdr3b_similarity_over_control_median": 0.45,
            },
        ]
    )


def _candidate_neighbor(
    source_record: str,
    species: str,
    epitope: str,
    rank: int,
    cdr3b_distance: int,
    cdr3b_similarity: float,
    peptide_similarity: float,
    hla_match: bool,
    trbv_match: bool,
    trbj_match: bool,
) -> dict[str, object]:
    row = _candidate_event(
        source_record=source_record,
        species=species,
        epitope=epitope,
        viral_hla="HLA-A*02:01",
        peptide_similarity=peptide_similarity,
        hla_match=hla_match,
        trbv_match=trbv_match,
        trbj_match=trbj_match,
    )
    row.update(
        {
            "neighbor_rank": rank,
            "cdr3b_edit_distance": cdr3b_distance,
            "cdr3b_edit_similarity": cdr3b_similarity,
        }
    )
    return row


def _candidate_exact_match(
    source_record: str,
    species: str,
    epitope: str,
    viral_hla: str,
    peptide_similarity: float,
    hla_match: bool,
    trbv_match: bool,
    trbj_match: bool,
) -> dict[str, object]:
    return _candidate_event(
        source_record=source_record,
        species=species,
        epitope=epitope,
        viral_hla=viral_hla,
        peptide_similarity=peptide_similarity,
        hla_match=hla_match,
        trbv_match=trbv_match,
        trbj_match=trbj_match,
    )


def _candidate_event(
    source_record: str,
    species: str,
    epitope: str,
    viral_hla: str,
    peptide_similarity: float,
    hla_match: bool,
    trbv_match: bool,
    trbj_match: bool,
) -> dict[str, object]:
    return {
        "hla_match": hla_match,
        "trav_match": False,
        "traj_match": False,
        "trbv_match": trbv_match,
        "trbj_match": trbj_match,
        "ls_clone_id": "clone-candidate",
        "ls_epitope": "TGFBR2-4",
        "ls_peptide": "RLSSCVPVA",
        "ls_hla": "HLA-A*02:01",
        "ls_cdr3a": "CAVR",
        "ls_trav": "TRAV13-1",
        "ls_traj": "TRAJ37",
        "ls_cdr3b": "CASSPGSSTDTQYF",
        "ls_trbv": "TRBV7-9",
        "ls_trbj": "TRBJ2-7",
        "viral_source_record": source_record,
        "viral_antigen_species": species,
        "viral_epitope": epitope,
        "viral_hla": viral_hla,
        "viral_cdr3a": "CAVS",
        "viral_trav": "TRAV12-2",
        "viral_traj": "TRAJ30",
        "viral_cdr3b": "CASSPGSSYEQYF",
        "viral_trbv": "TRBV7-9" if trbv_match else "TRBV5-1",
        "viral_trbj": "TRBJ2-7" if trbj_match else "TRBJ1-1",
        "peptide_edit_similarity": peptide_similarity,
    }
