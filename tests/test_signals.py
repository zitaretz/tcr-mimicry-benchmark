import pandas as pd
import pytest

from tcrmimicry.signals import NEIGHBOR_SIGNAL_COLUMNS, build_neighbor_signal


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
