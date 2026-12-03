from __future__ import annotations

import pandas as pd

from tcrmimicry.datasets import (
    FOLLOWUP_DATASET_TRIAGE_COLUMNS,
    build_followup_dataset_triage,
)


def test_build_followup_dataset_triage_ranks_ready_specific_sets_first() -> None:
    triage = build_followup_dataset_triage(
        pd.DataFrame(
            [
                {
                    "dataset_id": "generic",
                    "short_name": "Generic CRC",
                    "sample_count": 215,
                    "donor_count": 215,
                    "paired_alpha_beta": False,
                    "hla_available": False,
                    "antigen_specific": False,
                    "tumor_tissue": False,
                    "ls_status_available": False,
                    "access_status": "public_check",
                    "priority_grade": "C",
                },
                {
                    "dataset_id": "specific",
                    "short_name": "LS neoAg scTCR",
                    "sample_count": 36_554,
                    "donor_count": 6,
                    "paired_alpha_beta": True,
                    "hla_available": True,
                    "antigen_specific": True,
                    "tumor_tissue": False,
                    "ls_status_available": True,
                    "access_status": "public_check",
                    "priority_grade": "A",
                },
                {
                    "dataset_id": "controlled",
                    "short_name": "Controlled dMMR ICI",
                    "sample_count": 0,
                    "donor_count": 0,
                    "paired_alpha_beta": False,
                    "hla_available": True,
                    "antigen_specific": False,
                    "tumor_tissue": True,
                    "ls_status_available": False,
                    "access_status": "controlled",
                    "priority_grade": "blocked",
                },
            ]
        )
    )

    assert list(triage.columns) == list(FOLLOWUP_DATASET_TRIAGE_COLUMNS)
    assert triage["dataset_id"].tolist() == ["specific", "generic", "controlled"]
    assert triage["priority_rank"].tolist() == [1, 2, 3]
    assert triage.loc[0, "priority_score"] > triage.loc[1, "priority_score"]
    assert triage.loc[2, "priority_score"] < 0


def test_build_followup_dataset_triage_handles_empty_inputs() -> None:
    triage = build_followup_dataset_triage(pd.DataFrame())

    assert list(triage.columns) == list(FOLLOWUP_DATASET_TRIAGE_COLUMNS)
    assert triage.empty
