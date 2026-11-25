from tcrmimicry.schema import (
    CANONICAL_TCR_COLUMNS,
    CROSSREACTIVE_PAIR_COLUMNS,
    REFERENCE_EPITOPE_COLUMNS,
)


def test_schema_columns_are_unique() -> None:
    schemas = (
        CANONICAL_TCR_COLUMNS,
        CROSSREACTIVE_PAIR_COLUMNS,
        REFERENCE_EPITOPE_COLUMNS,
    )

    for columns in schemas:
        assert len(columns) == len(set(columns))


def test_manifest_schema_contains_core_specificity_fields() -> None:
    assert {
        "cdr3b",
        "trbv",
        "trbj",
        "epitope",
        "epitope_source",
        "hla",
        "assay",
        "evidence_strength",
    } <= set(CANONICAL_TCR_COLUMNS)

