"""Canonical table schemas."""

CANONICAL_TCR_COLUMNS = (
    "clone_id",
    "cdr3a",
    "trav",
    "traj",
    "cdr3b",
    "trbv",
    "trbj",
    "epitope",
    "epitope_source",
    "hla",
    "assay",
    "donor_id",
    "cohort",
    "tissue",
    "phenotype_label",
    "evidence_strength",
    "reference",
)

REFERENCE_EPITOPE_COLUMNS = (
    "epitope_id",
    "source_gene",
    "hla",
    "peptide",
    "evidence",
    "notes",
)

CROSSREACTIVE_PAIR_COLUMNS = (
    "pair_id",
    "tcr_id",
    "epitope_a",
    "hla_a",
    "epitope_b",
    "hla_b",
    "label",
    "evidence",
    "reference",
    "notes",
)

