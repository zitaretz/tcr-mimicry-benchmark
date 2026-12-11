"""Build a public peptide/HLA audit for TG4050 HNSCC tetramer tags."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.io import read_table
from tcrmimicry.vaccine import (
    build_hnscc_tg4050_epitope_hla_audit,
    build_hnscc_tg4050_nature_tetramer_map,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--antigen-summary",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_antigen_tcr_summary.tsv"),
        help="TG4050 CITE-seq tag summary produced by build_hnscc_tg4050_tcrs.py.",
    )
    parser.add_argument(
        "--feature-reference",
        type=Path,
        default=Path(
            "data/raw/geo/hnscc_tg4050/supplementary/"
            "GSE327189_feature_reference.csv.gz"
        ),
        help="GEO semicolon-delimited public feature barcode table.",
    )
    parser.add_argument(
        "--nature-source-data",
        type=Path,
        default=Path("data/raw/nature/tg4050_ottensmeier_2026/source_data.xlsx"),
        help="Nature Genetics source-data workbook.",
    )
    parser.add_argument(
        "--supplementary-dataset-3",
        type=Path,
        default=Path(
            "data/raw/nature/tg4050_ottensmeier_2026/"
            "supplementary_dataset_3.xlsx"
        ),
        help="Nature Genetics TCR clonotype supplementary workbook.",
    )
    parser.add_argument(
        "--nature-map-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_nature_tetramer_map.tsv"),
        help="Output TSV path for public Nature tetramer/HLA labels.",
    )
    parser.add_argument(
        "--audit-out",
        type=Path,
        default=Path("results/tables/hnscc_tg4050_epitope_hla_audit.tsv"),
        help="Output TSV path for model readiness of public GEO antigen tags.",
    )
    args = parser.parse_args()

    feature_reference = read_table(
        args.feature_reference,
        sep=";",
        encoding="utf-8-sig",
        compression="gzip",
    ).rename(columns={"Name": "feature_reference_name"})
    nature_map = build_hnscc_tg4050_nature_tetramer_map(
        fig4g=read_table(args.nature_source_data, sheet_name="Fig 4g"),
        clonotypes=read_table(
            args.supplementary_dataset_3,
            sheet_name="Supp Data 3",
            skiprows=2,
        ),
    )
    audit = build_hnscc_tg4050_epitope_hla_audit(
        antigen_summary=read_table(args.antigen_summary),
        feature_reference=feature_reference,
    )

    args.nature_map_out.parent.mkdir(parents=True, exist_ok=True)
    nature_map.to_csv(args.nature_map_out, sep="\t", index=False)

    args.audit_out.parent.mkdir(parents=True, exist_ok=True)
    audit.to_csv(args.audit_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
