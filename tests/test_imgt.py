import pandas as pd
import pytest

from tcrmimicry.imgt import (
    IMGT_GERMLINE_COLUMNS,
    TCR_GERMLINE_SOURCE_COLUMNS,
    build_tcr_germline_sequence_sources,
    parse_imgt_fasta,
)


def test_parse_imgt_fasta_extracts_tcr_germline_records() -> None:
    records = parse_imgt_fasta(_imgt_fasta())

    assert list(records.columns) == list(IMGT_GERMLINE_COLUMNS)
    assert records[["segment_role", "gene", "allele"]].to_dict("records") == [
        {"segment_role": "trav", "gene": "TRAV17", "allele": "TRAV17*01"},
        {"segment_role": "trbv", "gene": "TRBV9", "allele": "TRBV9*02"},
        {"segment_role": "trbv", "gene": "TRBV9", "allele": "TRBV9*01"},
        {"segment_role": "trbv", "gene": "TRBV9", "allele": "TRBV9*03"},
        {"segment_role": "trbv", "gene": "TRBV23-1", "allele": "TRBV23-1*01"},
        {"segment_role": "trbj", "gene": "TRBJ2-7", "allele": "TRBJ2-7*01"},
    ]
    assert records.loc[0, "sequence"] == "CATD"
    assert records.loc[3, "is_partial"]


def test_build_tcr_germline_sequence_sources_prefers_complete_allele_01() -> None:
    sources = build_tcr_germline_sequence_sources(
        pd.DataFrame(
            [
                {"segment_role": "trbv", "gene": "TRBV9"},
                    {"segment_role": "trbv", "gene": "TRBV23-1"},
                {"segment_role": "trbj", "gene": "TRBJ2-7"},
            ],
        ),
        parse_imgt_fasta(_imgt_fasta()),
    )

    assert list(sources.columns) == list(TCR_GERMLINE_SOURCE_COLUMNS)
    assert sources["gene"].tolist() == ["TRBV9", "TRBV23-1", "TRBJ2-7"]

    trbv = sources.iloc[0]
    assert trbv["chain"] == "beta"
    assert trbv["allele"] == "TRBV9*01"
    assert trbv["sequence"] == "CASS"
    assert trbv["sequence_source"] == "IMGT/GENE-DB"
    assert trbv["sequence_accession"] == "ACC3|TRBV9*01"

    orf = sources.iloc[1]
    assert orf["allele"] == "TRBV23-1*01"
    assert orf["sequence"] == "CASQ"


def test_build_tcr_germline_sequence_sources_rejects_missing_genes() -> None:
    with pytest.raises(ValueError, match="traj:TRAJ45"):
        build_tcr_germline_sequence_sources(
            pd.DataFrame([{"segment_role": "traj", "gene": "TRAJ45"}]),
            parse_imgt_fasta(_imgt_fasta()),
        )


def _imgt_fasta() -> str:
    return """
not a FASTA line
&gt;ACC1|TRAV17*01|Homo sapiens|F|V-REGION|1..12|12 nt|1| | | |4 AA|4+0=4| | |
CATD
>ACC2|TRBV9*02|Homo sapiens|F|V-REGION|1..12|12 nt|1| | | |4 AA|4+0=4| | |
CASR
>ACC3|TRBV9*01|Homo sapiens|F|V-REGION|1..12|12 nt|1| | | |4 AA|4+0=4| | |
CASS
>ACC4|TRBV9*03|Homo sapiens|F|V-REGION|1..12|12 nt|1| | | |4 AA|4+0=4|partial in 3'| |
CASP
>ACC6|TRBV23-1*01|Homo sapiens|ORF|V-REGION|1..12|12 nt|1| | | |4 AA|4+0=4| | |
CASQ
>ACC5|TRBJ2-7*01|Homo sapiens|F|J-REGION|1..12|12 nt|1| | | |4 AA|4+0=4| | |
EQYF
</pre>
<footer>not sequence</footer>
"""
