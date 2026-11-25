"""Parse IMGT/GENE-DB TCR germline reference FASTA exports."""

from __future__ import annotations

import html
import re

import pandas as pd

AMINO_ACID_LINE_RE = re.compile(r"^[A-Z*]+$")

IMGT_HUMAN_TCR_AA_FASTA_URLS = {
    "trav": "https://www.imgt.org/genedb/GENElect?query=7.6+TRAV&species=Homo+sapiens",
    "traj": "https://www.imgt.org/genedb/GENElect?query=7.6+TRAJ&species=Homo+sapiens",
    "trbv": "https://www.imgt.org/genedb/GENElect?query=7.6+TRBV&species=Homo+sapiens",
    "trbj": "https://www.imgt.org/genedb/GENElect?query=7.6+TRBJ&species=Homo+sapiens",
}

IMGT_GERMLINE_COLUMNS = (
    "chain",
    "segment_role",
    "gene",
    "allele",
    "accession",
    "species",
    "functionality",
    "region",
    "sequence",
    "is_partial",
)

TCR_GERMLINE_SOURCE_COLUMNS = (
    "chain",
    "segment_role",
    "gene",
    "allele",
    "sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_url",
    "curator_notes",
)


def parse_imgt_fasta(text: str) -> pd.DataFrame:
    """Parse IMGT/GENE-DB FASTA records from a raw response body."""
    rows = []
    header: str | None = None
    chunks: list[str] = []

    for line in html.unescape(text).splitlines():
        line = line.strip()
        if not line:
            continue

        if line.startswith(">"):
            if header is not None:
                rows.append(_imgt_record_row(header, "".join(chunks)))

            header = line[1:]
            chunks = []
        elif header is not None and AMINO_ACID_LINE_RE.match(line):
            chunks.append(line)

    if header is not None:
        rows.append(_imgt_record_row(header, "".join(chunks)))

    return pd.DataFrame(rows, columns=IMGT_GERMLINE_COLUMNS)


def build_tcr_germline_sequence_sources(
    targets: pd.DataFrame,
    imgt_records: pd.DataFrame,
) -> pd.DataFrame:
    """Select one complete translated IMGT amino-acid sequence for each target gene."""
    if targets.empty:
        return pd.DataFrame(columns=TCR_GERMLINE_SOURCE_COLUMNS)

    rows = []
    missing = []
    for target in targets.to_dict("records"):
        record = _select_imgt_record(
            imgt_records,
            segment_role=_text(target["segment_role"]),
            gene=_text(target["gene"]),
        )
        if record is None:
            missing.append(f"{target['segment_role']}:{target['gene']}")
            continue

        rows.append(_tcr_germline_source_row(record))

    if missing:
        raise ValueError("Missing complete functional IMGT records: " + ", ".join(missing))

    return pd.DataFrame(rows, columns=TCR_GERMLINE_SOURCE_COLUMNS)


def _imgt_record_row(header: str, sequence: str) -> dict[str, object]:
    fields = header.rstrip("|").split("|")
    if len(fields) != 15:
        raise ValueError(f"Expected 15 IMGT FASTA header fields, got {len(fields)}")

    allele = _text(fields[1])
    gene = allele.split("*", maxsplit=1)[0]
    chain, segment_role = _chain_and_segment_role(gene)

    return {
        "chain": chain,
        "segment_role": segment_role,
        "gene": gene,
        "allele": allele,
        "accession": _text(fields[0]),
        "species": _text(fields[2]),
        "functionality": _text(fields[3]),
        "region": _text(fields[4]),
        "sequence": sequence.strip().upper(),
        "is_partial": bool(_text(fields[13])),
    }


def _chain_and_segment_role(gene: str) -> tuple[str, str]:
    if gene.startswith("TRAV"):
        return "alpha", "trav"
    if gene.startswith("TRAJ"):
        return "alpha", "traj"
    if gene.startswith("TRBV"):
        return "beta", "trbv"
    if gene.startswith("TRBJ"):
        return "beta", "trbj"

    raise ValueError(f"Unsupported IMGT TCR gene: {gene}")


def _select_imgt_record(
    records: pd.DataFrame,
    segment_role: str,
    gene: str,
) -> dict[str, object] | None:
    matches = records.loc[
        records["segment_role"].eq(segment_role)
        & records["gene"].eq(gene)
        & records["functionality"].map(_is_usable_functionality)
        & ~records["is_partial"]
        & ~records["sequence"].str.contains("*", regex=False)
    ].copy()

    if matches.empty:
        return None

    matches["_is_allele_01"] = matches["allele"].eq(f"{gene}*01")
    matches["_is_functional"] = matches["functionality"].map(_is_functional)
    return matches.sort_values(
        ["_is_allele_01", "_is_functional", "allele", "accession"],
        ascending=[False, False, True, True],
    ).iloc[0].to_dict()


def _tcr_germline_source_row(record: dict[str, object]) -> dict[str, object]:
    allele = _text(record["allele"])
    accession = _text(record["accession"])
    segment_role = _text(record["segment_role"])

    return {
        "chain": record["chain"],
        "segment_role": segment_role,
        "gene": record["gene"],
        "allele": allele,
        "sequence": record["sequence"],
        "sequence_source": "IMGT/GENE-DB",
        "sequence_accession": f"{accession}|{allele}",
        "sequence_url": IMGT_HUMAN_TCR_AA_FASTA_URLS[segment_role],
        "curator_notes": f"Homo sapiens {allele} amino-acid sequence.",
    }


def _is_functional(value: object) -> bool:
    return _text(value).strip("[]()") == "F"


def _is_usable_functionality(value: object) -> bool:
    return _text(value).strip("[]()") in {"F", "ORF"}


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
