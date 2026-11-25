"""Fetch IMGT/GENE-DB TCR germline sequences for LS-vs-viral targets."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import requests

from tcrmimicry.imgt import (
    IMGT_HUMAN_TCR_AA_FASTA_URLS,
    build_tcr_germline_sequence_sources,
    parse_imgt_fasta,
)
from tcrmimicry.io import read_table


def download_imgt_fasta(segment_role: str, raw_dir: Path, timeout: float = 30.0) -> str:
    """Download one human TCR amino-acid FASTA export unless cached locally."""
    path = raw_dir / f"human_{segment_role}_aa.html"
    if path.exists():
        return path.read_text()

    response = requests.get(
        IMGT_HUMAN_TCR_AA_FASTA_URLS[segment_role],
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
        timeout=timeout,
    )
    response.raise_for_status()

    text = response.text
    if "Number of results" not in text or ">" not in text:
        raise ValueError(f"IMGT did not return FASTA records for {segment_role}")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return text


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--targets",
        type=Path,
        default=Path("results/tables/ls_viral_tcr_germline_targets.tsv"),
        help="LS-vs-viral TCR germline target TSV.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/imgt"),
        help="Directory used to cache IMGT FASTA pages.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/references/tcr_germline_sequences.tsv"),
        help="Output TSV path.",
    )
    args = parser.parse_args()

    records = pd.concat(
        [
            parse_imgt_fasta(download_imgt_fasta(segment_role, args.raw_dir))
            for segment_role in IMGT_HUMAN_TCR_AA_FASTA_URLS
        ],
        ignore_index=True,
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    sources = build_tcr_germline_sequence_sources(read_table(args.targets), records)
    sources.to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
