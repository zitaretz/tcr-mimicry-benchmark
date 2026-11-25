"""Fetch and parse GEO SOFT metadata for Lynch syndrome accessions."""

from __future__ import annotations

import argparse
from collections.abc import Iterable
from pathlib import Path
from time import sleep

import requests
from tqdm import tqdm

from tcrmimicry.geo import parse_geo_soft, series_sample_accessions, write_geo_inventory
from tcrmimicry.io import read_table

GEO_SOFT_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"


def fetch_geo_soft(accession: str, timeout: float = 30.0) -> str:
    """Fetch a GEO Series record in SOFT text format."""
    response = requests.get(
        GEO_SOFT_URL,
        params={"acc": accession, "targ": "self", "form": "text", "view": "full"},
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1"},
        timeout=timeout,
    )
    response.raise_for_status()

    text = response.text
    if "^SERIES" not in text and "^SAMPLE" not in text:
        raise ValueError(f"NCBI did not return a SOFT record for {accession}")

    return text


def read_accessions(path: Path) -> list[str]:
    """Read GEO accessions from the project reference manifest."""
    table = read_table(path)
    if "accession" not in table.columns:
        raise ValueError(f"{path} must contain an 'accession' column")

    return (
        table["accession"]
        .dropna()
        .astype(str)
        .str.strip()
        .loc[lambda values: values.str.startswith("GSE")]
        .drop_duplicates()
        .tolist()
    )


def _cached_geo_soft(accession: str, path: Path) -> tuple[str, bool]:
    if path.exists():
        return path.read_text(), False

    text = fetch_geo_soft(accession)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return text, True


def fetch_all(accessions: Iterable[str], raw_dir: Path, delay: float = 0.34) -> dict[str, str]:
    """Fetch all requested series and linked samples, using cached SOFT text."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    records: dict[str, str] = {}

    for accession in tqdm(list(accessions), desc="Fetching GEO SOFT"):
        soft_path = raw_dir / f"{accession}.soft.txt"
        series_text, fetched = _cached_geo_soft(accession, soft_path)
        if fetched:
            sleep(delay)

        sample_texts = []
        for sample_accession in tqdm(
            series_sample_accessions(series_text),
            desc=f"Fetching {accession} samples",
            leave=False,
        ):
            sample_text, fetched = _cached_geo_soft(
                sample_accession,
                raw_dir / "samples" / f"{sample_accession}.soft.txt",
            )
            sample_texts.append(sample_text)
            if fetched:
                sleep(delay)

        records[accession] = "\n".join([series_text, *sample_texts])

    return records


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--accessions",
        type=Path,
        default=Path("data/references/accessions.tsv"),
        help="TSV manifest containing GEO Series accessions.",
    )
    parser.add_argument(
        "--raw-dir",
        type=Path,
        default=Path("data/raw/geo"),
        help="Directory used to cache raw SOFT records.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results/tables"),
        help="Directory for parsed inventory tables.",
    )
    parser.add_argument(
        "--prefix",
        default="ls_geo",
        help="Prefix for output tables.",
    )
    args = parser.parse_args()

    accessions = read_accessions(args.accessions)
    records = fetch_all(accessions, args.raw_dir)
    inventory = parse_geo_soft(records)
    write_geo_inventory(inventory, args.out_dir, prefix=args.prefix)


if __name__ == "__main__":
    main()

