"""Download the public Duzagac GSE313248 Seurat object."""

from __future__ import annotations

import argparse
from pathlib import Path

import requests
from tqdm import tqdm

from tcrmimicry.duzagac import resolve_duzagac_seurat_download
from tcrmimicry.io import read_table


def download_large_file(url: str, out: Path, chunk_size: int = 2**20) -> None:
    """Stream a large HTTP(S) file to disk with resume support."""
    out.parent.mkdir(parents=True, exist_ok=True)
    partial = out.with_name(f"{out.name}.part")
    headers = {}
    mode = "wb"

    existing_size = partial.stat().st_size if partial.exists() else 0
    if existing_size:
        headers["Range"] = f"bytes={existing_size}-"
        mode = "ab"

    with requests.get(
        url,
        headers={"User-Agent": "tcr-mimicry-benchmark/0.1", **headers},
        stream=True,
        timeout=60,
    ) as response:
        response.raise_for_status()

        if existing_size and response.status_code == 200:
            existing_size = 0
            mode = "wb"

        content_length = int(response.headers.get("Content-Length", "0") or 0)
        total = existing_size + content_length if content_length else None
        with partial.open(mode) as handle, tqdm(
            total=total,
            initial=existing_size,
            unit="B",
            unit_scale=True,
            desc=out.name,
        ) as progress:
            for chunk in response.iter_content(chunk_size=chunk_size):
                if not chunk:
                    continue

                handle.write(chunk)
                progress.update(len(chunk))

    partial.replace(out)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--readiness",
        type=Path,
        default=Path("results/tables/duzagac_gex_state_readiness.tsv"),
        help="Duzagac GSE313248 readiness table.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="Override the local RDS output path.",
    )
    args = parser.parse_args()

    url, out = resolve_duzagac_seurat_download(read_table(args.readiness, dtype=str))
    download_large_file(url, args.out or out)


if __name__ == "__main__":
    main()
