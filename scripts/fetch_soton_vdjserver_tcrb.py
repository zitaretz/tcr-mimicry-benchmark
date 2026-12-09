"""Download public SOTON dMMR CRC TRB repertoires from VDJServer."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import requests

from tcrmimicry.soton import SOTON_STUDY_ID, build_soton_trb_sample_manifest

AIRR_API_URL = "https://vdjserver.org/airr/v1"
AIRR_REARRANGEMENT_COLUMNS = (
    "repertoire_id",
    "sequence_id",
    "locus",
    "productive",
    "junction_aa",
    "v_call",
    "j_call",
    "duplicate_count",
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--api-url",
        default=AIRR_API_URL,
        help="VDJServer AIRR Data Commons API base URL.",
    )
    parser.add_argument(
        "--page-size",
        type=int,
        default=1000,
        help="AIRR rearrangement rows to request per page.",
    )
    parser.add_argument(
        "--manifest-out",
        type=Path,
        default=Path("data/references/soton_dmmr_crc_samples.tsv"),
        help="Output SOTON TRB sample manifest.",
    )
    parser.add_argument(
        "--raw-out",
        type=Path,
        default=Path("data/raw/vdjserver/soton_dmmr_crc/soton_trb_rearrangements.tsv.gz"),
        help="Output raw AIRR rearrangement rows.",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=60.0,
        help="HTTP timeout in seconds.",
    )
    args = parser.parse_args()

    api_url = args.api_url.rstrip("/")
    with requests.Session() as session:
        repertoires = _post_airr(
            session,
            f"{api_url}/repertoire",
            {
                "filters": {
                    "op": "=",
                    "content": {"field": "study.study_id", "value": SOTON_STUDY_ID},
                },
                "size": 200,
            },
            timeout=args.timeout,
        ).get("Repertoire", [])
        manifest = build_soton_trb_sample_manifest(repertoires)

        rows: list[dict[str, object]] = []
        for repertoire_id in manifest["repertoire_id"]:
            rows.extend(
                _fetch_rearrangements(
                    session=session,
                    url=f"{api_url}/rearrangement",
                    repertoire_id=repertoire_id,
                    page_size=args.page_size,
                    timeout=args.timeout,
                )
            )

    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    args.raw_out.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.manifest_out, sep="\t", index=False)
    pd.DataFrame(rows, columns=AIRR_REARRANGEMENT_COLUMNS).to_csv(
        args.raw_out, sep="\t", index=False
    )


def _fetch_rearrangements(
    session: requests.Session,
    url: str,
    repertoire_id: str,
    page_size: int,
    timeout: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    start = 0
    while True:
        payload = _post_airr(
            session,
            url,
            {
                "filters": {
                    "op": "=",
                    "content": {"field": "repertoire_id", "value": repertoire_id},
                },
                "from": start,
                "size": page_size,
            },
            timeout=timeout,
        )
        page_rows = payload.get("Rearrangement", [])
        rows.extend(
            {
                column: row.get(column)
                for column in AIRR_REARRANGEMENT_COLUMNS
            }
            for row in page_rows
        )
        if len(page_rows) < page_size:
            return rows
        start += page_size


def _post_airr(
    session: requests.Session,
    url: str,
    payload: dict[str, object],
    timeout: float,
) -> dict[str, object]:
    response = session.post(url, json=payload, timeout=timeout)
    response.raise_for_status()
    return response.json()


if __name__ == "__main__":
    main()
