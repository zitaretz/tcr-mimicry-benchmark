"""Fetch the public Diaz immuneACCESS MMRd CRC sample manifest."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import requests

from tcrmimicry.mmrd_crc import (
    MMRD_CRC_IMMUNEACCESS_PROJECT_ID,
    MMRD_CRC_IMMUNEACCESS_SAMPLE_NAMES,
    build_mmrd_crc_immuneaccess_sample_manifest,
)

IMMUNEACCESS_PUBLIC_PROJECT_URL = "https://clients.adaptivebiotech.com/pub/diaz-2017-science"
IMMUNEACCESS_BROWSE_URL = "https://clients.adaptivebiotech.com/immuneaccess/filterPublishedData"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/references/mmrd_crc_immuneaccess_samples.tsv"),
        help="Output TSV for public MMRd CRC immuneACCESS sample and sequence-result ids.",
    )
    parser.add_argument(
        "--project-id",
        default=MMRD_CRC_IMMUNEACCESS_PROJECT_ID,
        help="immuneACCESS project UUID to fetch.",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=30.0,
        help="HTTP timeout in seconds.",
    )
    args = parser.parse_args()

    with requests.Session() as session:
        browse_samples = fetch_browse_samples(session, args.timeout)

    manifest = build_mmrd_crc_immuneaccess_sample_manifest(
        browse_samples=browse_samples,
        sample_names=MMRD_CRC_IMMUNEACCESS_SAMPLE_NAMES,
        project_id=args.project_id,
    )
    missing = set(MMRD_CRC_IMMUNEACCESS_SAMPLE_NAMES) - set(manifest["sample_id"])
    if missing:
        raise RuntimeError(f"Missing public primary-tumour samples: {sorted(missing)}")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(args.out, sep="\t", index=False)


def fetch_browse_samples(
    session: requests.Session,
    timeout: float,
    page_size: int = 2000,
) -> list[dict[str, object]]:
    """Fetch tumour-tagged public sample rows that include sequence-result ids."""
    response = session.get(IMMUNEACCESS_PUBLIC_PROJECT_URL, timeout=timeout)
    response.raise_for_status()
    csrf_token = extract_adaptive_csrf_token(session)

    response = session.post(
        IMMUNEACCESS_BROWSE_URL,
        json={
            "page": 1,
            "pageSize": page_size,
            "projectSortBy": "date_added",
            "sampleSortBy": "date_added",
            "projectSortAscending": False,
            "sampleSortAscending": False,
            "filters": [{"id": "tags", "name": "Tags", "selections": ["Tumor"]}],
            "requestTime": 1,
        },
        headers={
            "Csrf-Token": csrf_token,
            "X-Requested-With": "XMLHttpRequest",
        },
        timeout=timeout,
    )
    response.raise_for_status()
    payload = response.json()
    samples = [json.loads(sample) for sample in payload.get("samples", [])]
    if int(payload.get("totalSamples", 0)) > len(samples):
        raise RuntimeError(
            "immuneACCESS returned more tumour samples than requested; "
            f"increase page_size above {page_size}"
        )
    return samples


def extract_adaptive_csrf_token(session: requests.Session) -> str:
    """Extract the Play CSRF token from the Adaptive session cookie."""
    for cookie in session.cookies:
        if cookie.name != "IMMUNOSEQ_PLAY_SESSION":
            continue
        match = re.search(r"(?:^|-)csrfToken=([A-Fa-f0-9]+)", cookie.value)
        if match:
            return match.group(1)
    raise RuntimeError("Adaptive session did not include a CSRF token")


if __name__ == "__main__":
    main()
