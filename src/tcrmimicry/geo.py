"""GEO SOFT parsing utilities."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path

import pandas as pd


@dataclass(frozen=True)
class GeoInventory:
    """Parsed GEO inventory tables."""

    series: pd.DataFrame
    samples: pd.DataFrame
    supplementary_files: pd.DataFrame
    relations: pd.DataFrame


def _append_field(fields: dict[str, list[str]], key: str, value: str) -> None:
    fields.setdefault(key, []).append(value)


def _first(fields: dict[str, list[str]], key: str, default: str = "") -> str:
    values = fields.get(key, [])
    return values[0] if values else default


def _all(fields: dict[str, list[str]], key: str) -> list[str]:
    return fields.get(key, [])


def _field_name(key: str, prefix: str) -> str:
    return key.replace(prefix, "", 1).strip().lower()


def _characteristics(fields: dict[str, list[str]]) -> dict[str, str]:
    parsed: dict[str, str] = {}

    for entry in _all(fields, "characteristics_ch1"):
        if ":" not in entry:
            continue

        key, value = entry.split(":", 1)
        key = re.sub(r"\W+", "_", key.strip().lower()).strip("_")
        parsed[key] = value.strip()

    return parsed


SUPPLEMENTARY_FILE_COLUMNS = [
    "series_accession",
    "sample_accession",
    "record_type",
    "record_accession",
    "file_field",
    "file_index",
    "url",
    "filename",
]

RELATION_COLUMNS = ["sample_accession", "relation_type", "relation_value", "relation"]


def _supplementary_files(
    series_accession: str,
    record_type: str,
    record_accession: str,
    fields: dict[str, list[str]],
) -> list[dict[str, str]]:
    rows = []

    for key, values in fields.items():
        if not key.startswith("supplementary_file"):
            continue

        for index, url in enumerate(values, start=1):
            if not url or url.upper() == "NONE":
                continue

            rows.append(
                {
                    "series_accession": series_accession,
                    "sample_accession": record_accession if record_type == "sample" else "",
                    "record_type": record_type,
                    "record_accession": record_accession,
                    "file_field": key,
                    "file_index": index,
                    "url": url,
                    "filename": Path(url).name,
                }
            )

    return rows


def _relations(sample_accession: str, fields: dict[str, list[str]]) -> list[dict[str, str]]:
    rows = []

    for relation in _all(fields, "relation"):
        relation_type, _, relation_value = relation.partition(":")
        rows.append(
            {
                "sample_accession": sample_accession,
                "relation_type": relation_type.strip(),
                "relation_value": relation_value.strip(),
                "relation": relation,
            }
        )

    return rows


def _modality(series_fields: dict[str, list[str]], fields: dict[str, list[str]]) -> str:
    series_title = _first(series_fields, "title").lower()
    if any(token in series_title for token in ("scrnaseq", "scrna-seq", "scrna seq")):
        return "scRNA"
    if any(token in series_title for token in ("sctcrseq", "sctcr-seq", "sctcr seq")):
        return "scTCR"

    text = " ".join(
        [
            _first(fields, "title"),
            _first(fields, "source_name_ch1"),
            " ".join(_all(fields, "characteristics_ch1")),
            " ".join(Path(url).name for url in fields.get("supplementary_file", [])),
        ]
    ).lower()

    if any(token in text for token in ("vdj", "tcr", "contig")):
        return "scTCR"
    if any(token in text for token in ("scrna", "single cell", "filtered_feature_bc")):
        return "scRNA"
    return "unknown"


def series_sample_accessions(text: str) -> list[str]:
    """Return sample accessions listed in a GEO Series SOFT record."""
    return [
        line.split("=", 1)[1].strip()
        for line in text.splitlines()
        if line.startswith("!Series_sample_id = ")
    ]


def parse_soft_record(text: str) -> GeoInventory:
    """Parse one GEO SOFT text record into tidy inventory tables."""
    series_fields: dict[str, list[str]] = {}
    sample_blocks: dict[str, dict[str, list[str]]] = {}

    current_type = ""
    current_accession = ""

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue

        if line.startswith("^SERIES = "):
            current_type = "series"
            current_accession = line.split("=", 1)[1].strip()
            _append_field(series_fields, "accession", current_accession)
            continue

        if line.startswith("^SAMPLE = "):
            current_type = "sample"
            current_accession = line.split("=", 1)[1].strip()
            sample_blocks.setdefault(current_accession, {"accession": [current_accession]})
            continue

        if not line.startswith("!") or " = " not in line:
            continue

        key, value = line.split(" = ", 1)

        if current_type == "series" and key.startswith("!Series_"):
            _append_field(series_fields, _field_name(key, "!Series_"), value.strip())
            continue

        if current_type == "sample" and key.startswith("!Sample_"):
            _append_field(
                sample_blocks[current_accession],
                _field_name(key, "!Sample_"),
                value.strip(),
            )

    series_accession = _first(series_fields, "accession")
    series = pd.DataFrame(
        [
            {
                "series_accession": series_accession,
                "title": _first(series_fields, "title"),
                "summary": " ".join(_all(series_fields, "summary")),
                "overall_design": " ".join(_all(series_fields, "overall_design")),
                "sample_count": len(_all(series_fields, "sample_id") or list(sample_blocks)),
                "sample_accessions": ";".join(_all(series_fields, "sample_id") or sample_blocks),
            }
        ]
    )

    sample_rows = []
    file_rows = []
    relation_rows = []

    for sample_accession, fields in sample_blocks.items():
        characteristics = _characteristics(fields)
        sample_rows.append(
            {
                "series_accession": series_accession,
                "sample_accession": sample_accession,
                "title": _first(fields, "title"),
                "platform_id": _first(fields, "platform_id"),
                "source_name": _first(fields, "source_name_ch1"),
                "organism": _first(fields, "organism_ch1"),
                "molecule": _first(fields, "molecule_ch1"),
                "modality": _modality(series_fields, fields),
                "characteristics_json": json.dumps(characteristics, sort_keys=True),
                "supplementary_file_count": len(
                    _supplementary_files(
                        series_accession,
                        "sample",
                        sample_accession,
                        fields,
                    )
                ),
                "relation_count": len(_relations(sample_accession, fields)),
            }
        )
        file_rows.extend(
            _supplementary_files(
                series_accession,
                "sample",
                sample_accession,
                fields,
            )
        )
        relation_rows.extend(_relations(sample_accession, fields))

    file_rows.extend(
        _supplementary_files(
            series_accession,
            "series",
            series_accession,
            series_fields,
        )
    )

    return GeoInventory(
        series=series,
        samples=pd.DataFrame(sample_rows),
        supplementary_files=pd.DataFrame(
            file_rows,
            columns=SUPPLEMENTARY_FILE_COLUMNS,
        ),
        relations=pd.DataFrame(
            relation_rows,
            columns=RELATION_COLUMNS,
        ),
    )


def parse_geo_soft(records: dict[str, str]) -> GeoInventory:
    """Parse multiple GEO SOFT records and concatenate their tables."""
    inventories = [parse_soft_record(text) for text in records.values()]

    return GeoInventory(
        series=pd.concat([inventory.series for inventory in inventories], ignore_index=True),
        samples=pd.concat([inventory.samples for inventory in inventories], ignore_index=True),
        supplementary_files=pd.concat(
            [inventory.supplementary_files for inventory in inventories],
            ignore_index=True,
        ),
        relations=pd.concat([inventory.relations for inventory in inventories], ignore_index=True),
    )


def write_geo_inventory(inventory: GeoInventory, out_dir: Path, prefix: str = "geo") -> None:
    """Write GEO inventory tables to TSV files."""
    out_dir.mkdir(parents=True, exist_ok=True)

    inventory.series.to_csv(out_dir / f"{prefix}_series.tsv", sep="\t", index=False)
    inventory.samples.to_csv(out_dir / f"{prefix}_samples.tsv", sep="\t", index=False)
    inventory.supplementary_files.to_csv(
        out_dir / f"{prefix}_supplementary_files.tsv",
        sep="\t",
        index=False,
    )
    inventory.relations.to_csv(out_dir / f"{prefix}_relations.tsv", sep="\t", index=False)

