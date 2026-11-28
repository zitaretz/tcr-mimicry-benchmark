"""Build exact-match tables between cancer and viral TCR references."""

from __future__ import annotations

import hashlib
from collections import defaultdict
from collections.abc import Mapping
from dataclasses import dataclass

import pandas as pd

from tcrmimicry.scoring import edit_distance, edit_similarity, identity_fraction
from tcrmimicry.tcr import normalize_cdr3, normalize_tcr_gene

LS_VIRAL_EXACT_MATCH_COLUMNS = (
    "match_id",
    "sequence_match_level",
    "hla_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
)

LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS = (
    "match_id",
    "sequence_match_level",
    "hla_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_peptide",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

LS_VIRAL_NEGATIVE_CONTROL_COLUMNS = (
    "control_id",
    "control_type",
    "sample_rank",
    "random_seed",
    "hla_match",
    "cdr3b_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_peptide",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

LS_VIRAL_NEIGHBOR_COLUMNS = (
    "neighbor_id",
    "neighbor_rank",
    "hla_match",
    "cdr3b_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_peptide",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "cdr3b_length_delta",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS = (
    "neighbor_id",
    "neighbor_rank",
    "hla_match",
    "cdr3b_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_recurrent_id",
    "ls_clonotype_id",
    "ls_epitope",
    "ls_peptide",
    "ls_sample_id",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_peptide",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "cdr3b_length_delta",
    "cdr3b_edit_distance",
    "cdr3b_edit_similarity",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

LS_VIRAL_BENCHMARK_COLUMNS = (
    "example_id",
    "label",
    "example_type",
    "sequence_match_level",
    "sample_rank",
    "random_seed",
    "hla_match",
    "cdr3b_match",
    "cdr3a_match",
    "trav_match",
    "traj_match",
    "trbv_match",
    "trbj_match",
    "ls_clone_id",
    "ls_epitope",
    "ls_peptide",
    "ls_epitope_source",
    "ls_hla",
    "ls_cdr3a",
    "ls_trav",
    "ls_traj",
    "ls_cdr3b",
    "ls_trbv",
    "ls_trbj",
    "viral_source_db",
    "viral_source_record",
    "viral_complex_id",
    "viral_epitope",
    "viral_peptide",
    "viral_epitope_source",
    "viral_antigen_species",
    "viral_hla",
    "viral_mhc_a",
    "viral_mhc_b",
    "viral_cdr3a",
    "viral_trav",
    "viral_traj",
    "viral_cdr3b",
    "viral_trbv",
    "viral_trbj",
    "viral_vdjdb_score",
    "viral_reference",
    "peptide_same_length",
    "peptide_length_delta",
    "peptide_identity",
    "peptide_edit_distance",
    "peptide_edit_similarity",
)

CDR3_COLUMNS = ("cdr3a", "cdr3b")
TCR_GENE_COLUMNS = ("trav", "traj", "trbv", "trbj")


@dataclass(frozen=True)
class _Cdr3bDeleteLookup:
    rows_by_sequence: dict[str, pd.DataFrame]
    sequences_by_delete: dict[str, set[str]]


def build_ls_viral_exact_matches(
    ls_manifest: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
) -> pd.DataFrame:
    """Find exact CDR3-beta matches between LS validated TCRs and viral TCRs."""
    ls = _prepare_ls_manifest(ls_manifest)
    viral = _prepare_viral_tcrs(viral_tcrs)
    merged = ls.merge(viral, on="match_cdr3b", how="inner")

    if merged.empty:
        return pd.DataFrame(columns=LS_VIRAL_EXACT_MATCH_COLUMNS)

    rows = []
    for row in merged.to_dict("records"):
        cdr3a_match = _shared_match(row["ls_cdr3a"], row["viral_cdr3a"])
        sequence_match_level = "paired_cdr3" if cdr3a_match else "cdr3b"
        match_id = _match_id(
            row["ls_clone_id"],
            row["viral_source_record"],
            sequence_match_level,
        )

        rows.append(
            {
                "match_id": match_id,
                "sequence_match_level": sequence_match_level,
                "hla_match": _shared_match(row["ls_hla"], row["viral_hla"]),
                "cdr3a_match": cdr3a_match,
                "trav_match": _shared_match(row["ls_trav"], row["viral_trav"]),
                "traj_match": _shared_match(row["ls_traj"], row["viral_traj"]),
                "trbv_match": _shared_match(row["ls_trbv"], row["viral_trbv"]),
                "trbj_match": _shared_match(row["ls_trbj"], row["viral_trbj"]),
                "ls_clone_id": row["ls_clone_id"],
                "ls_epitope": row["ls_epitope"],
                "ls_epitope_source": row["ls_epitope_source"],
                "ls_hla": row["ls_hla"],
                "ls_cdr3a": row["ls_cdr3a"],
                "ls_trav": row["ls_trav"],
                "ls_traj": row["ls_traj"],
                "ls_cdr3b": row["ls_cdr3b"],
                "ls_trbv": row["ls_trbv"],
                "ls_trbj": row["ls_trbj"],
                "viral_source_db": row["viral_source_db"],
                "viral_source_record": row["viral_source_record"],
                "viral_complex_id": row["viral_complex_id"],
                "viral_epitope": row["viral_epitope"],
                "viral_epitope_source": row["viral_epitope_source"],
                "viral_antigen_species": row["viral_antigen_species"],
                "viral_hla": row["viral_hla"],
                "viral_mhc_a": row["viral_mhc_a"],
                "viral_mhc_b": row["viral_mhc_b"],
                "viral_cdr3a": row["viral_cdr3a"],
                "viral_trav": row["viral_trav"],
                "viral_traj": row["viral_traj"],
                "viral_cdr3b": row["viral_cdr3b"],
                "viral_trbv": row["viral_trbv"],
                "viral_trbj": row["viral_trbj"],
                "viral_vdjdb_score": row["viral_vdjdb_score"],
                "viral_reference": row["viral_reference"],
            }
        )

    return (
        pd.DataFrame(rows, columns=LS_VIRAL_EXACT_MATCH_COLUMNS)
        .sort_values(["ls_clone_id", "viral_antigen_species", "viral_epitope"])
        .reset_index(drop=True)
    )


def build_ls_viral_peptide_similarity(
    exact_matches: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
) -> pd.DataFrame:
    """Score LS and viral peptide similarity for exact TCR reuse events."""
    if exact_matches.empty:
        return pd.DataFrame(columns=LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS)

    peptide_by_epitope = _peptide_by_epitope(ls_epitopes)

    rows = []
    for row in exact_matches.to_dict("records"):
        ls_peptide = _ls_peptide(row, peptide_by_epitope)
        viral_peptide = _clean_peptide(row["viral_epitope"])
        if not viral_peptide:
            raise ValueError(f"No viral peptide found for match: {row['match_id']!r}")

        peptide_same_length = len(ls_peptide) == len(viral_peptide)
        row_out = {column: row[column] for column in LS_VIRAL_EXACT_MATCH_COLUMNS}
        row_out.update(
            {
                "ls_peptide": ls_peptide,
                "viral_peptide": viral_peptide,
                "peptide_same_length": peptide_same_length,
                "peptide_length_delta": len(viral_peptide) - len(ls_peptide),
                "peptide_identity": (
                    identity_fraction(ls_peptide, viral_peptide)
                    if peptide_same_length
                    else None
                ),
                "peptide_edit_distance": edit_distance(ls_peptide, viral_peptide),
                "peptide_edit_similarity": edit_similarity(ls_peptide, viral_peptide),
            }
        )
        rows.append(row_out)

    return pd.DataFrame(rows, columns=LS_VIRAL_PEPTIDE_SIMILARITY_COLUMNS)


def build_ls_viral_negative_controls(
    ls_manifest: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
    controls_per_clone: int = 100,
    random_state: int = 13,
) -> pd.DataFrame:
    """Sample HLA-matched viral TCR controls that do not reuse LS CDR3-beta."""
    if controls_per_clone <= 0:
        raise ValueError("controls_per_clone must be positive.")

    ls = _prepare_ls_manifest(ls_manifest)
    viral = _prepare_viral_tcrs(viral_tcrs).sort_values("viral_source_record")
    peptide_by_epitope = _peptide_by_epitope(ls_epitopes)

    rows = []
    for ls_row in ls.to_dict("records"):
        candidates = viral.loc[
            viral["viral_hla"].eq(ls_row["ls_hla"])
            & viral["viral_cdr3b"].ne(ls_row["ls_cdr3b"])
        ]
        sample_size = min(controls_per_clone, len(candidates))
        if sample_size == 0:
            continue

        sample_seed = _stable_seed(random_state, ls_row["ls_clone_id"])
        sampled = candidates.sample(n=sample_size, random_state=sample_seed)
        ls_peptide = _ls_peptide(ls_row, peptide_by_epitope)

        for sample_rank, viral_row in enumerate(sampled.to_dict("records"), start=1):
            rows.append(
                _negative_control_row(
                    ls_row,
                    viral_row,
                    ls_peptide=ls_peptide,
                    sample_rank=sample_rank,
                    random_seed=random_state,
                )
            )

    if not rows:
        return pd.DataFrame(columns=LS_VIRAL_NEGATIVE_CONTROL_COLUMNS)

    return pd.DataFrame(rows, columns=LS_VIRAL_NEGATIVE_CONTROL_COLUMNS)


def build_ls_viral_neighbors(
    ls_manifest: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
    neighbors_per_clone: int = 25,
) -> pd.DataFrame:
    """Find the closest HLA-matched non-identical viral CDR3-beta neighbors."""
    if neighbors_per_clone <= 0:
        raise ValueError("neighbors_per_clone must be positive.")

    ls = _prepare_ls_manifest(ls_manifest)
    viral = _prepare_viral_tcrs(viral_tcrs)
    peptide_by_epitope = _peptide_by_epitope(ls_epitopes)

    rows = []
    for ls_row in ls.to_dict("records"):
        candidates = viral.loc[
            viral["viral_hla"].eq(ls_row["ls_hla"])
            & viral["viral_cdr3b"].ne(ls_row["ls_cdr3b"])
        ].copy()
        if candidates.empty:
            continue

        ls_cdr3b = str(ls_row["ls_cdr3b"])
        ls_peptide = _ls_peptide(ls_row, peptide_by_epitope)
        cdr3b_scores = _cdr3b_neighbor_scores(ls_cdr3b, candidates["viral_cdr3b"])
        candidate_scores = candidates["viral_cdr3b"].map(cdr3b_scores)
        candidates["cdr3b_edit_distance"] = [
            score[0] for score in candidate_scores
        ]
        candidates["cdr3b_edit_similarity"] = [
            score[1] for score in candidate_scores
        ]
        candidates["cdr3b_length_delta"] = (
            candidates["viral_cdr3b"].str.len() - len(ls_cdr3b)
        )
        candidates["abs_cdr3b_length_delta"] = candidates[
            "cdr3b_length_delta"
        ].abs()
        candidates["vdjdb_score_sort"] = pd.to_numeric(
            candidates["viral_vdjdb_score"],
            errors="coerce",
        ).fillna(-1)

        nearest = (
            candidates.sort_values(
                [
                    "cdr3b_edit_distance",
                    "abs_cdr3b_length_delta",
                    "vdjdb_score_sort",
                    "viral_antigen_species",
                    "viral_epitope",
                    "viral_source_record",
                ],
                ascending=[True, True, False, True, True, True],
            )
            .head(neighbors_per_clone)
            .reset_index(drop=True)
        )
        for neighbor_rank, viral_row in enumerate(
            nearest.to_dict("records"),
            start=1,
        ):
            rows.append(
                _neighbor_row(
                    ls_row,
                    viral_row,
                    ls_peptide=ls_peptide,
                    neighbor_rank=neighbor_rank,
                )
            )

    if not rows:
        return pd.DataFrame(columns=LS_VIRAL_NEIGHBOR_COLUMNS)

    return pd.DataFrame(rows, columns=LS_VIRAL_NEIGHBOR_COLUMNS)


def build_ls_recurrent_viral_neighbors(
    recurrent_clonotypes: pd.DataFrame,
    viral_tcrs: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
    max_cdr3b_edit_distance: int = 2,
    neighbors_per_clonotype: int = 25,
) -> pd.DataFrame:
    """Find exact and close viral CDR3-beta neighbors for recurrent LS clonotypes."""
    if max_cdr3b_edit_distance < 0:
        raise ValueError("max_cdr3b_edit_distance must be nonnegative.")
    if neighbors_per_clonotype <= 0:
        raise ValueError("neighbors_per_clonotype must be positive.")

    recurrent = _prepare_recurrent_clonotypes(recurrent_clonotypes, ls_epitopes)
    viral = _prepare_viral_tcrs(viral_tcrs)
    if recurrent.empty or viral.empty:
        return pd.DataFrame(columns=LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)

    recurrent_hlas = set(recurrent["ls_hla"])
    viral = viral.loc[viral["viral_hla"].isin(recurrent_hlas)]
    if viral.empty:
        return pd.DataFrame(columns=LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)

    lookups = {
        hla: _build_cdr3b_delete_lookup(group, max_cdr3b_edit_distance)
        for hla, group in viral.groupby("viral_hla", dropna=False)
    }

    rows = []
    neighbor_cache: dict[tuple[str, str], list[dict[str, object]]] = {}
    for ls_row in recurrent.to_dict("records"):
        key = (ls_row["ls_hla"], ls_row["ls_cdr3b"])
        if key not in neighbor_cache:
            lookup = lookups.get(ls_row["ls_hla"])
            neighbor_cache[key] = (
                _nearest_cdr3b_neighbors(
                    str(ls_row["ls_cdr3b"]),
                    lookup,
                    max_cdr3b_edit_distance,
                    neighbors_per_clonotype,
                )
                if lookup is not None
                else []
            )

        for neighbor_rank, viral_row in enumerate(neighbor_cache[key], start=1):
            rows.append(
                _recurrent_neighbor_row(
                    ls_row,
                    viral_row,
                    neighbor_rank=neighbor_rank,
                )
            )

    if not rows:
        return pd.DataFrame(columns=LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)

    return pd.DataFrame(rows, columns=LS_RECURRENT_VIRAL_NEIGHBOR_COLUMNS)


def build_ls_viral_benchmark(
    positive_matches: pd.DataFrame,
    negative_controls: pd.DataFrame,
) -> pd.DataFrame:
    """Stack exact TCR-reuse hits and viral controls into a labeled benchmark."""
    positives = [
        _benchmark_row(row, label=1, example_type="exact_cdr3b_reuse")
        for row in positive_matches.to_dict("records")
    ]
    negatives = [
        _benchmark_row(row, label=0, example_type=_text(row["control_type"]))
        for row in negative_controls.to_dict("records")
    ]

    rows = positives + negatives
    if not rows:
        return pd.DataFrame(columns=LS_VIRAL_BENCHMARK_COLUMNS)

    return (
        pd.DataFrame(rows, columns=LS_VIRAL_BENCHMARK_COLUMNS)
        .sort_values(["label", "ls_clone_id", "viral_source_record"], ascending=[False, True, True])
        .reset_index(drop=True)
    )


def _prepare_ls_manifest(df: pd.DataFrame) -> pd.DataFrame:
    ls = df.copy()
    _normalize_tcr_columns(ls)
    ls["match_cdr3b"] = ls["cdr3b"]

    return (
        ls.loc[ls["match_cdr3b"].ne("")]
        .rename(
            columns={
                "clone_id": "ls_clone_id",
                "epitope": "ls_epitope",
                "epitope_source": "ls_epitope_source",
                "hla": "ls_hla",
                "cdr3a": "ls_cdr3a",
                "trav": "ls_trav",
                "traj": "ls_traj",
                "cdr3b": "ls_cdr3b",
                "trbv": "ls_trbv",
                "trbj": "ls_trbj",
            }
        )
        .loc[
            :,
            [
                "match_cdr3b",
                "ls_clone_id",
                "ls_epitope",
                "ls_epitope_source",
                "ls_hla",
                "ls_cdr3a",
                "ls_trav",
                "ls_traj",
                "ls_cdr3b",
                "ls_trbv",
                "ls_trbj",
            ],
        ]
    )


def _prepare_viral_tcrs(df: pd.DataFrame) -> pd.DataFrame:
    viral = df.copy()
    _normalize_tcr_columns(viral)
    viral["match_cdr3b"] = viral["cdr3b"]

    return (
        viral.loc[viral["match_cdr3b"].ne("")]
        .rename(
            columns={
                "source_db": "viral_source_db",
                "source_record": "viral_source_record",
                "complex_id": "viral_complex_id",
                "epitope": "viral_epitope",
                "epitope_source": "viral_epitope_source",
                "antigen_species": "viral_antigen_species",
                "hla": "viral_hla",
                "mhc_a": "viral_mhc_a",
                "mhc_b": "viral_mhc_b",
                "cdr3a": "viral_cdr3a",
                "trav": "viral_trav",
                "traj": "viral_traj",
                "cdr3b": "viral_cdr3b",
                "trbv": "viral_trbv",
                "trbj": "viral_trbj",
                "vdjdb_score": "viral_vdjdb_score",
                "reference": "viral_reference",
            }
        )
        .loc[
            :,
            [
                "match_cdr3b",
                "viral_source_db",
                "viral_source_record",
                "viral_complex_id",
                "viral_epitope",
                "viral_epitope_source",
                "viral_antigen_species",
                "viral_hla",
                "viral_mhc_a",
                "viral_mhc_b",
                "viral_cdr3a",
                "viral_trav",
                "viral_traj",
                "viral_cdr3b",
                "viral_trbv",
                "viral_trbj",
                "viral_vdjdb_score",
                "viral_reference",
            ],
        ]
    )


def _prepare_recurrent_clonotypes(
    recurrent_clonotypes: pd.DataFrame,
    ls_epitopes: pd.DataFrame,
) -> pd.DataFrame:
    recurrent = recurrent_clonotypes.copy()
    _normalize_tcr_columns(recurrent)
    hla_by_epitope = dict(zip(ls_epitopes["epitope_id"].map(_text), ls_epitopes["hla"]))
    peptide_by_epitope = _peptide_by_epitope(ls_epitopes)

    recurrent["ls_recurrent_id"] = [
        recurrent_clonotype_row_id(row) for row in recurrent.to_dict("records")
    ]
    recurrent["ls_hla"] = recurrent["epitope_id"].map(hla_by_epitope).fillna("")
    recurrent["ls_peptide"] = recurrent["epitope_id"].map(peptide_by_epitope).fillna("")

    return (
        recurrent.loc[
            recurrent["cdr3b"].ne("")
            & recurrent["ls_hla"].map(_text).ne("")
            & recurrent["ls_peptide"].map(_text).ne("")
        ]
        .rename(
            columns={
                "clonotype_id": "ls_clonotype_id",
                "epitope_id": "ls_epitope",
                "sample_id": "ls_sample_id",
                "cdr3a": "ls_cdr3a",
                "trav": "ls_trav",
                "traj": "ls_traj",
                "cdr3b": "ls_cdr3b",
                "trbv": "ls_trbv",
                "trbj": "ls_trbj",
            }
        )
        .loc[
            :,
            [
                "ls_recurrent_id",
                "ls_clonotype_id",
                "ls_epitope",
                "ls_peptide",
                "ls_sample_id",
                "ls_hla",
                "ls_cdr3a",
                "ls_trav",
                "ls_traj",
                "ls_cdr3b",
                "ls_trbv",
                "ls_trbj",
            ],
        ]
    )


def _negative_control_row(
    ls_row: dict[str, object],
    viral_row: dict[str, object],
    ls_peptide: str,
    sample_rank: int,
    random_seed: int,
) -> dict[str, object]:
    viral_peptide = _clean_peptide(viral_row["viral_epitope"])
    if not viral_peptide:
        raise ValueError(
            f"No viral peptide found for control: {viral_row['viral_source_record']!r}"
        )

    cdr3b_match = _shared_match(ls_row["ls_cdr3b"], viral_row["viral_cdr3b"])

    return {
        "control_id": _control_id(
            ls_row["ls_clone_id"],
            viral_row["viral_source_record"],
            str(random_seed),
        ),
        "control_type": "hla_matched_cdr3b_mismatched",
        "sample_rank": sample_rank,
        "random_seed": random_seed,
        "hla_match": _shared_match(ls_row["ls_hla"], viral_row["viral_hla"]),
        "cdr3b_match": cdr3b_match,
        "cdr3a_match": _shared_match(ls_row["ls_cdr3a"], viral_row["viral_cdr3a"]),
        "trav_match": _shared_match(ls_row["ls_trav"], viral_row["viral_trav"]),
        "traj_match": _shared_match(ls_row["ls_traj"], viral_row["viral_traj"]),
        "trbv_match": _shared_match(ls_row["ls_trbv"], viral_row["viral_trbv"]),
        "trbj_match": _shared_match(ls_row["ls_trbj"], viral_row["viral_trbj"]),
        "ls_clone_id": ls_row["ls_clone_id"],
        "ls_epitope": ls_row["ls_epitope"],
        "ls_peptide": ls_peptide,
        "ls_epitope_source": ls_row["ls_epitope_source"],
        "ls_hla": ls_row["ls_hla"],
        "ls_cdr3a": ls_row["ls_cdr3a"],
        "ls_trav": ls_row["ls_trav"],
        "ls_traj": ls_row["ls_traj"],
        "ls_cdr3b": ls_row["ls_cdr3b"],
        "ls_trbv": ls_row["ls_trbv"],
        "ls_trbj": ls_row["ls_trbj"],
        "viral_source_db": viral_row["viral_source_db"],
        "viral_source_record": viral_row["viral_source_record"],
        "viral_complex_id": viral_row["viral_complex_id"],
        "viral_epitope": viral_row["viral_epitope"],
        "viral_peptide": viral_peptide,
        "viral_epitope_source": viral_row["viral_epitope_source"],
        "viral_antigen_species": viral_row["viral_antigen_species"],
        "viral_hla": viral_row["viral_hla"],
        "viral_mhc_a": viral_row["viral_mhc_a"],
        "viral_mhc_b": viral_row["viral_mhc_b"],
        "viral_cdr3a": viral_row["viral_cdr3a"],
        "viral_trav": viral_row["viral_trav"],
        "viral_traj": viral_row["viral_traj"],
        "viral_cdr3b": viral_row["viral_cdr3b"],
        "viral_trbv": viral_row["viral_trbv"],
        "viral_trbj": viral_row["viral_trbj"],
        "viral_vdjdb_score": viral_row["viral_vdjdb_score"],
        "viral_reference": viral_row["viral_reference"],
        **_peptide_scores(ls_peptide, viral_peptide),
    }


def _neighbor_row(
    ls_row: dict[str, object],
    viral_row: dict[str, object],
    ls_peptide: str,
    neighbor_rank: int,
) -> dict[str, object]:
    viral_peptide = _clean_peptide(viral_row["viral_epitope"])
    if not viral_peptide:
        raise ValueError(
            f"No viral peptide found for neighbor: {viral_row['viral_source_record']!r}"
        )

    return {
        "neighbor_id": _neighbor_id(
            ls_row["ls_clone_id"],
            viral_row["viral_source_record"],
        ),
        "neighbor_rank": neighbor_rank,
        "hla_match": _shared_match(ls_row["ls_hla"], viral_row["viral_hla"]),
        "cdr3b_match": _shared_match(ls_row["ls_cdr3b"], viral_row["viral_cdr3b"]),
        "cdr3a_match": _shared_match(ls_row["ls_cdr3a"], viral_row["viral_cdr3a"]),
        "trav_match": _shared_match(ls_row["ls_trav"], viral_row["viral_trav"]),
        "traj_match": _shared_match(ls_row["ls_traj"], viral_row["viral_traj"]),
        "trbv_match": _shared_match(ls_row["ls_trbv"], viral_row["viral_trbv"]),
        "trbj_match": _shared_match(ls_row["ls_trbj"], viral_row["viral_trbj"]),
        "ls_clone_id": ls_row["ls_clone_id"],
        "ls_epitope": ls_row["ls_epitope"],
        "ls_peptide": ls_peptide,
        "ls_epitope_source": ls_row["ls_epitope_source"],
        "ls_hla": ls_row["ls_hla"],
        "ls_cdr3a": ls_row["ls_cdr3a"],
        "ls_trav": ls_row["ls_trav"],
        "ls_traj": ls_row["ls_traj"],
        "ls_cdr3b": ls_row["ls_cdr3b"],
        "ls_trbv": ls_row["ls_trbv"],
        "ls_trbj": ls_row["ls_trbj"],
        "viral_source_db": viral_row["viral_source_db"],
        "viral_source_record": viral_row["viral_source_record"],
        "viral_complex_id": viral_row["viral_complex_id"],
        "viral_epitope": viral_row["viral_epitope"],
        "viral_peptide": viral_peptide,
        "viral_epitope_source": viral_row["viral_epitope_source"],
        "viral_antigen_species": viral_row["viral_antigen_species"],
        "viral_hla": viral_row["viral_hla"],
        "viral_mhc_a": viral_row["viral_mhc_a"],
        "viral_mhc_b": viral_row["viral_mhc_b"],
        "viral_cdr3a": viral_row["viral_cdr3a"],
        "viral_trav": viral_row["viral_trav"],
        "viral_traj": viral_row["viral_traj"],
        "viral_cdr3b": viral_row["viral_cdr3b"],
        "viral_trbv": viral_row["viral_trbv"],
        "viral_trbj": viral_row["viral_trbj"],
        "viral_vdjdb_score": viral_row["viral_vdjdb_score"],
        "viral_reference": viral_row["viral_reference"],
        "cdr3b_length_delta": viral_row["cdr3b_length_delta"],
        "cdr3b_edit_distance": viral_row["cdr3b_edit_distance"],
        "cdr3b_edit_similarity": viral_row["cdr3b_edit_similarity"],
        **_peptide_scores(ls_peptide, viral_peptide),
    }


def _recurrent_neighbor_row(
    ls_row: dict[str, object],
    viral_row: dict[str, object],
    neighbor_rank: int,
) -> dict[str, object]:
    viral_peptide = _clean_peptide(viral_row["viral_epitope"])
    if not viral_peptide:
        raise ValueError(
            f"No viral peptide found for neighbor: {viral_row['viral_source_record']!r}"
        )

    return {
        "neighbor_id": _recurrent_neighbor_id(
            ls_row["ls_recurrent_id"],
            viral_row["viral_source_record"],
        ),
        "neighbor_rank": neighbor_rank,
        "hla_match": _shared_match(ls_row["ls_hla"], viral_row["viral_hla"]),
        "cdr3b_match": _shared_match(ls_row["ls_cdr3b"], viral_row["viral_cdr3b"]),
        "cdr3a_match": _shared_match(ls_row["ls_cdr3a"], viral_row["viral_cdr3a"]),
        "trav_match": _shared_match(ls_row["ls_trav"], viral_row["viral_trav"]),
        "traj_match": _shared_match(ls_row["ls_traj"], viral_row["viral_traj"]),
        "trbv_match": _shared_match(ls_row["ls_trbv"], viral_row["viral_trbv"]),
        "trbj_match": _shared_match(ls_row["ls_trbj"], viral_row["viral_trbj"]),
        "ls_recurrent_id": ls_row["ls_recurrent_id"],
        "ls_clonotype_id": ls_row["ls_clonotype_id"],
        "ls_epitope": ls_row["ls_epitope"],
        "ls_peptide": ls_row["ls_peptide"],
        "ls_sample_id": ls_row["ls_sample_id"],
        "ls_hla": ls_row["ls_hla"],
        "ls_cdr3a": ls_row["ls_cdr3a"],
        "ls_trav": ls_row["ls_trav"],
        "ls_traj": ls_row["ls_traj"],
        "ls_cdr3b": ls_row["ls_cdr3b"],
        "ls_trbv": ls_row["ls_trbv"],
        "ls_trbj": ls_row["ls_trbj"],
        "viral_source_db": viral_row["viral_source_db"],
        "viral_source_record": viral_row["viral_source_record"],
        "viral_complex_id": viral_row["viral_complex_id"],
        "viral_epitope": viral_row["viral_epitope"],
        "viral_peptide": viral_peptide,
        "viral_epitope_source": viral_row["viral_epitope_source"],
        "viral_antigen_species": viral_row["viral_antigen_species"],
        "viral_hla": viral_row["viral_hla"],
        "viral_mhc_a": viral_row["viral_mhc_a"],
        "viral_mhc_b": viral_row["viral_mhc_b"],
        "viral_cdr3a": viral_row["viral_cdr3a"],
        "viral_trav": viral_row["viral_trav"],
        "viral_traj": viral_row["viral_traj"],
        "viral_cdr3b": viral_row["viral_cdr3b"],
        "viral_trbv": viral_row["viral_trbv"],
        "viral_trbj": viral_row["viral_trbj"],
        "viral_vdjdb_score": viral_row["viral_vdjdb_score"],
        "viral_reference": viral_row["viral_reference"],
        "cdr3b_length_delta": viral_row["cdr3b_length_delta"],
        "cdr3b_edit_distance": viral_row["cdr3b_edit_distance"],
        "cdr3b_edit_similarity": viral_row["cdr3b_edit_similarity"],
        **_peptide_scores(str(ls_row["ls_peptide"]), viral_peptide),
    }


def _benchmark_row(
    row: dict[str, object],
    label: int,
    example_type: str,
) -> dict[str, object]:
    is_positive = label == 1
    example_id = row["match_id"] if is_positive else row["control_id"]

    return {
        "example_id": example_id,
        "label": label,
        "example_type": example_type,
        "sequence_match_level": (
            _text(row["sequence_match_level"]) if is_positive else "cdr3b_mismatch"
        ),
        "sample_rank": "" if is_positive else row["sample_rank"],
        "random_seed": "" if is_positive else row["random_seed"],
        "hla_match": row["hla_match"],
        "cdr3b_match": is_positive,
        "cdr3a_match": row["cdr3a_match"],
        "trav_match": row["trav_match"],
        "traj_match": row["traj_match"],
        "trbv_match": row["trbv_match"],
        "trbj_match": row["trbj_match"],
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "ls_peptide": row["ls_peptide"],
        "ls_epitope_source": row["ls_epitope_source"],
        "ls_hla": row["ls_hla"],
        "ls_cdr3a": row["ls_cdr3a"],
        "ls_trav": row["ls_trav"],
        "ls_traj": row["ls_traj"],
        "ls_cdr3b": row["ls_cdr3b"],
        "ls_trbv": row["ls_trbv"],
        "ls_trbj": row["ls_trbj"],
        "viral_source_db": row["viral_source_db"],
        "viral_source_record": row["viral_source_record"],
        "viral_complex_id": row["viral_complex_id"],
        "viral_epitope": row["viral_epitope"],
        "viral_peptide": row["viral_peptide"],
        "viral_epitope_source": row["viral_epitope_source"],
        "viral_antigen_species": row["viral_antigen_species"],
        "viral_hla": row["viral_hla"],
        "viral_mhc_a": row["viral_mhc_a"],
        "viral_mhc_b": row["viral_mhc_b"],
        "viral_cdr3a": row["viral_cdr3a"],
        "viral_trav": row["viral_trav"],
        "viral_traj": row["viral_traj"],
        "viral_cdr3b": row["viral_cdr3b"],
        "viral_trbv": row["viral_trbv"],
        "viral_trbj": row["viral_trbj"],
        "viral_vdjdb_score": row["viral_vdjdb_score"],
        "viral_reference": row["viral_reference"],
        "peptide_same_length": row["peptide_same_length"],
        "peptide_length_delta": row["peptide_length_delta"],
        "peptide_identity": row["peptide_identity"],
        "peptide_edit_distance": row["peptide_edit_distance"],
        "peptide_edit_similarity": row["peptide_edit_similarity"],
    }


def _peptide_by_epitope(ls_epitopes: pd.DataFrame) -> dict[str, str]:
    return dict(
        zip(
            ls_epitopes["epitope_id"].map(_text),
            ls_epitopes["peptide"].map(_clean_peptide),
        )
    )


def _ls_peptide(row: dict[str, object], peptide_by_epitope: dict[str, str]) -> str:
    ls_peptide = peptide_by_epitope.get(_text(row["ls_epitope"]), "")
    if not ls_peptide:
        raise ValueError(f"No peptide found for LS epitope: {row['ls_epitope']!r}")

    return ls_peptide


def _peptide_scores(ls_peptide: str, viral_peptide: str) -> dict[str, object]:
    peptide_same_length = len(ls_peptide) == len(viral_peptide)

    return {
        "peptide_same_length": peptide_same_length,
        "peptide_length_delta": len(viral_peptide) - len(ls_peptide),
        "peptide_identity": (
            identity_fraction(ls_peptide, viral_peptide) if peptide_same_length else None
        ),
        "peptide_edit_distance": edit_distance(ls_peptide, viral_peptide),
        "peptide_edit_similarity": edit_similarity(ls_peptide, viral_peptide),
    }


def _cdr3b_neighbor_scores(
    ls_cdr3b: str,
    viral_cdr3bs: pd.Series,
) -> dict[str, tuple[int, float]]:
    scores = {}
    for viral_cdr3b in viral_cdr3bs.drop_duplicates():
        distance = edit_distance(ls_cdr3b, viral_cdr3b)
        similarity = 1 - distance / max(len(ls_cdr3b), len(viral_cdr3b))
        scores[viral_cdr3b] = (distance, similarity)

    return scores


def _build_cdr3b_delete_lookup(
    viral: pd.DataFrame,
    max_cdr3b_edit_distance: int,
) -> _Cdr3bDeleteLookup:
    rows_by_sequence = {
        sequence: group.copy()
        for sequence, group in viral.groupby("viral_cdr3b", dropna=False)
    }
    sequences_by_delete: dict[str, set[str]] = defaultdict(set)

    for sequence in rows_by_sequence:
        for deleted in _deletion_variants(sequence, max_cdr3b_edit_distance):
            sequences_by_delete[deleted].add(sequence)

    return _Cdr3bDeleteLookup(
        rows_by_sequence=rows_by_sequence,
        sequences_by_delete=dict(sequences_by_delete),
    )


def _nearest_cdr3b_neighbors(
    ls_cdr3b: str,
    lookup: _Cdr3bDeleteLookup,
    max_cdr3b_edit_distance: int,
    neighbors_per_clonotype: int,
) -> list[dict[str, object]]:
    candidate_sequences: set[str] = set()
    for deleted in _deletion_variants(ls_cdr3b, max_cdr3b_edit_distance):
        candidate_sequences.update(lookup.sequences_by_delete.get(deleted, set()))

    rows = []
    for sequence in candidate_sequences:
        length_delta = len(sequence) - len(ls_cdr3b)
        if abs(length_delta) > max_cdr3b_edit_distance:
            continue

        distance = edit_distance(ls_cdr3b, sequence)
        if distance > max_cdr3b_edit_distance:
            continue

        edit_similarity_score = 1 - distance / max(len(ls_cdr3b), len(sequence))
        for row in lookup.rows_by_sequence[sequence].to_dict("records"):
            rows.append(
                {
                    **row,
                    "cdr3b_length_delta": length_delta,
                    "cdr3b_edit_distance": distance,
                    "cdr3b_edit_similarity": edit_similarity_score,
                }
            )

    return sorted(
        rows,
        key=lambda row: (
            int(row["cdr3b_edit_distance"]),
            abs(int(row["cdr3b_length_delta"])),
            -_sort_score(row["viral_vdjdb_score"]),
            _text(row["viral_antigen_species"]),
            _text(row["viral_epitope"]),
            _text(row["viral_source_record"]),
        ),
    )[:neighbors_per_clonotype]


def _deletion_variants(sequence: str, max_deletions: int) -> set[str]:
    variants = {sequence}
    frontier = {sequence}

    for _ in range(max_deletions):
        frontier = {
            candidate[:index] + candidate[index + 1 :]
            for candidate in frontier
            for index in range(len(candidate))
        }
        variants.update(frontier)

    return variants


def _sort_score(value: object) -> float:
    score = pd.to_numeric(value, errors="coerce")
    return -1.0 if pd.isna(score) else float(score)


def _normalize_tcr_columns(df: pd.DataFrame) -> None:
    for column in CDR3_COLUMNS:
        df[column] = df[column].map(_clean_cdr3)

    for column in TCR_GENE_COLUMNS:
        df[column] = df[column].map(_clean_tcr_gene)

    for column in df.columns.difference((*CDR3_COLUMNS, *TCR_GENE_COLUMNS)):
        df[column] = df[column].map(_text)


def _shared_match(left: str, right: str) -> bool:
    return bool(left and right and left == right)


def _match_id(ls_clone_id: str, viral_source_record: str, sequence_match_level: str) -> str:
    digest = hashlib.sha1(
        f"{ls_clone_id}|{viral_source_record}|{sequence_match_level}".encode()
    ).hexdigest()[:12]
    return f"ls_viral_exact:{digest}"


def _control_id(ls_clone_id: object, viral_source_record: object, random_state: str) -> str:
    digest = hashlib.sha1(
        f"{ls_clone_id}|{viral_source_record}|{random_state}".encode()
    ).hexdigest()[:12]
    return f"ls_viral_control:{digest}"


def _neighbor_id(ls_clone_id: object, viral_source_record: object) -> str:
    digest = hashlib.sha1(
        f"{ls_clone_id}|{viral_source_record}".encode()
    ).hexdigest()[:12]
    return f"ls_viral_neighbor:{digest}"


def _recurrent_neighbor_id(ls_recurrent_id: object, viral_source_record: object) -> str:
    digest = hashlib.sha1(
        f"{ls_recurrent_id}|{viral_source_record}".encode()
    ).hexdigest()[:12]
    return f"ls_recurrent_viral_neighbor:{digest}"


def recurrent_clonotype_row_id(row: Mapping[str, object]) -> str:
    """Return a stable row ID for an epitope-specific recurrent clonotype."""
    fields = (
        "source_workbook",
        "source_sheet",
        "clonotype_id",
        "epitope_id",
        "sample_id",
        "cdr3a",
        "cdr3b",
    )
    values = [
        _clean_cdr3(row.get(field, ""))
        if field in CDR3_COLUMNS
        else _text(row.get(field, ""))
        for field in fields
    ]
    digest = hashlib.sha1(
        "|".join(values).encode()
    ).hexdigest()[:12]
    return f"ls_recurrent:{digest}"


def _stable_seed(random_state: int, value: object) -> int:
    digest = hashlib.sha1(f"{random_state}|{value}".encode()).hexdigest()[:8]
    return int(digest, 16)


def _clean_cdr3(value: object) -> str:
    text = _text(value)
    return normalize_cdr3(text) if text else ""


def _clean_tcr_gene(value: object) -> str:
    text = _text(value)
    return normalize_tcr_gene(text) if text else ""


def _clean_peptide(value: object) -> str:
    return _text(value).upper().replace(" ", "")


def _text(value: object) -> str:
    if pd.isna(value):
        return ""

    return str(value).strip()
