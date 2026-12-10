"""Geometry summaries for Boltz TCR-pMHC structures."""

from __future__ import annotations

import os
import shlex
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
from scipy.linalg import orthogonal_procrustes

os.environ.setdefault(
    "MPLCONFIGDIR",
    str(Path(tempfile.gettempdir()) / "tcr_mimicry_matplotlib"),
)

if TYPE_CHECKING:
    from matplotlib.figure import Figure

COORD_COLUMNS = ["x", "y", "z"]
STRUCTURE_PAIR_GEOMETRY_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "hla",
    "ls_model_input_id",
    "viral_model_input_id",
    "ls_peptide",
    "viral_peptide",
    "ls_cdr3a",
    "viral_cdr3a",
    "cdr3b",
    "ls_cdr3a_start",
    "ls_cdr3a_end",
    "viral_cdr3a_start",
    "viral_cdr3a_end",
    "ls_cdr3b_start",
    "ls_cdr3b_end",
    "viral_cdr3b_start",
    "viral_cdr3b_end",
    "scaffold_ca_pairs",
    "scaffold_ca_rmsd",
    "peptide_ca_pairs",
    "peptide_ca_rmsd",
    "cdr3a_centroid_distance",
    "cdr3b_centroid_distance",
    "cdr3b_ca_pairs",
    "cdr3b_ca_rmsd",
    "ls_structure_confidence",
    "viral_structure_confidence",
    "ls_iptm",
    "viral_iptm",
    "ls_predicted_cif",
    "viral_predicted_cif",
)
STRUCTURE_CONTACT_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "target_context",
    "target_label",
    "hla",
    "model_input_id",
    "peptide",
    "cutoff_angstrom",
    "predicted_cif",
    "tcr_cdr3",
    "tcr_chain",
    "tcr_cdr3_sequence",
    "tcr_residue",
    "tcr_cdr3_position",
    "tcr_comp_id",
    "tcr_atom",
    "peptide_position",
    "peptide_comp_id",
    "peptide_atom",
    "distance",
)
STRUCTURE_CONTACT_OVERLAP_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "hla",
    "cutoff_angstrom",
    "ls_model_input_id",
    "viral_model_input_id",
    "ls_peptide",
    "viral_peptide",
    "ls_contact_count",
    "viral_contact_count",
    "ls_cdr3a_contact_count",
    "viral_cdr3a_contact_count",
    "ls_cdr3b_contact_count",
    "viral_cdr3b_contact_count",
    "ls_cdr3a_peptide_positions",
    "viral_cdr3a_peptide_positions",
    "shared_cdr3a_peptide_positions",
    "ls_only_cdr3a_peptide_positions",
    "viral_only_cdr3a_peptide_positions",
    "cdr3a_peptide_position_jaccard",
    "ls_cdr3b_peptide_positions",
    "viral_cdr3b_peptide_positions",
    "shared_cdr3b_peptide_positions",
    "ls_only_cdr3b_peptide_positions",
    "viral_only_cdr3b_peptide_positions",
    "cdr3b_peptide_position_jaccard",
    "shared_cdr3b_position_pairs",
    "ls_only_cdr3b_position_pairs",
    "viral_only_cdr3b_position_pairs",
    "cdr3b_position_pair_jaccard",
    "any_cdr3_peptide_position_jaccard",
)
STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "structure_context",
    "source_tcr_context",
    "target_pmhc_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "structure_label",
    "peptide",
    "hla",
    "model_input_id",
    "boltz_run_name",
    "structure_confidence",
    "iptm",
    "scaffold_ca_pairs",
    "scaffold_ca_rmsd_to_native_ls",
    "peptide_ca_pairs_to_native_ls",
    "peptide_ca_rmsd_to_native_ls",
    "cdr3b_ca_pairs_to_native_ls",
    "cdr3b_ca_rmsd_to_native_ls",
    "cdr3b_centroid_distance_to_native_ls",
    "peptide_ca_pairs_to_native_viral",
    "peptide_ca_rmsd_to_native_viral",
    "cdr3b_ca_pairs_to_native_viral",
    "cdr3b_ca_rmsd_to_native_viral",
    "cdr3b_centroid_distance_to_native_viral",
    "cdr3a_contact_count",
    "cdr3b_contact_count",
    "cdr3a_peptide_positions",
    "cdr3b_peptide_positions",
    "cdr3b_position_pairs",
    "predicted_cif",
)
STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "structure_context",
    "source_tcr_context",
    "target_pmhc_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "hla",
    "structure_label",
    "native_source_structure_label",
    "native_target_structure_label",
    "model_input_id",
    "peptide",
    "structure_confidence",
    "iptm",
    "cdr3b_ca_rmsd_to_native_source",
    "cdr3b_centroid_distance_to_native_source",
    "peptide_ca_rmsd_to_native_target",
    "cdr3b_contact_count",
    "native_source_cdr3b_contact_count",
    "cdr3b_contact_delta",
    "cdr3b_peptide_positions",
    "native_source_cdr3b_peptide_positions",
    "shared_cdr3b_peptide_positions",
    "cross_only_cdr3b_peptide_positions",
    "native_source_only_cdr3b_peptide_positions",
    "cdr3b_peptide_position_jaccard_to_native_source",
    "shared_cdr3b_position_pairs",
    "cdr3b_position_pair_jaccard_to_native_source",
)
STRUCTURE_DECOY_NULL_COLUMNS = (
    "selection_rank",
    "candidate_id",
    "decoy_kind",
    "observed_structure_context",
    "source_tcr_context",
    "target_pmhc_context",
    "candidate_tier",
    "triage_score",
    "ls_clone_id",
    "ls_epitope",
    "viral_antigen_species",
    "source_tcr_label",
    "hla",
    "observed_model_input_id",
    "observed_cross_dock_completed",
    "observed_cdr3b_peptide_position_jaccard_to_native_source",
    "observed_structure_confidence",
    "decoy_structure_confidence_min",
    "decoy_structure_confidence_median",
    "decoy_structure_confidence_max",
    "observed_structure_confidence_minus_decoy_median",
    "structure_confidence_decoys_ge_observed",
    "empirical_structure_confidence_p_ge",
    "observed_structure_confidence_decoy_percentile",
    "observed_iptm",
    "decoy_iptm_min",
    "decoy_iptm_median",
    "decoy_iptm_max",
    "observed_iptm_minus_decoy_median",
    "iptm_decoys_ge_observed",
    "empirical_iptm_p_ge",
    "observed_iptm_decoy_percentile",
    "decoy_count",
    "completed_decoy_count",
    "decoy_target_candidate_count",
    "decoy_target_pmhc_candidate_ids",
    "decoy_target_pmhc_labels",
    "decoy_peptides",
)
TCR_CDR3_CHAINS = (
    ("cdr3a", "D"),
    ("cdr3b", "E"),
)
NATIVE_CROSS_DOCK_CONTEXT_ORDER = {
    "ls": 0,
    "ls_tcr_on_viral_pmhc": 1,
    "viral_tcr_on_ls_pmhc": 2,
    "viral": 3,
}
NATIVE_CROSS_DOCK_GRID = {
    ("ls", "ls"): (0, 0),
    ("ls", "viral"): (0, 1),
    ("viral", "ls"): (1, 0),
    ("viral", "viral"): (1, 1),
}
DECOY_KIND_OBSERVED_CONTEXT = {
    "ls_tcr_on_decoy_viral_pmhc": "ls_tcr_on_viral_pmhc",
    "viral_tcr_on_decoy_ls_pmhc": "viral_tcr_on_ls_pmhc",
}
DECOY_KIND_ORDER = {
    "ls_tcr_on_decoy_viral_pmhc": 0,
    "viral_tcr_on_decoy_ls_pmhc": 1,
}


def build_structure_pair_geometry(
    boltz_run_summary: pd.DataFrame,
    model_inputs: pd.DataFrame,
) -> pd.DataFrame:
    """Compare every completed LS/viral Boltz pair after pMHC alignment."""
    if boltz_run_summary.empty or model_inputs.empty:
        return pd.DataFrame(columns=STRUCTURE_PAIR_GEOMETRY_COLUMNS)

    rows = []
    model_inputs_by_id = {
        str(row["model_input_id"]): row
        for row in model_inputs.to_dict("records")
    }
    for _, group in boltz_run_summary.groupby("candidate_id", sort=False):
        run_by_context = {
            str(row["target_context"]): row
            for row in group.to_dict("records")
            if _completed_structure_run(row)
        }
        if set(run_by_context) != {"ls", "viral"}:
            continue

        rows.append(
            _structure_pair_geometry_row(
                ls_run=run_by_context["ls"],
                viral_run=run_by_context["viral"],
                model_inputs_by_id=model_inputs_by_id,
            )
        )

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_PAIR_GEOMETRY_COLUMNS)

    return (
        pd.DataFrame(rows, columns=STRUCTURE_PAIR_GEOMETRY_COLUMNS)
        .sort_values("selection_rank")
        .reset_index(drop=True)
    )


def build_structure_contacts(
    boltz_run_summary: pd.DataFrame,
    model_inputs: pd.DataFrame,
    cutoff_angstrom: float = 4.0,
) -> pd.DataFrame:
    """List CDR3-to-peptide atom contacts for completed Boltz structures."""
    if boltz_run_summary.empty or model_inputs.empty:
        return pd.DataFrame(columns=STRUCTURE_CONTACT_COLUMNS)

    rows = []
    model_inputs_by_id = {
        str(row["model_input_id"]): row
        for row in model_inputs.to_dict("records")
    }
    for run in boltz_run_summary.to_dict("records"):
        if not _completed_structure_run(run):
            continue

        model = model_inputs_by_id[str(run["model_input_id"])]
        cdr3_ranges = {
            "cdr3a": _cdr3_range(model["tcr_alpha_variable_sequence"], model["cdr3a"]),
            "cdr3b": _cdr3_range(model["tcr_beta_variable_sequence"], model["cdr3b"]),
        }
        atoms = read_cif_atoms(Path(str(run["predicted_cif"])))

        for cdr3_name, tcr_chain in TCR_CDR3_CHAINS:
            contacts = _cdr3_peptide_contacts(
                atoms,
                tcr_chain=tcr_chain,
                cdr3_name=cdr3_name,
                cdr3_sequence=str(model[cdr3_name]),
                cdr3_range=cdr3_ranges[cdr3_name],
                cutoff_angstrom=cutoff_angstrom,
            )
            rows.extend(
                _structure_contact_row(
                    run=run,
                    contact=contact,
                    cutoff_angstrom=cutoff_angstrom,
                )
                for contact in contacts
            )

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_CONTACT_COLUMNS)

    return (
        pd.DataFrame(rows, columns=STRUCTURE_CONTACT_COLUMNS)
        .sort_values(
            [
                "selection_rank",
                "candidate_id",
                "target_context",
                "tcr_cdr3",
                "tcr_cdr3_position",
                "peptide_position",
                "distance",
            ]
        )
        .reset_index(drop=True)
    )


def build_structure_contact_overlap(
    contacts: pd.DataFrame,
) -> pd.DataFrame:
    """Compare LS and viral CDR3-to-peptide contact footprints."""
    if contacts.empty:
        return pd.DataFrame(columns=STRUCTURE_CONTACT_OVERLAP_COLUMNS)

    rows = []
    for _, group in contacts.groupby("candidate_id", sort=False):
        ls_contacts = group.loc[group["target_context"].eq("ls")]
        viral_contacts = group.loc[group["target_context"].eq("viral")]
        if ls_contacts.empty or viral_contacts.empty:
            continue

        ls_cdr3a = _peptide_positions(ls_contacts, cdr3_name="cdr3a")
        viral_cdr3a = _peptide_positions(viral_contacts, cdr3_name="cdr3a")
        ls_cdr3b = _peptide_positions(ls_contacts, cdr3_name="cdr3b")
        viral_cdr3b = _peptide_positions(viral_contacts, cdr3_name="cdr3b")
        ls_any = _peptide_positions(ls_contacts)
        viral_any = _peptide_positions(viral_contacts)
        ls_cdr3b_pairs = _cdr3_position_pairs(ls_contacts, cdr3_name="cdr3b")
        viral_cdr3b_pairs = _cdr3_position_pairs(viral_contacts, cdr3_name="cdr3b")
        first = ls_contacts.iloc[0]

        rows.append(
            {
                "selection_rank": int(first["selection_rank"]),
                "candidate_id": first["candidate_id"],
                "candidate_tier": first["candidate_tier"],
                "triage_score": int(first["triage_score"]),
                "ls_clone_id": first["ls_clone_id"],
                "ls_epitope": first["ls_epitope"],
                "viral_antigen_species": first["viral_antigen_species"],
                "hla": first["hla"],
                "cutoff_angstrom": float(first["cutoff_angstrom"]),
                "ls_model_input_id": ls_contacts.iloc[0]["model_input_id"],
                "viral_model_input_id": viral_contacts.iloc[0]["model_input_id"],
                "ls_peptide": ls_contacts.iloc[0]["peptide"],
                "viral_peptide": viral_contacts.iloc[0]["peptide"],
                "ls_contact_count": len(ls_contacts),
                "viral_contact_count": len(viral_contacts),
                "ls_cdr3a_contact_count": _contact_count(
                    ls_contacts,
                    cdr3_name="cdr3a",
                ),
                "viral_cdr3a_contact_count": _contact_count(
                    viral_contacts,
                    cdr3_name="cdr3a",
                ),
                "ls_cdr3b_contact_count": _contact_count(
                    ls_contacts,
                    cdr3_name="cdr3b",
                ),
                "viral_cdr3b_contact_count": _contact_count(
                    viral_contacts,
                    cdr3_name="cdr3b",
                ),
                "ls_cdr3a_peptide_positions": _format_positions(ls_cdr3a),
                "viral_cdr3a_peptide_positions": _format_positions(viral_cdr3a),
                "shared_cdr3a_peptide_positions": _format_positions(
                    ls_cdr3a & viral_cdr3a,
                ),
                "ls_only_cdr3a_peptide_positions": _format_positions(
                    ls_cdr3a - viral_cdr3a,
                ),
                "viral_only_cdr3a_peptide_positions": _format_positions(
                    viral_cdr3a - ls_cdr3a,
                ),
                "cdr3a_peptide_position_jaccard": _jaccard(
                    ls_cdr3a,
                    viral_cdr3a,
                ),
                "ls_cdr3b_peptide_positions": _format_positions(ls_cdr3b),
                "viral_cdr3b_peptide_positions": _format_positions(viral_cdr3b),
                "shared_cdr3b_peptide_positions": _format_positions(
                    ls_cdr3b & viral_cdr3b,
                ),
                "ls_only_cdr3b_peptide_positions": _format_positions(
                    ls_cdr3b - viral_cdr3b,
                ),
                "viral_only_cdr3b_peptide_positions": _format_positions(
                    viral_cdr3b - ls_cdr3b,
                ),
                "cdr3b_peptide_position_jaccard": _jaccard(
                    ls_cdr3b,
                    viral_cdr3b,
                ),
                "shared_cdr3b_position_pairs": _format_position_pairs(
                    ls_cdr3b_pairs & viral_cdr3b_pairs,
                ),
                "ls_only_cdr3b_position_pairs": _format_position_pairs(
                    ls_cdr3b_pairs - viral_cdr3b_pairs,
                ),
                "viral_only_cdr3b_position_pairs": _format_position_pairs(
                    viral_cdr3b_pairs - ls_cdr3b_pairs,
                ),
                "cdr3b_position_pair_jaccard": _jaccard(
                    ls_cdr3b_pairs,
                    viral_cdr3b_pairs,
                ),
                "any_cdr3_peptide_position_jaccard": _jaccard(ls_any, viral_any),
            }
        )

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_CONTACT_OVERLAP_COLUMNS)

    return (
        pd.DataFrame(rows, columns=STRUCTURE_CONTACT_OVERLAP_COLUMNS)
        .sort_values("selection_rank")
        .reset_index(drop=True)
    )


def build_native_cross_dock_geometry(
    native_run_summary: pd.DataFrame,
    cross_dock_run_summary: pd.DataFrame,
    native_model_inputs: pd.DataFrame,
    cross_dock_model_inputs: pd.DataFrame,
    contacts: pd.DataFrame,
) -> pd.DataFrame:
    """Compare native and cross-docked TCR-pMHC models in one HLA/B2M frame."""
    if (
        native_run_summary.empty
        or cross_dock_run_summary.empty
        or native_model_inputs.empty
        or cross_dock_model_inputs.empty
    ):
        return pd.DataFrame(columns=STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS)

    native_models_by_id = {
        str(row["model_input_id"]): row
        for row in native_model_inputs.to_dict("records")
    }
    cross_models_by_id = {
        str(row["model_input_id"]): row
        for row in cross_dock_model_inputs.to_dict("records")
    }
    cross_docks_by_candidate = {
        str(candidate_id): group
        for candidate_id, group in cross_dock_run_summary.groupby(
            "candidate_id",
            sort=False,
        )
    }

    rows = []
    for _, native_group in native_run_summary.groupby("candidate_id", sort=False):
        candidate_id = str(native_group.iloc[0]["candidate_id"])
        cross_group = cross_docks_by_candidate.get(candidate_id)
        if cross_group is None:
            continue

        comparison = _native_cross_dock_comparison(
            native_group=native_group,
            cross_group=cross_group,
            native_models_by_id=native_models_by_id,
            cross_models_by_id=cross_models_by_id,
        )
        if comparison is None:
            continue

        rows.extend(
            _native_cross_dock_geometry_row(
                comparison=comparison,
                structure_context=context,
                contacts=contacts,
            )
            for context in NATIVE_CROSS_DOCK_CONTEXT_ORDER
        )

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS)

    return (
        pd.DataFrame(rows, columns=STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS)
        .assign(
            _context_order=lambda df: df["structure_context"].map(
                NATIVE_CROSS_DOCK_CONTEXT_ORDER
            )
        )
        .sort_values(["selection_rank", "candidate_id", "_context_order"])
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def build_native_cross_dock_contact_summary(geometry: pd.DataFrame) -> pd.DataFrame:
    """Summarize how swapped models preserve their native CDR3-beta contacts."""
    if geometry.empty:
        return pd.DataFrame(columns=STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS)

    rows = []
    for _, group in geometry.groupby("candidate_id", sort=False):
        native_by_context = {
            str(row["source_tcr_context"]): row
            for row in group.to_dict("records")
            if row["source_tcr_context"] == row["target_pmhc_context"]
        }
        for cross_dock in group.to_dict("records"):
            if cross_dock["source_tcr_context"] == cross_dock["target_pmhc_context"]:
                continue

            native_source = native_by_context.get(
                str(cross_dock["source_tcr_context"])
            )
            native_target = native_by_context.get(
                str(cross_dock["target_pmhc_context"])
            )
            if native_source is None or native_target is None:
                continue

            rows.append(
                _cross_dock_contact_summary_row(
                    cross_dock,
                    native_source=native_source,
                    native_target=native_target,
                )
            )

    if not rows:
        return pd.DataFrame(columns=STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS)

    return (
        pd.DataFrame(rows, columns=STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS)
        .assign(
            _context_order=lambda df: df["structure_context"].map(
                NATIVE_CROSS_DOCK_CONTEXT_ORDER
            )
        )
        .sort_values(["selection_rank", "candidate_id", "_context_order"])
        .drop(columns="_context_order")
        .reset_index(drop=True)
    )


def build_boltz_decoy_null(
    cross_dock_contact_summary: pd.DataFrame,
    decoy_run_summary: pd.DataFrame,
) -> pd.DataFrame:
    """Compare observed LS/viral cross-docks against matched wrong-pMHC decoys."""
    if decoy_run_summary.empty:
        return pd.DataFrame(columns=STRUCTURE_DECOY_NULL_COLUMNS)

    observed_by_key = {
        (str(row["candidate_id"]), str(row["structure_context"])): row
        for row in cross_dock_contact_summary.to_dict("records")
    }
    rows = [
        _boltz_decoy_null_row(
            group,
            observed=observed_by_key.get(
                (
                    str(group.iloc[0]["source_candidate_id"]),
                    DECOY_KIND_OBSERVED_CONTEXT.get(str(group.iloc[0]["decoy_kind"])),
                )
            ),
        )
        for _, group in decoy_run_summary.groupby(
            ["source_candidate_id", "decoy_kind"],
            sort=False,
        )
    ]

    return (
        pd.DataFrame(rows, columns=STRUCTURE_DECOY_NULL_COLUMNS)
        .assign(_decoy_order=lambda df: df["decoy_kind"].map(DECOY_KIND_ORDER))
        .sort_values(["selection_rank", "_decoy_order", "candidate_id"])
        .drop(columns="_decoy_order")
        .reset_index(drop=True)
    )


def read_cif_atoms(path: Path) -> pd.DataFrame:
    """Read the atom_site table from a Boltz mmCIF/ModelCIF file."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    for index, line in enumerate(lines):
        if line != "loop_":
            continue

        columns = []
        row_start = index + 1
        while row_start < len(lines) and lines[row_start].startswith("_atom_site."):
            columns.append(lines[row_start].split(".", maxsplit=1)[1])
            row_start += 1

        if columns:
            return _parse_atom_site_rows(lines[row_start:], columns)

    raise ValueError(f"Could not find an atom_site loop in {path}")


def plot_structure_pair_overlay(
    geometry_row: pd.Series | dict[str, object],
) -> Figure:
    """Plot a pMHC-aligned overlay for one completed LS/viral pair."""
    _use_matplotlib_agg()

    row = dict(geometry_row)
    ls_atoms = read_cif_atoms(Path(str(row["ls_predicted_cif"])))
    viral_atoms = _align_atoms_to_fixed(
        fixed=ls_atoms,
        mobile=read_cif_atoms(Path(str(row["viral_predicted_cif"]))),
    )[0]

    import matplotlib.pyplot as plt

    figure = plt.figure(figsize=(10, 5), layout="constrained")
    axis_3d = figure.add_subplot(1, 2, 1, projection="3d")
    axis_zoom = figure.add_subplot(1, 2, 2)

    _plot_3d_overlay(axis_3d, ls_atoms, viral_atoms, row)
    _plot_projected_zoom(axis_zoom, ls_atoms, viral_atoms, row)

    figure.suptitle(
        f"{row['ls_epitope']} vs {row['viral_antigen_species']} "
        f"TCR-pMHC overlay",
        fontsize=12,
        fontweight="bold",
    )
    return figure


def plot_structure_contact_footprint(
    overlap_row: pd.Series | dict[str, object],
    contacts: pd.DataFrame,
) -> Figure:
    """Plot CDR3-to-peptide contact footprints for one completed pair."""
    _use_matplotlib_agg()

    row = dict(overlap_row)
    candidate_contacts = contacts.loc[
        contacts["candidate_id"].eq(row["candidate_id"])
    ]

    import matplotlib.pyplot as plt

    figure = plt.figure(figsize=(11, 5.7), layout="constrained")
    axis_heatmap = figure.add_subplot(1, 2, 1)
    axis_pairs = figure.add_subplot(1, 2, 2)

    _plot_contact_position_heatmap(axis_heatmap, row, candidate_contacts)
    _plot_cdr3b_position_pairs(axis_pairs, row, candidate_contacts)

    figure.suptitle(
        f"{row['ls_epitope']} vs {row['viral_antigen_species']} "
        f"CDR3-peptide contacts",
        fontsize=12,
        fontweight="bold",
    )
    return figure


def save_structure_contact_footprint(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save a Boltz CDR3-to-peptide contact footprint figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight")
    return out


def plot_boltz_decoy_null(decoy_null: pd.DataFrame) -> Figure:
    """Plot observed cross-dock ipTM against matched wrong-pMHC decoys."""
    _use_matplotlib_agg()

    if decoy_null.empty:
        raise ValueError("Cannot plot an empty Boltz decoy-null table")

    plot_df = decoy_null.sort_values(
        ["selection_rank", "decoy_kind"],
        ascending=[False, False],
    ).reset_index(drop=True)
    labels = [_decoy_null_label(row) for row in plot_df.to_dict("records")]

    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    figure_height = max(5.5, 0.38 * len(plot_df) + 1.8)
    figure, axis = plt.subplots(figsize=(8.6, figure_height), layout="constrained")
    y_positions = np.arange(len(plot_df))

    axis.hlines(
        y_positions,
        plot_df["decoy_iptm_min"].astype(float),
        plot_df["decoy_iptm_max"].astype(float),
        color="#a6a6a6",
        linewidth=2.4,
        alpha=0.9,
        label="wrong-pMHC decoy range",
    )
    axis.scatter(
        plot_df["decoy_iptm_median"].astype(float),
        y_positions,
        s=36,
        color="#737373",
        zorder=3,
        label="wrong-pMHC median",
    )

    observed = plot_df.loc[plot_df["observed_cross_dock_completed"].map(_bool)]
    if not observed.empty:
        observed_y = observed.index.to_numpy()
        axis.scatter(
            observed["observed_iptm"].astype(float),
            observed_y,
            s=58,
            marker="D",
            color=[
                _decoy_null_observed_color(row)
                for row in observed.to_dict("records")
            ],
            edgecolor="white",
            linewidth=0.7,
            zorder=4,
            label="observed LS/viral cross-dock",
        )

    axis.set_yticks(y_positions, labels=labels)
    axis.set_xlabel("Boltz ipTM")
    axis.set_title(
        "Observed cross-docks versus matched wrong-pMHC decoys",
        pad=12,
        weight="bold",
    )
    axis.grid(axis="x", alpha=0.22, linewidth=0.8)
    axis.set_axisbelow(True)

    for spine in ("top", "right", "left"):
        axis.spines[spine].set_visible(False)

    min_x = float(plot_df["decoy_iptm_min"].min())
    observed_max = pd.to_numeric(
        plot_df["observed_iptm"],
        errors="coerce",
    ).max()
    max_x = float(max(plot_df["decoy_iptm_max"].max(), observed_max))
    axis.set_xlim(max(0, min_x - 0.03), min(1.0, max_x + 0.03))

    axis.legend(
        handles=[
            Line2D([0], [0], color="#a6a6a6", linewidth=2.4, label="decoy min-max"),
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                markerfacecolor="#737373",
                markeredgecolor="#737373",
                label="decoy median",
            ),
            Line2D(
                [0],
                [0],
                marker="D",
                linestyle="",
                markerfacecolor="#238b45",
                markeredgecolor="white",
                label="observed beats decoys",
            ),
            Line2D(
                [0],
                [0],
                marker="D",
                linestyle="",
                markerfacecolor="#cb181d",
                markeredgecolor="white",
                label="decoy >= observed",
            ),
        ],
        loc="upper left",
        bbox_to_anchor=(0, -0.08),
        frameon=False,
        ncol=2,
        fontsize=8,
    )

    return figure


def plot_native_cross_dock_contact_grid(
    geometry: pd.DataFrame,
    contacts: pd.DataFrame,
) -> Figure:
    """Plot native and cross-docked CDR3-to-peptide contacts in a 2x2 grid."""
    _use_matplotlib_agg()

    if geometry.empty:
        raise ValueError("Cannot plot an empty native/cross-dock geometry table")

    candidate_id = geometry.iloc[0]["candidate_id"]
    plot_geometry = geometry.loc[geometry["candidate_id"].eq(candidate_id)]
    plot_contacts = contacts.loc[contacts["candidate_id"].eq(candidate_id)]
    max_peptide_length = int(plot_geometry["peptide"].map(len).max())
    vmax = max(1, _max_contact_count(plot_contacts))

    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        2,
        2,
        figsize=(10.5, 6.2),
        layout="constrained",
        sharex=True,
        sharey=True,
    )
    image = None
    for axis in axes.ravel():
        axis.set_visible(False)

    for row in plot_geometry.to_dict("records"):
        position = NATIVE_CROSS_DOCK_GRID[
            (row["source_tcr_context"], row["target_pmhc_context"])
        ]
        axis = axes[position]
        axis.set_visible(True)
        image = _plot_single_contact_heatmap(
            axis=axis,
            row=row,
            contacts=plot_contacts.loc[
                plot_contacts["model_input_id"].eq(row["model_input_id"])
            ],
            max_peptide_length=max_peptide_length,
            vmax=vmax,
        )

    if image is not None:
        figure.colorbar(
            image,
            ax=axes.ravel().tolist(),
            shrink=0.74,
            label="atom contacts",
        )

    first = plot_geometry.iloc[0]
    for row_index, source_label in enumerate(
        (f"{first['ls_epitope']} TCR", f"{first['viral_antigen_species']} TCR")
    ):
        axes[row_index, 0].set_ylabel(f"{source_label}\nCDR3 loop")
    for column_index, target_label in enumerate(
        (f"{first['ls_epitope']} pMHC", f"{first['viral_antigen_species']} pMHC")
    ):
        axes[1, column_index].set_xlabel(f"{target_label}\npeptide position")

    figure.suptitle(
        f"{first['ls_epitope']} / {first['viral_antigen_species']} "
        "native and cross-docked contacts",
        fontsize=12,
        fontweight="bold",
    )
    return figure


def plot_native_cross_dock_structural_overlays(
    geometry: pd.DataFrame,
    cross_dock_summary: pd.DataFrame,
    model_inputs: pd.DataFrame,
    max_candidates: int = 3,
) -> Figure:
    """Plot pMHC-aligned peptide and CDR3-beta traces for cross-dock cases."""
    _use_matplotlib_agg()

    if geometry.empty:
        raise ValueError("Cannot plot an empty native/cross-dock geometry table")
    if max_candidates <= 0:
        raise ValueError("max_candidates must be positive")

    plot_candidates = (
        geometry.sort_values(["selection_rank", "candidate_id"])
        .drop_duplicates("candidate_id")
        .head(max_candidates)
    )
    model_inputs_by_id = {
        str(row["model_input_id"]): row
        for row in model_inputs.to_dict("records")
    }
    summary_by_key = {
        (str(row["candidate_id"]), str(row["structure_context"])): row
        for row in cross_dock_summary.to_dict("records")
    }

    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(
        1,
        len(plot_candidates),
        figsize=(4.3 * len(plot_candidates), 3.7),
        layout="constrained",
        squeeze=False,
    )
    for axis, candidate in zip(axes.ravel(), plot_candidates.to_dict("records")):
        candidate_geometry = geometry.loc[
            geometry["candidate_id"].eq(candidate["candidate_id"])
        ]
        _plot_native_cross_dock_structural_overlay(
            axis,
            candidate_geometry,
            model_inputs_by_id,
            summary_by_key,
        )

    figure.suptitle(
        "Deng RNF43 Boltz native and cross-dock structural overlays",
        fontsize=13,
        fontweight="bold",
    )
    return figure


def save_native_cross_dock_contact_grid(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save a native/cross-dock CDR3-to-peptide contact grid."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight")
    return out


def save_boltz_decoy_null_figure(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save a Boltz decoy-null score figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight")
    return out


def save_native_cross_dock_structural_overlays(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save a native/cross-dock structural-overlay figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight")
    return out


def save_structure_pair_overlay(
    figure: Figure,
    out: Path,
    dpi: int = 180,
) -> Path:
    """Save a Boltz pair overlay figure."""
    out.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(out, dpi=dpi, bbox_inches="tight")
    return out


def _structure_pair_geometry_row(
    ls_run: dict[str, object],
    viral_run: dict[str, object],
    model_inputs_by_id: dict[str, dict[str, object]],
) -> dict[str, object]:
    ls_model = model_inputs_by_id[str(ls_run["model_input_id"])]
    viral_model = model_inputs_by_id[str(viral_run["model_input_id"])]
    ls_atoms = read_cif_atoms(Path(str(ls_run["predicted_cif"])))
    viral_atoms, scaffold_rmsd, scaffold_pairs = _align_atoms_to_fixed(
        fixed=ls_atoms,
        mobile=read_cif_atoms(Path(str(viral_run["predicted_cif"]))),
    )

    ls_cdr3a = _cdr3_range(ls_model["tcr_alpha_variable_sequence"], ls_model["cdr3a"])
    viral_cdr3a = _cdr3_range(
        viral_model["tcr_alpha_variable_sequence"],
        viral_model["cdr3a"],
    )
    ls_cdr3b = _cdr3_range(ls_model["tcr_beta_variable_sequence"], ls_model["cdr3b"])
    viral_cdr3b = _cdr3_range(
        viral_model["tcr_beta_variable_sequence"],
        viral_model["cdr3b"],
    )
    peptide_rmsd, peptide_pairs = _chain_ca_rmsd(ls_atoms, viral_atoms, chain="C")
    cdr3b_rmsd, cdr3b_pairs = _range_ca_rmsd(
        ls_atoms,
        viral_atoms,
        chain="E",
        fixed_range=ls_cdr3b,
        mobile_range=viral_cdr3b,
    )

    return {
        "selection_rank": int(ls_run["selection_rank"]),
        "candidate_id": ls_run["candidate_id"],
        "candidate_tier": ls_run["candidate_tier"],
        "triage_score": int(ls_run["triage_score"]),
        "ls_clone_id": ls_run["ls_clone_id"],
        "ls_epitope": ls_run["ls_epitope"],
        "viral_antigen_species": ls_run["viral_antigen_species"],
        "hla": ls_run["hla"],
        "ls_model_input_id": ls_run["model_input_id"],
        "viral_model_input_id": viral_run["model_input_id"],
        "ls_peptide": ls_run["peptide"],
        "viral_peptide": viral_run["peptide"],
        "ls_cdr3a": ls_model["cdr3a"],
        "viral_cdr3a": viral_model["cdr3a"],
        "cdr3b": ls_model["cdr3b"],
        "ls_cdr3a_start": ls_cdr3a[0],
        "ls_cdr3a_end": ls_cdr3a[1],
        "viral_cdr3a_start": viral_cdr3a[0],
        "viral_cdr3a_end": viral_cdr3a[1],
        "ls_cdr3b_start": ls_cdr3b[0],
        "ls_cdr3b_end": ls_cdr3b[1],
        "viral_cdr3b_start": viral_cdr3b[0],
        "viral_cdr3b_end": viral_cdr3b[1],
        "scaffold_ca_pairs": scaffold_pairs,
        "scaffold_ca_rmsd": scaffold_rmsd,
        "peptide_ca_pairs": peptide_pairs,
        "peptide_ca_rmsd": peptide_rmsd,
        "cdr3a_centroid_distance": _centroid_distance(
            _range_ca(ls_atoms, "D", ls_cdr3a),
            _range_ca(viral_atoms, "D", viral_cdr3a),
        ),
        "cdr3b_centroid_distance": _centroid_distance(
            _range_ca(ls_atoms, "E", ls_cdr3b),
            _range_ca(viral_atoms, "E", viral_cdr3b),
        ),
        "cdr3b_ca_pairs": cdr3b_pairs,
        "cdr3b_ca_rmsd": cdr3b_rmsd,
        "ls_structure_confidence": float(ls_run["structure_confidence"]),
        "viral_structure_confidence": float(viral_run["structure_confidence"]),
        "ls_iptm": float(ls_run["iptm"]),
        "viral_iptm": float(viral_run["iptm"]),
        "ls_predicted_cif": ls_run["predicted_cif"],
        "viral_predicted_cif": viral_run["predicted_cif"],
    }


def _native_cross_dock_comparison(
    native_group: pd.DataFrame,
    cross_group: pd.DataFrame,
    native_models_by_id: dict[str, dict[str, object]],
    cross_models_by_id: dict[str, dict[str, object]],
) -> dict[str, dict[str, object]] | None:
    native_runs = {
        str(row["target_context"]): row
        for row in native_group.to_dict("records")
        if _completed_structure_run(row) and row.get("target_context") in {"ls", "viral"}
    }
    cross_runs = {
        str(row["target_context"]): row
        for row in cross_group.to_dict("records")
        if _completed_structure_run(row)
        and row.get("target_context")
        in {"ls_tcr_on_viral_pmhc", "viral_tcr_on_ls_pmhc"}
    }
    if set(native_runs) != {"ls", "viral"} or set(cross_runs) != {
        "ls_tcr_on_viral_pmhc",
        "viral_tcr_on_ls_pmhc",
    }:
        return None

    runs = {**native_runs, **cross_runs}
    models = {
        "ls": native_models_by_id[str(runs["ls"]["model_input_id"])],
        "viral": native_models_by_id[str(runs["viral"]["model_input_id"])],
        "ls_tcr_on_viral_pmhc": cross_models_by_id[
            str(runs["ls_tcr_on_viral_pmhc"]["model_input_id"])
        ],
        "viral_tcr_on_ls_pmhc": cross_models_by_id[
            str(runs["viral_tcr_on_ls_pmhc"]["model_input_id"])
        ],
    }

    reference_atoms = read_cif_atoms(Path(str(runs["ls"]["predicted_cif"])))
    aligned_atoms = {"ls": reference_atoms}
    scaffold_metrics = {
        "ls": (
            0.0,
            len(_ca_by_chain_residue(reference_atoms, chains=("A", "B"))),
        )
    }
    for context in ("ls_tcr_on_viral_pmhc", "viral_tcr_on_ls_pmhc", "viral"):
        aligned, scaffold_rmsd, scaffold_pairs = _align_atoms_to_fixed(
            fixed=reference_atoms,
            mobile=read_cif_atoms(Path(str(runs[context]["predicted_cif"]))),
        )
        aligned_atoms[context] = aligned
        scaffold_metrics[context] = (scaffold_rmsd, scaffold_pairs)

    return {
        "runs": runs,
        "models": models,
        "aligned_atoms": aligned_atoms,
        "scaffold_metrics": scaffold_metrics,
        "cdr3b_ranges": {
            context: _cdr3_range(
                model["tcr_beta_variable_sequence"],
                model["cdr3b"],
            )
            for context, model in models.items()
        },
    }


def _native_cross_dock_geometry_row(
    comparison: dict[str, dict[str, object]],
    structure_context: str,
    contacts: pd.DataFrame,
) -> dict[str, object]:
    run = comparison["runs"][structure_context]
    atoms = comparison["aligned_atoms"][structure_context]
    cdr3b_range = comparison["cdr3b_ranges"][structure_context]
    scaffold_rmsd, scaffold_pairs = comparison["scaffold_metrics"][
        structure_context
    ]
    source_tcr_context, target_pmhc_context = _source_target_contexts(
        structure_context,
    )
    structure_contacts = contacts.loc[
        contacts["model_input_id"].eq(run["model_input_id"])
    ]

    native_ls = _native_cross_dock_reference_metrics(
        fixed=comparison["aligned_atoms"]["ls"],
        mobile=atoms,
        fixed_cdr3b_range=comparison["cdr3b_ranges"]["ls"],
        mobile_cdr3b_range=cdr3b_range,
    )
    native_viral = _native_cross_dock_reference_metrics(
        fixed=comparison["aligned_atoms"]["viral"],
        mobile=atoms,
        fixed_cdr3b_range=comparison["cdr3b_ranges"]["viral"],
        mobile_cdr3b_range=cdr3b_range,
    )

    return {
        "selection_rank": int(run["selection_rank"]),
        "candidate_id": run["candidate_id"],
        "structure_context": structure_context,
        "source_tcr_context": source_tcr_context,
        "target_pmhc_context": target_pmhc_context,
        "candidate_tier": run["candidate_tier"],
        "triage_score": int(run["triage_score"]),
        "ls_clone_id": run["ls_clone_id"],
        "ls_epitope": run["ls_epitope"],
        "viral_antigen_species": run["viral_antigen_species"],
        "structure_label": _structure_context_label(structure_context, run),
        "peptide": run["peptide"],
        "hla": run["hla"],
        "model_input_id": run["model_input_id"],
        "boltz_run_name": run["boltz_run_name"],
        "structure_confidence": float(run["structure_confidence"]),
        "iptm": float(run["iptm"]),
        "scaffold_ca_pairs": scaffold_pairs,
        "scaffold_ca_rmsd_to_native_ls": scaffold_rmsd,
        **{
            f"{column}_to_native_ls": value
            for column, value in native_ls.items()
        },
        **{
            f"{column}_to_native_viral": value
            for column, value in native_viral.items()
        },
        "cdr3a_contact_count": _contact_count(structure_contacts, "cdr3a"),
        "cdr3b_contact_count": _contact_count(structure_contacts, "cdr3b"),
        "cdr3a_peptide_positions": _format_positions(
            _peptide_positions(structure_contacts, "cdr3a")
        ),
        "cdr3b_peptide_positions": _format_positions(
            _peptide_positions(structure_contacts, "cdr3b")
        ),
        "cdr3b_position_pairs": _format_position_pairs(
            _cdr3_position_pairs(structure_contacts, "cdr3b")
        ),
        "predicted_cif": run["predicted_cif"],
    }


def _native_cross_dock_reference_metrics(
    fixed: pd.DataFrame,
    mobile: pd.DataFrame,
    fixed_cdr3b_range: tuple[int, int],
    mobile_cdr3b_range: tuple[int, int],
) -> dict[str, object]:
    peptide_rmsd, peptide_pairs = _chain_ca_rmsd(fixed, mobile, chain="C")
    cdr3b_rmsd, cdr3b_pairs = _range_ca_rmsd(
        fixed,
        mobile,
        chain="E",
        fixed_range=fixed_cdr3b_range,
        mobile_range=mobile_cdr3b_range,
    )

    return {
        "peptide_ca_pairs": peptide_pairs,
        "peptide_ca_rmsd": peptide_rmsd,
        "cdr3b_ca_pairs": cdr3b_pairs,
        "cdr3b_ca_rmsd": cdr3b_rmsd,
        "cdr3b_centroid_distance": _centroid_distance(
            _range_ca(fixed, "E", fixed_cdr3b_range),
            _range_ca(mobile, "E", mobile_cdr3b_range),
        ),
    }


def _source_target_contexts(structure_context: str) -> tuple[str, str]:
    if structure_context == "ls":
        return "ls", "ls"
    if structure_context == "viral":
        return "viral", "viral"
    if structure_context == "ls_tcr_on_viral_pmhc":
        return "ls", "viral"
    if structure_context == "viral_tcr_on_ls_pmhc":
        return "viral", "ls"

    raise ValueError(f"Unknown structure context: {structure_context}")


def _structure_context_label(
    structure_context: str,
    run: dict[str, object],
) -> str:
    if structure_context == "ls":
        return f"native {run['ls_epitope']}"
    if structure_context == "viral":
        return f"native {run['viral_antigen_species']}"

    return str(run["target_label"])


def _cross_dock_contact_summary_row(
    row: dict[str, object],
    native_source: dict[str, object],
    native_target: dict[str, object],
) -> dict[str, object]:
    source_context = str(row["source_tcr_context"])
    target_context = str(row["target_pmhc_context"])
    cross_positions = _parse_positions(row["cdr3b_peptide_positions"])
    native_positions = _parse_positions(native_source["cdr3b_peptide_positions"])
    cross_pairs = _parse_position_pairs(row["cdr3b_position_pairs"])
    native_pairs = _parse_position_pairs(native_source["cdr3b_position_pairs"])
    shared_positions = cross_positions & native_positions

    return {
        "selection_rank": int(row["selection_rank"]),
        "candidate_id": row["candidate_id"],
        "structure_context": row["structure_context"],
        "source_tcr_context": source_context,
        "target_pmhc_context": target_context,
        "candidate_tier": row["candidate_tier"],
        "triage_score": int(row["triage_score"]),
        "ls_clone_id": row["ls_clone_id"],
        "ls_epitope": row["ls_epitope"],
        "viral_antigen_species": row["viral_antigen_species"],
        "hla": row["hla"],
        "structure_label": row["structure_label"],
        "native_source_structure_label": native_source["structure_label"],
        "native_target_structure_label": native_target["structure_label"],
        "model_input_id": row["model_input_id"],
        "peptide": row["peptide"],
        "structure_confidence": float(row["structure_confidence"]),
        "iptm": float(row["iptm"]),
        "cdr3b_ca_rmsd_to_native_source": float(
            row[f"cdr3b_ca_rmsd_to_native_{source_context}"]
        ),
        "cdr3b_centroid_distance_to_native_source": float(
            row[f"cdr3b_centroid_distance_to_native_{source_context}"]
        ),
        "peptide_ca_rmsd_to_native_target": float(
            row[f"peptide_ca_rmsd_to_native_{target_context}"]
        ),
        "cdr3b_contact_count": int(row["cdr3b_contact_count"]),
        "native_source_cdr3b_contact_count": int(
            native_source["cdr3b_contact_count"]
        ),
        "cdr3b_contact_delta": int(row["cdr3b_contact_count"])
        - int(native_source["cdr3b_contact_count"]),
        "cdr3b_peptide_positions": _format_positions(cross_positions),
        "native_source_cdr3b_peptide_positions": _format_positions(native_positions),
        "shared_cdr3b_peptide_positions": _format_positions(shared_positions),
        "cross_only_cdr3b_peptide_positions": _format_positions(
            cross_positions - native_positions
        ),
        "native_source_only_cdr3b_peptide_positions": _format_positions(
            native_positions - cross_positions
        ),
        "cdr3b_peptide_position_jaccard_to_native_source": _jaccard(
            cross_positions,
            native_positions,
        ),
        "shared_cdr3b_position_pairs": _format_position_pairs(
            cross_pairs & native_pairs
        ),
        "cdr3b_position_pair_jaccard_to_native_source": _jaccard(
            cross_pairs,
            native_pairs,
        ),
    }


def _parse_atom_site_rows(
    lines: list[str],
    columns: list[str],
) -> pd.DataFrame:
    rows = []
    for line in lines:
        if line.startswith("#"):
            break
        if not line or not line.startswith("ATOM"):
            continue

        row = dict(zip(columns, shlex.split(line)))
        rows.append(
            {
                "atom_id": int(row["id"]),
                "element": row["type_symbol"],
                "chain": row["label_asym_id"],
                "residue": int(row["label_seq_id"]),
                "atom_name": row["label_atom_id"],
                "comp_id": row["label_comp_id"],
                "x": float(row["Cartn_x"]),
                "y": float(row["Cartn_y"]),
                "z": float(row["Cartn_z"]),
                "bfactor": float(row["B_iso_or_equiv"]),
            }
        )

    return pd.DataFrame(rows)


def _cdr3_peptide_contacts(
    atoms: pd.DataFrame,
    tcr_chain: str,
    cdr3_name: str,
    cdr3_sequence: str,
    cdr3_range: tuple[int, int],
    cutoff_angstrom: float,
) -> list[dict[str, object]]:
    tcr_atoms = _contact_atoms(atoms, chain=tcr_chain, residue_range=cdr3_range)
    peptide_atoms = _contact_atoms(atoms, chain="C", residue_range=None)
    if tcr_atoms.empty or peptide_atoms.empty:
        return []

    distances = np.sqrt(
        np.sum(
            (
                tcr_atoms.loc[:, COORD_COLUMNS].to_numpy()[:, None, :]
                - peptide_atoms.loc[:, COORD_COLUMNS].to_numpy()[None, :, :]
            )
            ** 2,
            axis=2,
        )
    )

    rows = []
    for tcr_index, peptide_index in np.argwhere(distances <= cutoff_angstrom):
        tcr_atom = tcr_atoms.iloc[int(tcr_index)]
        peptide_atom = peptide_atoms.iloc[int(peptide_index)]
        rows.append(
            {
                "tcr_cdr3": cdr3_name,
                "tcr_chain": tcr_chain,
                "tcr_cdr3_sequence": cdr3_sequence,
                "tcr_residue": int(tcr_atom["residue"]),
                "tcr_cdr3_position": int(tcr_atom["residue"] - cdr3_range[0] + 1),
                "tcr_comp_id": tcr_atom["comp_id"],
                "tcr_atom": tcr_atom["atom_name"],
                "peptide_position": int(peptide_atom["residue"]),
                "peptide_comp_id": peptide_atom["comp_id"],
                "peptide_atom": peptide_atom["atom_name"],
                "distance": float(distances[tcr_index, peptide_index]),
            }
        )

    return rows


def _contact_atoms(
    atoms: pd.DataFrame,
    chain: str,
    residue_range: tuple[int, int] | None,
) -> pd.DataFrame:
    mask = atoms["chain"].eq(chain) & atoms["element"].str.upper().ne("H")
    if residue_range is not None:
        start, end = residue_range
        mask = mask & atoms["residue"].between(start, end)

    return atoms.loc[mask].sort_values(["residue", "atom_id"]).reset_index(drop=True)


def _structure_contact_row(
    run: dict[str, object],
    contact: dict[str, object],
    cutoff_angstrom: float,
) -> dict[str, object]:
    return {
        "selection_rank": int(run["selection_rank"]),
        "candidate_id": run["candidate_id"],
        "candidate_tier": run["candidate_tier"],
        "triage_score": int(run["triage_score"]),
        "ls_clone_id": run["ls_clone_id"],
        "ls_epitope": run["ls_epitope"],
        "viral_antigen_species": run["viral_antigen_species"],
        "target_context": run["target_context"],
        "target_label": run["target_label"],
        "hla": run["hla"],
        "model_input_id": run["model_input_id"],
        "peptide": run["peptide"],
        "cutoff_angstrom": cutoff_angstrom,
        "predicted_cif": run["predicted_cif"],
        **contact,
    }


def _contact_count(contacts: pd.DataFrame, cdr3_name: str) -> int:
    return int(contacts["tcr_cdr3"].eq(cdr3_name).sum())


def _peptide_positions(
    contacts: pd.DataFrame,
    cdr3_name: str | None = None,
) -> set[int]:
    if cdr3_name is not None:
        contacts = contacts.loc[contacts["tcr_cdr3"].eq(cdr3_name)]

    return {int(position) for position in contacts["peptide_position"].unique()}


def _cdr3_position_pairs(
    contacts: pd.DataFrame,
    cdr3_name: str,
) -> set[tuple[int, int]]:
    contacts = contacts.loc[contacts["tcr_cdr3"].eq(cdr3_name)]
    return {
        (int(row["tcr_cdr3_position"]), int(row["peptide_position"]))
        for row in contacts.to_dict("records")
    }


def _format_positions(positions: set[int]) -> str:
    return ";".join(str(position) for position in sorted(positions))


def _format_position_pairs(pairs: set[tuple[int, int]]) -> str:
    return ";".join(
        f"cdr3_{cdr3_position}:pep_{peptide_position}"
        for cdr3_position, peptide_position in sorted(pairs)
    )


def _jaccard(left: set[object], right: set[object]) -> float:
    union = left | right
    if not union:
        return np.nan

    return len(left & right) / len(union)


def _parse_positions(value: object) -> set[int]:
    return {int(position) for position in str(value).split(";") if position}


def _parse_position_pairs(value: object) -> set[tuple[int, int]]:
    pairs = set()
    for pair in str(value).split(";"):
        if not pair:
            continue

        cdr3_position, peptide_position = pair.split(":", maxsplit=1)
        pairs.add(
            (
                int(cdr3_position.removeprefix("cdr3_")),
                int(peptide_position.removeprefix("pep_")),
            )
        )

    return pairs


def _use_matplotlib_agg() -> None:
    import matplotlib

    matplotlib.use("Agg")


def _align_atoms_to_fixed(
    fixed: pd.DataFrame,
    mobile: pd.DataFrame,
) -> tuple[pd.DataFrame, float, int]:
    fixed_scaffold = _ca_by_chain_residue(fixed, chains=("A", "B"))
    mobile_scaffold = _ca_by_chain_residue(mobile, chains=("A", "B"))
    shared = sorted(set(fixed_scaffold.index).intersection(mobile_scaffold.index))
    if not shared:
        raise ValueError("No shared HLA/B2M CA atoms to align")

    fixed_coords = fixed_scaffold.loc[shared, COORD_COLUMNS].to_numpy()
    mobile_coords = mobile_scaffold.loc[shared, COORD_COLUMNS].to_numpy()
    fixed_centroid = fixed_coords.mean(axis=0)
    mobile_centroid = mobile_coords.mean(axis=0)
    rotation, _ = orthogonal_procrustes(
        mobile_coords - mobile_centroid,
        fixed_coords - fixed_centroid,
    )

    aligned = mobile.copy()
    aligned.loc[:, COORD_COLUMNS] = (
        aligned.loc[:, COORD_COLUMNS].to_numpy() - mobile_centroid
    ) @ rotation + fixed_centroid
    aligned_coords = aligned.loc[
        aligned.set_index(["chain", "residue", "atom_name"]).index.isin(
            [(chain, residue, "CA") for chain, residue in shared]
        ),
        COORD_COLUMNS,
    ].to_numpy()

    return aligned, _rmsd(fixed_coords, aligned_coords), len(shared)


def _ca_by_chain_residue(
    atoms: pd.DataFrame,
    chains: tuple[str, ...],
) -> pd.DataFrame:
    return (
        atoms.loc[atoms["chain"].isin(chains) & atoms["atom_name"].eq("CA")]
        .sort_values(["chain", "residue"])
        .set_index(["chain", "residue"])
    )


def _chain_ca_rmsd(
    fixed: pd.DataFrame,
    mobile: pd.DataFrame,
    chain: str,
) -> tuple[float, int]:
    return _range_ca_rmsd(
        fixed,
        mobile,
        chain=chain,
        fixed_range=None,
        mobile_range=None,
    )


def _range_ca_rmsd(
    fixed: pd.DataFrame,
    mobile: pd.DataFrame,
    chain: str,
    fixed_range: tuple[int, int] | None,
    mobile_range: tuple[int, int] | None,
) -> tuple[float, int]:
    fixed_coords = _range_ca(fixed, chain, fixed_range)
    mobile_coords = _range_ca(mobile, chain, mobile_range)
    pair_count = min(len(fixed_coords), len(mobile_coords))
    if pair_count == 0:
        return np.nan, 0

    return _rmsd(fixed_coords[:pair_count], mobile_coords[:pair_count]), pair_count


def _range_ca(
    atoms: pd.DataFrame,
    chain: str,
    residue_range: tuple[int, int] | None,
) -> np.ndarray:
    mask = atoms["chain"].eq(chain) & atoms["atom_name"].eq("CA")
    if residue_range is not None:
        start, end = residue_range
        mask = mask & atoms["residue"].between(start, end)

    return (
        atoms.loc[mask]
        .sort_values("residue")
        .loc[:, COORD_COLUMNS]
        .to_numpy(dtype=float)
    )


def _cdr3_range(sequence: object, cdr3: object) -> tuple[int, int]:
    full_sequence = str(sequence)
    cdr3_sequence = str(cdr3)
    start = full_sequence.find(cdr3_sequence)
    if start < 0:
        raise ValueError(f"Could not find CDR3 {cdr3_sequence} in TCR sequence")

    return start + 1, start + len(cdr3_sequence)


def _centroid_distance(fixed: np.ndarray, mobile: np.ndarray) -> float:
    if len(fixed) == 0 or len(mobile) == 0:
        return np.nan

    return float(np.linalg.norm(fixed.mean(axis=0) - mobile.mean(axis=0)))


def _rmsd(fixed: np.ndarray, mobile: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((fixed - mobile) ** 2, axis=1))))


def _completed_structure_run(row: dict[str, object]) -> bool:
    return (
        row.get("download_status") == "downloaded"
        and row.get("boltz_status") == "succeeded"
        and bool(row.get("predicted_cif"))
    )


def _decoy_null_label(row: dict[str, object]) -> str:
    source = str(row["source_tcr_label"])
    target = (
        "viral pMHC"
        if row["target_pmhc_context"] == "viral"
        else f"{row['ls_epitope']} pMHC"
    )
    return f"{int(row['selection_rank'])}. {source} TCR -> {target}"


def _decoy_null_observed_color(row: dict[str, object]) -> str:
    if not _bool(row.get("observed_cross_dock_completed")):
        return "#bdbdbd"
    if int(row.get("iptm_decoys_ge_observed", 0)) == 0:
        return "#238b45"

    return "#cb181d"


def _bool(value: object) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {"1", "true", "yes"}


def _boltz_decoy_null_row(
    decoys: pd.DataFrame,
    observed: dict[str, object] | None,
) -> dict[str, object]:
    first = decoys.iloc[0].to_dict()
    completed_decoys = decoys.loc[
        [
            _completed_structure_run(row)
            for row in decoys.to_dict("records")
        ]
    ]
    completed_count = len(completed_decoys)

    row = {
        "selection_rank": int(first["selection_rank"]),
        "candidate_id": first["source_candidate_id"],
        "decoy_kind": first["decoy_kind"],
        "observed_structure_context": DECOY_KIND_OBSERVED_CONTEXT.get(
            str(first["decoy_kind"]),
            "",
        ),
        "source_tcr_context": first["source_tcr_context"],
        "target_pmhc_context": first["target_pmhc_context"],
        "candidate_tier": first["source_candidate_tier"],
        "triage_score": int(first["source_triage_score"]),
        "ls_clone_id": first["ls_clone_id"],
        "ls_epitope": first["ls_epitope"],
        "viral_antigen_species": first["viral_antigen_species"],
        "source_tcr_label": first["source_tcr_label"],
        "hla": first["hla"],
        "observed_model_input_id": (
            observed["model_input_id"] if observed is not None else ""
        ),
        "observed_cross_dock_completed": observed is not None,
        "observed_cdr3b_peptide_position_jaccard_to_native_source": (
            observed["cdr3b_peptide_position_jaccard_to_native_source"]
            if observed is not None
            else np.nan
        ),
        "decoy_count": len(decoys),
        "completed_decoy_count": completed_count,
        "decoy_target_candidate_count": decoys["target_pmhc_candidate_id"].nunique(),
        "decoy_target_pmhc_candidate_ids": _join_unique(
            decoys["target_pmhc_candidate_id"],
        ),
        "decoy_target_pmhc_labels": _join_unique(decoys["target_pmhc_label"]),
        "decoy_peptides": _join_unique(completed_decoys["peptide"]),
    }
    row.update(
        _decoy_score_fields(
            "structure_confidence",
            observed=observed,
            completed_decoys=completed_decoys,
        )
    )
    row.update(
        _decoy_score_fields(
            "iptm",
            observed=observed,
            completed_decoys=completed_decoys,
        )
    )
    return row


def _decoy_score_fields(
    metric: str,
    observed: dict[str, object] | None,
    completed_decoys: pd.DataFrame,
) -> dict[str, object]:
    values = pd.to_numeric(completed_decoys[metric], errors="coerce").dropna()
    observed_value = np.nan
    if observed is not None:
        observed_value = float(pd.to_numeric(observed.get(metric), errors="coerce"))

    metric_min = float(values.min()) if len(values) else np.nan
    metric_median = float(values.median()) if len(values) else np.nan
    metric_max = float(values.max()) if len(values) else np.nan
    ge_observed = 0
    empirical_p_ge = np.nan
    percentile = np.nan
    if len(values) and not np.isnan(observed_value):
        ge_observed = int(values.ge(observed_value).sum())
        empirical_p_ge = (ge_observed + 1) / (len(values) + 1)
        percentile = float(values.le(observed_value).mean())

    return {
        f"observed_{metric}": observed_value,
        f"decoy_{metric}_min": metric_min,
        f"decoy_{metric}_median": metric_median,
        f"decoy_{metric}_max": metric_max,
        f"observed_{metric}_minus_decoy_median": observed_value - metric_median,
        f"{metric}_decoys_ge_observed": ge_observed,
        f"empirical_{metric}_p_ge": empirical_p_ge,
        f"observed_{metric}_decoy_percentile": percentile,
    }


def _join_unique(values: pd.Series) -> str:
    seen = []
    for value in values:
        if pd.isna(value):
            continue

        label = str(value)
        if not label or label in seen:
            continue

        seen.append(label)

    return ";".join(seen)


def _plot_3d_overlay(axis, ls_atoms, viral_atoms, row: dict[str, object]) -> None:
    for chain, color, alpha, width in [
        ("A", "#bdbdbd", 0.7, 1.0),
        ("B", "#d9d9d9", 0.7, 1.0),
        ("C", "#cb181d", 1.0, 2.4),
        ("D", "#3182bd", 0.8, 1.8),
        ("E", "#08519c", 0.8, 2.2),
    ]:
        _plot_chain(axis, ls_atoms, chain, color, alpha, width)

    for chain, color, alpha, width in [
        ("C", "#238b45", 1.0, 2.4),
        ("D", "#fd8d3c", 0.8, 1.8),
        ("E", "#e6550d", 0.8, 2.2),
    ]:
        _plot_chain(axis, viral_atoms, chain, color, alpha, width, linestyle="--")

    axis.set_title("HLA/B2M-aligned Cα overlay", fontsize=10, fontweight="bold")
    axis.view_init(elev=24, azim=-62)
    axis.set_axis_off()


def _plot_projected_zoom(axis, ls_atoms, viral_atoms, row: dict[str, object]) -> None:
    traces = [
        (
            f"{row['ls_epitope']} peptide",
            _range_ca(ls_atoms, "C", None),
            "#cb181d",
            "-",
        ),
        (
            f"{row['viral_antigen_species']} peptide",
            _range_ca(viral_atoms, "C", None),
            "#238b45",
            "--",
        ),
        (
            "LS CDR3β",
            _range_ca(
                ls_atoms,
                "E",
                (int(row["ls_cdr3b_start"]), int(row["ls_cdr3b_end"])),
            ),
            "#08519c",
            "-",
        ),
        (
            "YFV CDR3β",
            _range_ca(
                viral_atoms,
                "E",
                (int(row["viral_cdr3b_start"]), int(row["viral_cdr3b_end"])),
            ),
            "#e6550d",
            "--",
        ),
    ]
    points = np.vstack([coords for _, coords, _, _ in traces if len(coords)])
    _, _, components = np.linalg.svd(points - points.mean(axis=0), full_matrices=False)
    origin = points.mean(axis=0)

    for label, coords, color, linestyle in traces:
        xy = (coords - origin) @ components[:2].T
        axis.plot(
            xy[:, 0],
            xy[:, 1],
            color=color,
            linestyle=linestyle,
            marker="o",
            markersize=3,
            linewidth=2,
            label=label,
        )

    axis.set_title("Peptide + shared CDR3β zoom", fontsize=10, fontweight="bold")
    axis.set_aspect("equal", adjustable="datalim")
    axis.axis("off")
    axis.legend(loc="best", frameon=False, fontsize=8)


def _plot_chain(
    axis,
    atoms: pd.DataFrame,
    chain: str,
    color: str,
    alpha: float,
    linewidth: float,
    linestyle: str = "-",
) -> None:
    coords = _range_ca(atoms, chain, None)
    axis.plot(
        coords[:, 0],
        coords[:, 1],
        coords[:, 2],
        color=color,
        alpha=alpha,
        linewidth=linewidth,
        linestyle=linestyle,
    )


def _plot_contact_position_heatmap(
    axis,
    row: dict[str, object],
    contacts: pd.DataFrame,
) -> None:
    max_peptide_length = max(len(str(row["ls_peptide"])), len(str(row["viral_peptide"])))
    positions = list(range(1, max_peptide_length + 1))
    contact_rows = [
        ("ls", "cdr3a", f"{row['ls_epitope']} CDR3α"),
        ("ls", "cdr3b", f"{row['ls_epitope']} CDR3β"),
        ("viral", "cdr3a", f"{row['viral_antigen_species']} CDR3α"),
        ("viral", "cdr3b", f"{row['viral_antigen_species']} CDR3β"),
    ]
    counts = np.zeros((len(contact_rows), len(positions)), dtype=int)
    for row_index, (target_context, cdr3_name, _) in enumerate(contact_rows):
        row_contacts = contacts.loc[
            contacts["target_context"].eq(target_context)
            & contacts["tcr_cdr3"].eq(cdr3_name)
        ]
        contact_counts = row_contacts["peptide_position"].value_counts().to_dict()
        for column_index, position in enumerate(positions):
            counts[row_index, column_index] = int(contact_counts.get(position, 0))

    vmax = max(1, int(counts.max()))
    image = axis.imshow(counts, cmap="YlGnBu", vmin=0, vmax=vmax, aspect="auto")
    axis.figure.colorbar(image, ax=axis, shrink=0.68, label="atom contacts")

    axis.set_xticks(
        range(len(positions)),
        labels=[str(position) for position in positions],
    )
    axis.set_yticks(
        range(len(contact_rows)),
        labels=[label for _, _, label in contact_rows],
    )
    axis.set_xlabel("peptide position")
    axis.set_title("4 Å CDR3→peptide atom contacts", fontsize=10, fontweight="bold")
    axis.set_xticks(np.arange(-0.5, len(positions), 1), minor=True)
    axis.set_yticks(np.arange(-0.5, len(contact_rows), 1), minor=True)
    axis.grid(which="minor", color="white", linewidth=1.2)
    axis.tick_params(which="minor", bottom=False, left=False)

    for row_index in range(counts.shape[0]):
        for column_index in range(counts.shape[1]):
            count = counts[row_index, column_index]
            if count:
                axis.text(
                    column_index,
                    row_index,
                    str(count),
                    ha="center",
                    va="center",
                    color="#252525",
                    fontsize=9,
                    fontweight="bold",
                )


def _plot_single_contact_heatmap(
    axis,
    row: dict[str, object],
    contacts: pd.DataFrame,
    max_peptide_length: int,
    vmax: int,
):
    positions = list(range(1, max_peptide_length + 1))
    counts = np.zeros((len(TCR_CDR3_CHAINS), len(positions)), dtype=int)
    for row_index, (cdr3_name, _) in enumerate(TCR_CDR3_CHAINS):
        contact_counts = (
            contacts.loc[contacts["tcr_cdr3"].eq(cdr3_name), "peptide_position"]
            .value_counts()
            .to_dict()
        )
        for column_index, position in enumerate(positions):
            counts[row_index, column_index] = int(contact_counts.get(position, 0))

    image = axis.imshow(counts, cmap="YlGnBu", vmin=0, vmax=vmax, aspect="auto")
    axis.set_title(str(row["structure_label"]), fontsize=9, fontweight="bold")
    axis.set_xticks(
        range(len(positions)),
        labels=[str(position) for position in positions],
    )
    axis.set_yticks(
        range(len(TCR_CDR3_CHAINS)),
        labels=["CDR3α", "CDR3β"],
    )
    axis.set_xticks(np.arange(-0.5, len(positions), 1), minor=True)
    axis.set_yticks(np.arange(-0.5, len(TCR_CDR3_CHAINS), 1), minor=True)
    axis.grid(which="minor", color="white", linewidth=1.2)
    axis.tick_params(which="minor", bottom=False, left=False)

    for row_index in range(counts.shape[0]):
        for column_index in range(counts.shape[1]):
            count = counts[row_index, column_index]
            if count:
                axis.text(
                    column_index,
                    row_index,
                    str(count),
                    ha="center",
                    va="center",
                    color="#252525",
                    fontsize=8,
                    fontweight="bold",
                )

    return image


def _max_contact_count(contacts: pd.DataFrame) -> int:
    if contacts.empty:
        return 0

    return int(
        contacts.groupby(["model_input_id", "tcr_cdr3", "peptide_position"]).size().max()
    )


def _plot_cdr3b_position_pairs(
    axis,
    row: dict[str, object],
    contacts: pd.DataFrame,
) -> None:
    ls_pairs = _cdr3_position_pairs(
        contacts.loc[contacts["target_context"].eq("ls")],
        cdr3_name="cdr3b",
    )
    viral_pairs = _cdr3_position_pairs(
        contacts.loc[contacts["target_context"].eq("viral")],
        cdr3_name="cdr3b",
    )
    shared_pairs = ls_pairs & viral_pairs

    _scatter_position_pairs(
        axis,
        ls_pairs - shared_pairs,
        label=str(row["ls_epitope"]),
        marker="o",
        color="#cb181d",
        facecolors="#cb181d",
    )
    _scatter_position_pairs(
        axis,
        viral_pairs - shared_pairs,
        label=str(row["viral_antigen_species"]),
        marker="s",
        color="#238b45",
        facecolors="none",
    )
    _scatter_position_pairs(
        axis,
        shared_pairs,
        label="shared",
        marker="*",
        color="#252525",
        facecolors="#ffd92f",
        size=170,
        linewidth=0.9,
    )

    max_peptide_length = max(len(str(row["ls_peptide"])), len(str(row["viral_peptide"])))
    max_cdr3b_position = max((pair[0] for pair in ls_pairs | viral_pairs), default=1)

    axis.set_xlim(0.5, max_peptide_length + 0.5)
    axis.set_ylim(0.5, max_cdr3b_position + 0.5)
    axis.set_xticks(range(1, max_peptide_length + 1))
    axis.set_yticks(range(1, max_cdr3b_position + 1))
    axis.set_xlabel("peptide position")
    axis.set_ylabel("CDR3β residue position")
    axis.set_title("Shared CDR3β contact footprint", fontsize=10, fontweight="bold")
    axis.grid(color="#d9d9d9", linewidth=0.8, alpha=0.75)
    axis.set_axisbelow(True)
    axis.legend(loc="upper right", frameon=False, fontsize=8)


def _scatter_position_pairs(
    axis,
    pairs: set[tuple[int, int]],
    label: str,
    marker: str,
    color: str,
    facecolors: str,
    size: int = 70,
    linewidth: float = 1.4,
) -> None:
    if not pairs:
        return

    cdr3_positions, peptide_positions = zip(*sorted(pairs))
    axis.scatter(
        peptide_positions,
        cdr3_positions,
        s=size,
        marker=marker,
        facecolors=facecolors,
        edgecolors=color,
        linewidth=linewidth,
        label=label,
        alpha=0.95,
    )


def _plot_native_cross_dock_structural_overlay(
    axis,
    geometry: pd.DataFrame,
    model_inputs_by_id: dict[str, dict[str, object]],
    summary_by_key: dict[tuple[str, str], dict[str, object]],
) -> None:
    plot_geometry = (
        geometry.assign(
            _context_order=lambda df: df["structure_context"].map(
                NATIVE_CROSS_DOCK_CONTEXT_ORDER
            )
        )
        .sort_values("_context_order")
        .drop(columns="_context_order")
    )
    native = plot_geometry.loc[plot_geometry["structure_context"].eq("ls")].iloc[0]
    native_atoms = read_cif_atoms(Path(str(native["predicted_cif"])))
    traces = [
        _structural_overlay_trace(row, native_atoms, model_inputs_by_id)
        for row in plot_geometry.to_dict("records")
    ]
    points = np.vstack(
        [trace["peptide"] for trace in traces if len(trace["peptide"])]
        + [trace["cdr3b"] for trace in traces if len(trace["cdr3b"])]
    )
    _, _, components = np.linalg.svd(points - points.mean(axis=0), full_matrices=False)
    origin = points.mean(axis=0)

    for trace in traces:
        context = str(trace["row"]["structure_context"])
        color = _structural_overlay_color(context)
        peptide_xy = _project_trace(trace["peptide"], origin, components)
        cdr3b_xy = _project_trace(trace["cdr3b"], origin, components)

        axis.plot(
            peptide_xy[:, 0],
            peptide_xy[:, 1],
            color=color,
            linewidth=2.3,
            alpha=0.95,
        )
        axis.plot(
            cdr3b_xy[:, 0],
            cdr3b_xy[:, 1],
            color=color,
            marker="o",
            markersize=3,
            linewidth=1.5,
            alpha=0.78,
            label=_structural_overlay_label(
                trace["row"],
                summary_by_key.get((str(trace["row"]["candidate_id"]), context)),
            ),
        )

    first = plot_geometry.iloc[0]
    axis.set_title(
        f"{int(first['selection_rank'])}. "
        f"{first['ls_epitope']} vs {first['viral_antigen_species']}",
        fontsize=10,
        fontweight="bold",
        loc="left",
    )
    axis.set_aspect("equal", adjustable="datalim")
    axis.axis("off")
    axis.legend(loc="lower left", frameon=False, fontsize=7)


def _structural_overlay_trace(
    row: dict[str, object],
    native_atoms: pd.DataFrame,
    model_inputs_by_id: dict[str, dict[str, object]],
) -> dict[str, object]:
    atoms = read_cif_atoms(Path(str(row["predicted_cif"])))
    if row["structure_context"] != "ls":
        atoms = _align_atoms_to_fixed(fixed=native_atoms, mobile=atoms)[0]

    model = model_inputs_by_id[str(row["model_input_id"])]
    cdr3b_range = _cdr3_range(
        model["tcr_beta_variable_sequence"],
        model["cdr3b"],
    )
    return {
        "row": row,
        "peptide": _range_ca(atoms, "C", None),
        "cdr3b": _range_ca(atoms, "E", cdr3b_range),
    }


def _project_trace(
    coords: np.ndarray,
    origin: np.ndarray,
    components: np.ndarray,
) -> np.ndarray:
    return (coords - origin) @ components[:2].T


def _structural_overlay_label(
    row: dict[str, object],
    cross_dock: dict[str, object] | None,
) -> str:
    context = str(row["structure_context"])
    if context == "ls":
        return f"native {row['ls_epitope']}"
    if context == "viral":
        return "native viral"
    if cross_dock is None:
        return str(row["structure_label"])

    return (
        f"{_cross_dock_short_label(context, row)} "
        f"ipTM {float(cross_dock['iptm']):.3f}, "
        "J "
        f"{float(cross_dock['cdr3b_peptide_position_jaccard_to_native_source']):.3f}"
    )


def _cross_dock_short_label(
    context: str,
    row: dict[str, object],
) -> str:
    if context == "ls_tcr_on_viral_pmhc":
        return f"{row['ls_epitope']} TCR on viral"
    if context == "viral_tcr_on_ls_pmhc":
        return f"viral TCR on {row['ls_epitope']}"

    return str(row["structure_label"])


def _structural_overlay_color(context: str) -> str:
    return {
        "ls": "#1f2937",
        "ls_tcr_on_viral_pmhc": "#dc2626",
        "viral_tcr_on_ls_pmhc": "#8b5cf6",
        "viral": "#2563eb",
    }.get(context, "#525252")
