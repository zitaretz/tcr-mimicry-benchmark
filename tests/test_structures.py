from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from tcrmimicry.structures import (
    STRUCTURE_CONTACT_COLUMNS,
    STRUCTURE_CONTACT_OVERLAP_COLUMNS,
    STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS,
    STRUCTURE_DECOY_NULL_COLUMNS,
    STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS,
    STRUCTURE_PAIR_GEOMETRY_COLUMNS,
    UNIFIED_STRUCTURE_DECOY_NULL_COLUMNS,
    build_boltz_decoy_null,
    build_native_cross_dock_contact_summary,
    build_native_cross_dock_geometry,
    build_structure_contact_overlap,
    build_structure_contacts,
    build_structure_pair_geometry,
    build_unified_boltz_decoy_null,
    plot_boltz_decoy_null,
    plot_native_cross_dock_contact_grid,
    plot_structure_contact_footprint,
    plot_structure_pair_overlay,
    plot_unified_boltz_decoy_null,
    read_cif_atoms,
    save_boltz_decoy_null_figure,
    save_native_cross_dock_contact_grid,
    save_structure_contact_footprint,
    save_structure_pair_overlay,
)


def test_read_cif_atoms_parses_atom_site_loop(tmp_path: Path) -> None:
    path = tmp_path / "structure.cif"
    _write_cif(path)

    atoms = read_cif_atoms(path)

    assert atoms.loc[0, "chain"] == "A"
    assert atoms.loc[0, "residue"] == 1
    assert atoms.loc[0, "atom_name"] == "CA"
    assert atoms.loc[0, "x"] == 0


def test_build_structure_pair_geometry_aligns_completed_pair(
    tmp_path: Path,
) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile, shift=10)

    geometry = build_structure_pair_geometry(
        _boltz_run_summary(fixed, mobile),
        _model_inputs(),
    )

    assert list(geometry.columns) == list(STRUCTURE_PAIR_GEOMETRY_COLUMNS)
    assert len(geometry) == 1

    row = geometry.iloc[0]
    assert row["scaffold_ca_pairs"] == 3
    assert row["scaffold_ca_rmsd"] < 1e-12
    assert row["peptide_ca_pairs"] == 2
    assert row["peptide_ca_rmsd"] < 1e-12
    assert row["cdr3b_ca_pairs"] == 2
    assert row["cdr3b_ca_rmsd"] < 1e-12
    assert row["ls_cdr3b_start"] == 2
    assert row["viral_cdr3b_end"] == 3


def test_build_structure_pair_geometry_skips_incomplete_pairs(
    tmp_path: Path,
) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile)
    runs = _boltz_run_summary(fixed, mobile)
    runs.loc[runs["target_context"].eq("viral"), "download_status"] = "missing_run_dir"

    geometry = build_structure_pair_geometry(runs, _model_inputs())

    assert geometry.empty
    assert list(geometry.columns) == list(STRUCTURE_PAIR_GEOMETRY_COLUMNS)


def test_plot_structure_pair_overlay_writes_png(tmp_path: Path) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile, shift=10)
    geometry = build_structure_pair_geometry(
        _boltz_run_summary(fixed, mobile),
        _model_inputs(),
    )

    figure = plot_structure_pair_overlay(geometry.iloc[0])
    out = save_structure_pair_overlay(figure, tmp_path / "overlay.png", dpi=72)

    assert out.stat().st_size > 1_000
    figure.clf()


def test_build_structure_contacts_lists_cdr3_peptide_atom_contacts(
    tmp_path: Path,
) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile, shift=10)

    contacts = build_structure_contacts(
        _boltz_run_summary(fixed, mobile),
        _model_inputs(),
    )

    assert list(contacts.columns) == list(STRUCTURE_CONTACT_COLUMNS)
    assert len(contacts) == 16

    first = contacts.iloc[0]
    assert first["target_context"] == "ls"
    assert first["tcr_cdr3"] == "cdr3a"
    assert first["tcr_cdr3_position"] == 1
    assert first["peptide_position"] == 1
    assert first["distance"] == pytest.approx(2.2360679775)


def test_build_structure_contact_overlap_compares_completed_pair(
    tmp_path: Path,
) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile, shift=10)
    contacts = build_structure_contacts(
        _boltz_run_summary(fixed, mobile),
        _model_inputs(),
    )

    overlap = build_structure_contact_overlap(contacts)

    assert list(overlap.columns) == list(STRUCTURE_CONTACT_OVERLAP_COLUMNS)
    assert len(overlap) == 1

    row = overlap.iloc[0]
    assert row["ls_contact_count"] == 8
    assert row["viral_contact_count"] == 8
    assert row["ls_cdr3b_peptide_positions"] == "1;2"
    assert row["shared_cdr3b_peptide_positions"] == "1;2"
    assert row["cdr3b_peptide_position_jaccard"] == 1
    assert row["cdr3b_position_pair_jaccard"] == 1


def test_build_structure_contacts_returns_empty_schema_without_runs() -> None:
    contacts = build_structure_contacts(pd.DataFrame(), _model_inputs())
    overlap = build_structure_contact_overlap(contacts)

    assert contacts.empty
    assert list(contacts.columns) == list(STRUCTURE_CONTACT_COLUMNS)
    assert overlap.empty
    assert list(overlap.columns) == list(STRUCTURE_CONTACT_OVERLAP_COLUMNS)


def test_plot_structure_contact_footprint_writes_png(tmp_path: Path) -> None:
    fixed = tmp_path / "fixed.cif"
    mobile = tmp_path / "mobile.cif"
    _write_cif(fixed)
    _write_cif(mobile, shift=10)
    contacts = build_structure_contacts(
        _boltz_run_summary(fixed, mobile),
        _model_inputs(),
    )
    overlap = build_structure_contact_overlap(contacts)

    figure = plot_structure_contact_footprint(overlap.iloc[0], contacts)
    out = save_structure_contact_footprint(
        figure,
        tmp_path / "contact_footprint.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_build_native_cross_dock_geometry_compares_all_four_contexts(
    tmp_path: Path,
) -> None:
    native_ls = tmp_path / "native_ls.cif"
    native_viral = tmp_path / "native_viral.cif"
    ls_on_viral = tmp_path / "ls_on_viral.cif"
    viral_on_ls = tmp_path / "viral_on_ls.cif"
    _write_cif(native_ls)
    _write_cif(native_viral, shift=10)
    _write_cif(ls_on_viral, shift=20)
    _write_cif(viral_on_ls, shift=30)
    native_runs = _boltz_run_summary(native_ls, native_viral)
    cross_runs = _cross_dock_run_summary(ls_on_viral, viral_on_ls)
    contacts = pd.concat(
        [
            build_structure_contacts(native_runs, _model_inputs()),
            build_structure_contacts(cross_runs, _cross_dock_model_inputs()),
        ],
        ignore_index=True,
    )

    geometry = build_native_cross_dock_geometry(
        native_runs,
        cross_runs,
        _model_inputs(),
        _cross_dock_model_inputs(),
        contacts,
    )

    assert list(geometry.columns) == list(STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS)
    assert geometry["structure_context"].tolist() == [
        "ls",
        "ls_tcr_on_viral_pmhc",
        "viral_tcr_on_ls_pmhc",
        "viral",
    ]
    assert geometry["source_tcr_context"].tolist() == ["ls", "ls", "viral", "viral"]
    assert geometry["target_pmhc_context"].tolist() == ["ls", "viral", "ls", "viral"]

    swapped = geometry.loc[
        geometry["structure_context"].eq("ls_tcr_on_viral_pmhc")
    ].iloc[0]
    assert swapped["structure_label"] == "RNF43-3 TCR on YFV pMHC"
    assert swapped["peptide"] == "LLW"
    assert swapped["cdr3a_contact_count"] == 4
    assert swapped["cdr3b_contact_count"] == 4
    assert swapped["cdr3b_peptide_positions"] == "1;2"
    assert swapped["cdr3b_position_pairs"] == "cdr3_1:pep_1;cdr3_1:pep_2;cdr3_2:pep_1;cdr3_2:pep_2"
    assert swapped["scaffold_ca_rmsd_to_native_ls"] < 1e-12

    summary = build_native_cross_dock_contact_summary(geometry)
    assert list(summary.columns) == list(STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS)
    assert summary["structure_context"].tolist() == [
        "ls_tcr_on_viral_pmhc",
        "viral_tcr_on_ls_pmhc",
    ]

    swapped_summary = summary.loc[
        summary["structure_context"].eq("ls_tcr_on_viral_pmhc")
    ].iloc[0]
    assert swapped_summary["native_source_structure_label"] == "native RNF43-3"
    assert swapped_summary["native_target_structure_label"] == "native YFV"
    assert swapped_summary["cdr3b_contact_delta"] == 0
    assert swapped_summary["shared_cdr3b_peptide_positions"] == "1;2"
    assert swapped_summary["cdr3b_peptide_position_jaccard_to_native_source"] == 1.0


def test_build_native_cross_dock_geometry_returns_empty_schema_without_runs() -> None:
    geometry = build_native_cross_dock_geometry(
        pd.DataFrame(),
        pd.DataFrame(),
        _model_inputs(),
        _cross_dock_model_inputs(),
        pd.DataFrame(columns=STRUCTURE_CONTACT_COLUMNS),
    )

    assert geometry.empty
    assert list(geometry.columns) == list(STRUCTURE_NATIVE_CROSS_DOCK_GEOMETRY_COLUMNS)

    summary = build_native_cross_dock_contact_summary(geometry)
    assert summary.empty
    assert list(summary.columns) == list(STRUCTURE_CROSS_DOCK_CONTACT_SUMMARY_COLUMNS)


def test_build_boltz_decoy_null_compares_scores_against_wrong_pmhcs() -> None:
    decoys = pd.DataFrame(
        [
            _decoy_run(
                "ls_tcr_on_decoy_viral_pmhc",
                target_candidate_id="candidate:other-a",
                target_pmhc_label="SARS-CoV-2",
                peptide="LLY",
                structure_confidence=0.80,
                iptm=0.70,
            ),
            _decoy_run(
                "ls_tcr_on_decoy_viral_pmhc",
                target_candidate_id="candidate:other-b",
                target_pmhc_label="CMV",
                peptide="TPR",
                structure_confidence=0.95,
                iptm=0.90,
            ),
            _decoy_run(
                "ls_tcr_on_decoy_viral_pmhc",
                target_candidate_id="candidate:missing",
                target_pmhc_label="InfluenzaA",
                peptide="GIL",
                structure_confidence=0.99,
                iptm=0.99,
                download_status="missing_run_dir",
            ),
            _decoy_run(
                "viral_tcr_on_decoy_ls_pmhc",
                target_candidate_id="candidate:other-c",
                target_pmhc_label="MSH3",
                peptide="FLL",
                structure_confidence=0.81,
                iptm=0.82,
            ),
        ]
    )

    null = build_boltz_decoy_null(_cross_dock_summary(), decoys)

    assert list(null.columns) == list(STRUCTURE_DECOY_NULL_COLUMNS)
    assert null["decoy_kind"].tolist() == [
        "ls_tcr_on_decoy_viral_pmhc",
        "viral_tcr_on_decoy_ls_pmhc",
    ]

    ls_row = null.iloc[0]
    assert ls_row["candidate_id"] == "candidate"
    assert ls_row["observed_structure_context"] == "ls_tcr_on_viral_pmhc"
    assert ls_row["observed_model_input_id"] == "candidate_ls_on_viral"
    assert ls_row["observed_iptm"] == 0.8
    assert ls_row["decoy_iptm_median"] == 0.8
    assert ls_row["observed_iptm_minus_decoy_median"] == 0
    assert ls_row["iptm_decoys_ge_observed"] == 1
    assert ls_row["empirical_iptm_p_ge"] == pytest.approx(2 / 3)
    assert ls_row["observed_iptm_decoy_percentile"] == 0.5
    assert ls_row["decoy_count"] == 3
    assert ls_row["completed_decoy_count"] == 2
    assert ls_row["decoy_target_candidate_count"] == 3
    assert ls_row["decoy_target_pmhc_labels"] == "SARS-CoV-2;CMV;InfluenzaA"
    assert ls_row["decoy_peptides"] == "LLY;TPR"


def test_build_boltz_decoy_null_returns_empty_schema_without_decoys() -> None:
    null = build_boltz_decoy_null(_cross_dock_summary(), pd.DataFrame())

    assert null.empty
    assert list(null.columns) == list(STRUCTURE_DECOY_NULL_COLUMNS)


def test_build_unified_boltz_decoy_null_tags_first_batch_and_deng() -> None:
    first_batch = build_boltz_decoy_null(
        _cross_dock_summary(),
        pd.DataFrame(
            [
                _decoy_run(
                    "ls_tcr_on_decoy_viral_pmhc",
                    target_candidate_id="candidate:other-a",
                    target_pmhc_label="SARS-CoV-2",
                    peptide="LLY",
                    structure_confidence=0.80,
                    iptm=0.70,
                ),
            ]
        ),
    )
    deng = first_batch.copy()
    deng["selection_rank"] = 2
    deng["candidate_id"] = "deng-candidate"
    deng["viral_antigen_species"] = "SARS-CoV-2"

    unified = build_unified_boltz_decoy_null(first_batch, deng)

    assert list(unified.columns) == list(UNIFIED_STRUCTURE_DECOY_NULL_COLUMNS)
    assert unified[["boltz_batch", "boltz_batch_label", "candidate_id"]].to_dict(
        "records"
    ) == [
        {
            "boltz_batch": "first_batch",
            "boltz_batch_label": "First batch",
            "candidate_id": "candidate",
        },
        {
            "boltz_batch": "deng",
            "boltz_batch_label": "Deng",
            "candidate_id": "deng-candidate",
        },
    ]


def test_plot_boltz_decoy_null_writes_png(tmp_path: Path) -> None:
    decoy_null = build_boltz_decoy_null(
        _cross_dock_summary(),
        pd.DataFrame(
            [
                _decoy_run(
                    "ls_tcr_on_decoy_viral_pmhc",
                    target_candidate_id="candidate:other-a",
                    target_pmhc_label="SARS-CoV-2",
                    peptide="LLY",
                    structure_confidence=0.80,
                    iptm=0.70,
                ),
            ]
        ),
    )

    figure = plot_boltz_decoy_null(decoy_null)
    out = save_boltz_decoy_null_figure(
        figure,
        tmp_path / "decoy_null.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_boltz_decoy_null_keeps_low_observed_scores_in_frame() -> None:
    decoy_null = build_boltz_decoy_null(
        _cross_dock_summary(),
        pd.DataFrame(
            [
                _decoy_run(
                    "ls_tcr_on_decoy_viral_pmhc",
                    target_candidate_id="candidate:other-a",
                    target_pmhc_label="SARS-CoV-2",
                    peptide="LLY",
                    structure_confidence=0.95,
                    iptm=0.95,
                ),
            ]
        ),
    )

    figure = plot_boltz_decoy_null(decoy_null)

    assert figure.axes[0].get_xlim()[0] < 0.8
    figure.clf()


def test_plot_unified_boltz_decoy_null_writes_png(tmp_path: Path) -> None:
    decoy_null = build_boltz_decoy_null(
        _cross_dock_summary(),
        pd.DataFrame(
            [
                _decoy_run(
                    "ls_tcr_on_decoy_viral_pmhc",
                    target_candidate_id="candidate:other-a",
                    target_pmhc_label="SARS-CoV-2",
                    peptide="LLY",
                    structure_confidence=0.80,
                    iptm=0.70,
                ),
            ]
        ),
    )
    unified = build_unified_boltz_decoy_null(decoy_null, pd.DataFrame())

    figure = plot_unified_boltz_decoy_null(unified)
    out = save_boltz_decoy_null_figure(
        figure,
        tmp_path / "unified_decoy_null.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def test_plot_native_cross_dock_contact_grid_writes_png(tmp_path: Path) -> None:
    native_ls = tmp_path / "native_ls.cif"
    native_viral = tmp_path / "native_viral.cif"
    ls_on_viral = tmp_path / "ls_on_viral.cif"
    viral_on_ls = tmp_path / "viral_on_ls.cif"
    _write_cif(native_ls)
    _write_cif(native_viral, shift=10)
    _write_cif(ls_on_viral, shift=20)
    _write_cif(viral_on_ls, shift=30)
    native_runs = _boltz_run_summary(native_ls, native_viral)
    cross_runs = _cross_dock_run_summary(ls_on_viral, viral_on_ls)
    contacts = pd.concat(
        [
            build_structure_contacts(native_runs, _model_inputs()),
            build_structure_contacts(cross_runs, _cross_dock_model_inputs()),
        ],
        ignore_index=True,
    )
    geometry = build_native_cross_dock_geometry(
        native_runs,
        cross_runs,
        _model_inputs(),
        _cross_dock_model_inputs(),
        contacts,
    )

    figure = plot_native_cross_dock_contact_grid(geometry, contacts)
    out = save_native_cross_dock_contact_grid(
        figure,
        tmp_path / "native_cross_dock_contacts.png",
        dpi=72,
    )

    assert out.stat().st_size > 1_000
    figure.clf()


def _boltz_run_summary(fixed: Path, mobile: Path) -> pd.DataFrame:
    return pd.DataFrame(
        [
            _run("ls", "candidate_ls", fixed),
            _run("viral", "candidate_viral", mobile),
        ]
    )


def _cross_dock_run_summary(ls_on_viral: Path, viral_on_ls: Path) -> pd.DataFrame:
    return pd.DataFrame(
        [
            _run(
                "ls_tcr_on_viral_pmhc",
                "candidate_ls_on_viral",
                ls_on_viral,
                peptide="LLW",
                target_label="RNF43-3 TCR on YFV pMHC",
            ),
            _run(
                "viral_tcr_on_ls_pmhc",
                "candidate_viral_on_ls",
                viral_on_ls,
                peptide="TQL",
                target_label="YFV TCR on RNF43-3 pMHC",
            ),
        ]
    )


def _cross_dock_summary() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "candidate_id": "candidate",
                "structure_context": "ls_tcr_on_viral_pmhc",
                "model_input_id": "candidate_ls_on_viral",
                "structure_confidence": 0.85,
                "iptm": 0.8,
                "cdr3b_peptide_position_jaccard_to_native_source": 0.6,
            },
            {
                "candidate_id": "candidate",
                "structure_context": "viral_tcr_on_ls_pmhc",
                "model_input_id": "candidate_viral_on_ls",
                "structure_confidence": 0.86,
                "iptm": 0.83,
                "cdr3b_peptide_position_jaccard_to_native_source": 0.7,
            },
        ]
    )


def _decoy_run(
    decoy_kind: str,
    target_candidate_id: str,
    target_pmhc_label: str,
    peptide: str,
    structure_confidence: float,
    iptm: float,
    download_status: str = "downloaded",
) -> dict[str, object]:
    target_context = (
        "viral" if decoy_kind == "ls_tcr_on_decoy_viral_pmhc" else "ls"
    )
    return {
        "selection_rank": 1,
        "decoy_kind": decoy_kind,
        "source_candidate_id": "candidate",
        "target_pmhc_candidate_id": target_candidate_id,
        "source_tcr_context": (
            "ls" if decoy_kind == "ls_tcr_on_decoy_viral_pmhc" else "viral"
        ),
        "target_pmhc_context": target_context,
        "source_candidate_tier": "exact_vj_reuse",
        "source_triage_score": 12,
        "ls_clone_id": "clone",
        "ls_epitope": "RNF43-3",
        "viral_antigen_species": "YFV",
        "source_tcr_label": "RNF43-3",
        "target_pmhc_label": target_pmhc_label,
        "peptide": peptide,
        "hla": "HLA-A*02:01",
        "model_input_id": f"candidate_{decoy_kind}_{target_candidate_id}",
        "download_status": download_status,
        "boltz_status": "succeeded",
        "predicted_cif": "prediction.cif" if download_status == "downloaded" else "",
        "structure_confidence": structure_confidence,
        "iptm": iptm,
    }


def _run(
    target_context: str,
    model_input_id: str,
    cif: Path,
    peptide: str = "TQL",
    target_label: str | None = None,
) -> dict[str, object]:
    return {
        "selection_rank": 1,
        "candidate_id": "candidate",
        "target_context": target_context,
        "candidate_tier": "exact_vj_reuse",
        "triage_score": 12,
        "ls_clone_id": "clone",
        "ls_epitope": "RNF43-3",
        "viral_antigen_species": "YFV",
        "target_label": (
            target_label
            if target_label is not None
            else ("RNF43-3" if target_context == "ls" else "YFV")
        ),
        "hla": "HLA-A*02:01",
        "model_input_id": model_input_id,
        "peptide": peptide,
        "download_status": "downloaded",
        "boltz_status": "succeeded",
        "boltz_run_name": f"run_{model_input_id}",
        "structure_confidence": 0.95,
        "iptm": 0.94,
        "predicted_cif": cif.as_posix(),
    }


def _model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "model_input_id": "candidate_ls",
                "cdr3a": "AA",
                "cdr3b": "BB",
                "tcr_alpha_variable_sequence": "MAAT",
                "tcr_beta_variable_sequence": "MBBT",
            },
            {
                "model_input_id": "candidate_viral",
                "cdr3a": "CC",
                "cdr3b": "BB",
                "tcr_alpha_variable_sequence": "MCCT",
                "tcr_beta_variable_sequence": "MBBT",
            },
        ]
    )


def _cross_dock_model_inputs() -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "model_input_id": "candidate_ls_on_viral",
                "cdr3a": "AA",
                "cdr3b": "BB",
                "tcr_alpha_variable_sequence": "MAAT",
                "tcr_beta_variable_sequence": "MBBT",
            },
            {
                "model_input_id": "candidate_viral_on_ls",
                "cdr3a": "CC",
                "cdr3b": "BB",
                "tcr_alpha_variable_sequence": "MCCT",
                "tcr_beta_variable_sequence": "MBBT",
            },
        ]
    )


def _write_cif(path: Path, shift: float = 0) -> None:
    rows = [
        ("A", 1, 0, 0, 0),
        ("A", 2, 2, 0, 0),
        ("B", 1, 0, 2, 0),
        ("C", 1, 0, 0, 2),
        ("C", 2, 2, 0, 2),
        ("D", 1, 0, 0, 4),
        ("D", 2, 1, 0, 4),
        ("D", 3, 2, 0, 4),
        ("D", 4, 3, 0, 4),
        ("E", 1, 0, 2, 4),
        ("E", 2, 1, 2, 4),
        ("E", 3, 2, 2, 4),
        ("E", 4, 3, 2, 4),
    ]
    atom_rows = [
        (
            f"ATOM {atom_id} C CA . GLY {residue} {residue} ? {chain} "
            f"{x + shift:.3f} {y:.3f} {z:.3f} 1 1 {chain} GLY 90 1"
        )
        for atom_id, (chain, residue, x, y, z) in enumerate(rows, start=1)
    ]
    path.write_text(
        "\n".join(
            [
                "data_model",
                "#",
                "loop_",
                "_atom_site.group_PDB",
                "_atom_site.id",
                "_atom_site.type_symbol",
                "_atom_site.label_atom_id",
                "_atom_site.label_alt_id",
                "_atom_site.label_comp_id",
                "_atom_site.label_seq_id",
                "_atom_site.auth_seq_id",
                "_atom_site.pdbx_PDB_ins_code",
                "_atom_site.label_asym_id",
                "_atom_site.Cartn_x",
                "_atom_site.Cartn_y",
                "_atom_site.Cartn_z",
                "_atom_site.occupancy",
                "_atom_site.label_entity_id",
                "_atom_site.auth_asym_id",
                "_atom_site.auth_comp_id",
                "_atom_site.B_iso_or_equiv",
                "_atom_site.pdbx_PDB_model_num",
                *atom_rows,
                "#",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
