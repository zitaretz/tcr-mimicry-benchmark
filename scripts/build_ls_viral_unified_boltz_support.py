"""Build unified first-batch plus Deng-supported Boltz specificity summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

from tcrmimicry.clinical import (
    build_structure_decoy_clone_clinical_context,
    build_structure_decoy_clone_decisions,
    build_structure_decoy_evidence_atlas,
    build_unified_structure_decoy_clinical_context,
)
from tcrmimicry.figures import (
    plot_structure_decoy_clinical_context,
    plot_structure_decoy_clone_clinical_context,
    plot_structure_decoy_clone_decisions,
    save_structure_decoy_clinical_figure,
    save_structure_decoy_clone_clinical_figure,
    save_structure_decoy_clone_decision_figure,
)
from tcrmimicry.io import read_table
from tcrmimicry.report import (
    render_structure_decoy_clinical_markdown,
    render_structure_decoy_clone_clinical_markdown,
    render_structure_decoy_evidence_atlas_markdown,
)
from tcrmimicry.structures import (
    build_unified_boltz_decoy_null,
    plot_unified_boltz_decoy_null,
    save_boltz_decoy_null_figure,
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--first-batch-decoy-clinical-context",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_clinical_context.tsv"),
        help="First-batch Boltz decoy plus clinical context TSV.",
    )
    parser.add_argument(
        "--first-batch-decoy-null",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_decoy_null.tsv"),
        help="First-batch observed-vs-decoy Boltz null TSV.",
    )
    parser.add_argument(
        "--candidate-clinical-overlap",
        type=Path,
        default=Path("results/tables/ls_viral_candidate_clinical_overlap.tsv"),
        help="Ranked LS-vs-viral candidate clinical overlap TSV.",
    )
    parser.add_argument(
        "--clinical-clone-summary",
        type=Path,
        default=Path("results/tables/ls_viral_clinical_clone_summary.tsv"),
        help="Clone-level LS-vs-viral clinical summary TSV.",
    )
    parser.add_argument(
        "--deng-decoy-null",
        type=Path,
        default=Path("results/tables/deng_boltz_decoy_null.tsv"),
        help="Deng-priority observed-vs-decoy Boltz null TSV.",
    )
    parser.add_argument(
        "--out-candidates",
        type=Path,
        default=Path(
            "results/tables/ls_viral_unified_boltz_decoy_clinical_context.tsv"
        ),
        help="Output unified candidate-level Boltz support TSV.",
    )
    parser.add_argument(
        "--out-clones",
        type=Path,
        default=Path(
            "results/tables/ls_viral_unified_boltz_decoy_clone_clinical_context.tsv"
        ),
        help="Output unified clone-level Boltz support TSV.",
    )
    parser.add_argument(
        "--out-candidate-figure",
        type=Path,
        default=Path(
            "results/figures/ls_viral_unified_boltz_decoy_clinical_context.png"
        ),
        help="Output unified candidate-level Boltz support PNG.",
    )
    parser.add_argument(
        "--out-clone-figure",
        type=Path,
        default=Path(
            "results/figures/ls_viral_unified_boltz_decoy_clone_clinical_context.png"
        ),
        help="Output unified clone-level Boltz support PNG.",
    )
    parser.add_argument(
        "--out-clone-decisions",
        type=Path,
        default=Path("results/tables/ls_viral_unified_boltz_clone_decisions.tsv"),
        help="Output compact clone-level Boltz support decision TSV.",
    )
    parser.add_argument(
        "--out-clone-decision-figure",
        type=Path,
        default=Path("results/figures/ls_viral_unified_boltz_clone_decisions.png"),
        help="Output compact clone-level Boltz support decision PNG.",
    )
    parser.add_argument(
        "--out-unified-decoy-null",
        type=Path,
        default=Path("results/tables/ls_viral_unified_boltz_decoy_null.tsv"),
        help="Output unified observed-vs-decoy Boltz null TSV.",
    )
    parser.add_argument(
        "--out-unified-decoy-null-figure",
        type=Path,
        default=Path("results/figures/ls_viral_unified_boltz_decoy_null.png"),
        help="Output unified observed-vs-decoy Boltz null PNG.",
    )
    parser.add_argument(
        "--out-evidence-atlas",
        type=Path,
        default=Path("results/tables/ls_viral_boltz_evidence_atlas.tsv"),
        help="Output ranked LS/viral Boltz evidence atlas TSV.",
    )
    parser.add_argument(
        "--out-candidate-report",
        type=Path,
        default=Path(
            "results/reports/ls_viral_unified_boltz_decoy_clinical_context.md"
        ),
        help="Output unified candidate-level Boltz support Markdown report.",
    )
    parser.add_argument(
        "--out-clone-report",
        type=Path,
        default=Path(
            "results/reports/ls_viral_unified_boltz_decoy_clone_clinical_context.md"
        ),
        help="Output unified clone-level Boltz support Markdown report.",
    )
    parser.add_argument(
        "--out-evidence-atlas-report",
        type=Path,
        default=Path("results/reports/ls_viral_boltz_evidence_atlas.md"),
        help="Output ranked LS/viral Boltz evidence atlas Markdown report.",
    )
    args = parser.parse_args()

    deng_decoy_null = read_table(args.deng_decoy_null)
    unified_decoy_null = build_unified_boltz_decoy_null(
        first_batch_decoy_null=read_table(args.first_batch_decoy_null),
        deng_decoy_null=deng_decoy_null,
    )
    candidate_context = build_unified_structure_decoy_clinical_context(
        first_batch_decoy_context=read_table(args.first_batch_decoy_clinical_context),
        candidate_clinical_overlap=read_table(args.candidate_clinical_overlap),
        additional_boltz_decoy_null=deng_decoy_null,
    )
    clone_context = build_structure_decoy_clone_clinical_context(
        clinical_clone_summary=read_table(args.clinical_clone_summary),
        structure_decoy_clinical_context=candidate_context,
    )
    clone_decisions = build_structure_decoy_clone_decisions(clone_context)
    evidence_atlas = build_structure_decoy_evidence_atlas(
        structure_decoy_clinical_context=candidate_context,
        boltz_decoy_null=unified_decoy_null,
    )

    args.out_candidates.parent.mkdir(parents=True, exist_ok=True)
    candidate_context.to_csv(args.out_candidates, sep="\t", index=False)

    args.out_clones.parent.mkdir(parents=True, exist_ok=True)
    clone_context.to_csv(args.out_clones, sep="\t", index=False)

    args.out_clone_decisions.parent.mkdir(parents=True, exist_ok=True)
    clone_decisions.to_csv(args.out_clone_decisions, sep="\t", index=False)

    args.out_unified_decoy_null.parent.mkdir(parents=True, exist_ok=True)
    unified_decoy_null.to_csv(args.out_unified_decoy_null, sep="\t", index=False)

    args.out_evidence_atlas.parent.mkdir(parents=True, exist_ok=True)
    evidence_atlas.to_csv(args.out_evidence_atlas, sep="\t", index=False)

    if not candidate_context.empty:
        candidate_figure = plot_structure_decoy_clinical_context(candidate_context)
        save_structure_decoy_clinical_figure(
            candidate_figure,
            args.out_candidate_figure,
        )

    if not clone_context.empty:
        clone_figure = plot_structure_decoy_clone_clinical_context(clone_context)
        save_structure_decoy_clone_clinical_figure(
            clone_figure,
            args.out_clone_figure,
        )

    if not clone_decisions.empty:
        decision_figure = plot_structure_decoy_clone_decisions(clone_decisions)
        save_structure_decoy_clone_decision_figure(
            decision_figure,
            args.out_clone_decision_figure,
        )

    if not unified_decoy_null.empty:
        decoy_null_figure = plot_unified_boltz_decoy_null(unified_decoy_null)
        save_boltz_decoy_null_figure(
            decoy_null_figure,
            args.out_unified_decoy_null_figure,
        )

    args.out_candidate_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_candidate_report.write_text(
        render_structure_decoy_clinical_markdown(
            candidate_context,
            figure_path="../figures/ls_viral_unified_boltz_decoy_clinical_context.png",
        ),
        encoding="utf-8",
    )
    args.out_clone_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_clone_report.write_text(
        render_structure_decoy_clone_clinical_markdown(
            clone_context,
            figure_path=(
                "../figures/"
                "ls_viral_unified_boltz_decoy_clone_clinical_context.png"
            ),
        ),
        encoding="utf-8",
    )
    args.out_evidence_atlas_report.parent.mkdir(parents=True, exist_ok=True)
    args.out_evidence_atlas_report.write_text(
        render_structure_decoy_evidence_atlas_markdown(evidence_atlas),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
