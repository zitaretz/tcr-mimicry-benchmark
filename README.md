# TCR mimicry benchmark

Benchmark and discovery workspace for viral-to-tumor TCR cross-reactivity.

The first milestone is deliberately small: normalize the Lynch syndrome
frameshift-neoantigen TCR data into a single schema, then compare those TCRs
against viral specificity datasets with HLA-aware, generation-probability-aware
baselines before training any model.

## Results at a glance

**Question.** Do validated Lynch syndrome frameshift-neoantigen TCRs have
public viral-specific neighbours that could mark pathogen-primed clones able to
cross-recognize shared MMRd tumour antigens?

**Approach.** The benchmark normalizes LS neoantigen-specific TCRs, compares
them with viral specificity data using HLA-aware nearest-neighbour screens,
generation-probability-aware negative controls, matched recurrent-clone nulls
and sensitivity analyses, then sends the paired-alpha-beta shortlist through
Boltz TCR-pMHC modelling with matched wrong-pMHC decoys.

**Main LS result so far.** A broad recurrent LS beta-chain scan found 957
viral-neighbour beta groups among 2,544 recurrent LS beta groups. Those
viral-neighbour groups are enriched in LS blood/PBMC source labels after an
epitope/HLA/source-matched null: any blood was 283/957 observed versus 233/957
at the null median, survivor blood was 210/957 versus 183/957 and previvor
blood was 209/957 versus 188/957 (`p_ge = 0.000999` for all three). The
tumour/adenoma overlap is still sparse, at 15/957 observed versus 13/957 at the
matched-null median (`p_ge = 0.0669`), so this is a blood-repertoire signal,
not yet an outcome-matched protection result.

![Matched recurrent LS viral-neighbour blood signal](docs/figures/ls_recurrent_viral_robustness_dashboard.png)

**Structural filter.** A paired-alpha-beta shortlist produced 20 LS/viral
candidates. Completed Boltz runs currently cover nine candidates with matched
wrong-pMHC decoys; seven have observed LS/viral cross-docks. At the clone
level, four of 10 LS clones have at least one observed LS/viral cross-dock that
beats every matched wrong-pMHC decoy by ipTM, one clone is contested by a
decoy, two clones only have decoy runs so far, and three remain untested. The
short interpretation is in [`docs/ls_structure_result.md`](docs/ls_structure_result.md).

![Clone-level Boltz decoy specificity with LS clinical context](docs/figures/ls_viral_structure_support.png)

![Unified Boltz observed cross-docks versus wrong-pMHC decoys](docs/figures/ls_viral_unified_boltz_decoy_null.png)

**Cancer-vaccine check.** Public paired-alpha-beta TCR data from the PDAC
autogene-cevumeran study did not show viral-beta enrichment among CTMS1 clones
already seen before vaccination: 188/610 pre-existing post-vaccine clones
versus 7,674/24,068 clones not seen pre-vaccine had exact or one-edit VDJdb
viral beta-chain neighbours (`Fisher p = 0.598`).

## Readable summaries

- [`docs/current_results.md`](docs/current_results.md) explains what the LS,
  Deng/Vilar, MMRd CRC, vaccine and ICB analyses do and do not show.
- [`docs/project_brief.md`](docs/project_brief.md) is a one-page scientific
  narrative for PI/application readers.
- [`docs/ls_structure_result.md`](docs/ls_structure_result.md) summarizes the
  RNF43-3/YFV, RNF43-3/CMV and TGFBR2-4/EBV Boltz wrong-pMHC structure triage.
- [`docs/modeling_strategy.md`](docs/modeling_strategy.md) separates the
  current sequence/null/Boltz evidence stack from a future supervised mimicry
  model.
- [`docs/README.md`](docs/README.md) links the short human-readable documents
  that are kept in git.

## Reproduce the local outputs

```bash
source .venv/bin/activate
python scripts/rebuild_local_outputs.py
python scripts/check_rebuilt_outputs.py
```

## Initial scope

- **Disease context:** Lynch syndrome / MMRd shared frameshift neoantigens
- **HLA alleles:** HLA-A\*02:01 and HLA-B\*07:02
- **Seed antigens:** RNF43-2, RNF43-3, TGFBR2-4, BMPR2, MSH3
- **First outputs:**
  - GEO and supplement inventory for GSE313246/GSE313248
  - normalized LS neoantigen-specific TCR table
  - curated cross-reactivity benchmark with positives and hard negatives

## Layout

```text
data/
  raw/         # downloaded GEO/supplement/database files, ignored by git
  interim/     # parsed intermediate files, ignored by git
  processed/   # rebuilt analysis tables, ignored by git by default
  references/  # small hand-curated manifests and benchmark tables
docs/
notebooks/
results/
  figures/
  reports/
  tables/
scripts/
src/tcrmimicry/
tests/
```

## Development

Create an environment with the Homebrew Python, install the package, then run
the tests. The system `python3` may point at an older Miniconda Python that is
too old for the JupyterLab stack.

```bash
/opt/homebrew/bin/python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
pytest
jupyter-lab
```

## Local rebuild

After the raw supplement workbooks and viral TCR sources are cached, rebuild the
LS-vs-viral benchmark and literature-case TSVs and PNGs in dependency order:

```bash
python scripts/rebuild_local_outputs.py
python scripts/check_rebuilt_outputs.py
```

Use the fetch scripts below only when the raw ignored caches need to be
refreshed.

## Cancer-vaccine TCR dataset inventory

Rank candidate neoantigen-vaccine TCR datasets by whether they can test
pre-vaccine viral-memory recall of post-vaccine tumour-specific clones:

```bash
python scripts/build_vaccine_tcr_dataset_triage.py
```

This writes `results/tables/cancer_vaccine_tcr_dataset_triage.tsv`.

## ICB TCRi dataset inventory

Track the public TCRi ICB reanalysis cohorts and inspect the Zenodo deposit for
files likely to contain the GSE176022 NSCLC MANA/ViraFEST clonotypes:

```bash
python scripts/fetch_tcri_zenodo_manifest.py
python scripts/build_tcri_zenodo_archive_inventory.py
python scripts/extract_tcri_figure4_clonotypes.py
python scripts/build_tcri_nsclc_figure4_response_context.py
python scripts/build_tcri_nsclc_mana_viral_distances.py
python scripts/build_tcri_nsclc_antigen_state_context.py
```

The first step writes `data/references/tcri_zenodo_files.tsv`. Download
`tcri_deposit.tar.gz` to `data/raw/zenodo/tcri/21723747/` before the second
step; it writes `results/tables/tcri_zenodo_archive_files.tsv` and
`results/tables/tcri_nsclc_candidate_files.tsv`. The final step extracts the
embedded Figure 4 NSCLC MANA/ViraFEST clonotype table to
`data/processed/tcri_nsclc_figure4_clonotypes.tsv`. After extracting
`smith_chkpt.h5ad` from the Zenodo tarball, the response-context step joins
those beta chains to filtered H5AD cells and writes
`data/processed/tcri_nsclc_figure4_cell_context.tsv` plus
`results/tables/tcri_nsclc_figure4_patient_summary.tsv`. The beta-distance
step computes each matched MANA beta chain's nearest same-patient viral
beta-chain distance and writes
`results/tables/tcri_nsclc_mana_viral_distances.tsv`,
`results/tables/tcri_nsclc_mana_viral_patient_summary.tsv`, and
`results/figures/tcri_nsclc_mana_viral_distances.png`. It also compares the
observed same-patient distances with cross-patient viral beta-chain draws in
`results/tables/tcri_nsclc_mana_viral_distance_null_summary.tsv` and
`results/figures/tcri_nsclc_mana_viral_distance_null.png`. The antigen-state
step summarizes matched MANA versus viral cells by patient and response using
clone-normalized cell-type fractions, then writes
`results/tables/tcri_nsclc_antigen_cell_type_composition.tsv`,
`results/tables/tcri_nsclc_antigen_cell_type_response_summary.tsv`, and
`results/figures/tcri_nsclc_antigen_cell_type_context.png`.
`scripts/build_tcri_nsclc_public_viral_overlay.py` overlays those matched
MANA/ViraFEST beta chains onto public viral beta-chain references, flags exact
beta-chain reuse with annotated public viral HLA restrictions, and writes a
per-clonotype table, strict exact-HLA diversity summary, and cell-weighted
normalized plot to `results/tables/tcri_nsclc_public_viral_overlay.tsv`,
`results/tables/tcri_nsclc_public_viral_diversity.tsv`, and
`results/figures/tcri_nsclc_public_viral_overlay.png`.
`scripts/build_tcri_all_cell_public_viral_prepost.py` broadens that same public
viral-beta overlay to all measured pre/post T cells from the Yost and Zhang
TCRi H5ADs, and `scripts/build_tcri_prepost_diversity_summary.py` turns the
per-timepoint output into paired post-minus-pre patient deltas summarized by
response. It also writes 100-cell rarefied expected-richness tables, pairing
only patient timepoints with at least that many cells so every pre/post delta is
read on the same cell-depth scale, plus
`results/figures/tcri_all_cell_rarefied_prepost.png`.

Fetch the public TG4050 HNSCC GEO metadata to check whether `GSE327189`
exposes the tetramer-positive scTCR contigs and feature barcodes needed for
clone-to-neoepitope mapping:

```bash
python scripts/fetch_geo_metadata.py \
  --accessions data/references/hnscc_tg4050_geo_accessions.tsv \
  --raw-dir data/raw/geo/hnscc_tg4050 \
  --out-dir results/tables \
  --prefix hnscc_tg4050_geo
```

This writes generic `results/tables/hnscc_tg4050_geo_*` inventory tables.

Once the GEO supplementary CITE-seq files and Nature source workbooks are
cached, extract paired TG4050 antigen-tagged TCRs and audit whether those public
tags expose exact structure-modeling inputs:

```bash
python scripts/build_hnscc_tg4050_tcrs.py
python scripts/build_hnscc_tg4050_epitope_hla_audit.py
```

These write `data/processed/hnscc_tg4050_paired_tcrs.tsv`,
`results/tables/hnscc_tg4050_antigen_tcr_summary.tsv`,
`results/tables/hnscc_tg4050_nature_tetramer_map.tsv`, and
`results/tables/hnscc_tg4050_epitope_hla_audit.tsv`.

Fetch the public autogene-cevumeran GEO metadata and summarize the sample-level
and patient-level GSE222011 scTCR/GEX access:

```bash
python scripts/fetch_geo_metadata.py \
  --accessions data/references/pdac_vaccine_geo_accessions.tsv \
  --raw-dir data/raw/geo/pdac_vaccine \
  --out-dir results/tables \
  --prefix pdac_vaccine_geo
python scripts/build_pdac_vaccine_access_report.py
```

This writes `results/tables/pdac_vaccine_geo_sample_access.tsv` and
`results/tables/pdac_vaccine_geo_patient_access.tsv`.

Download the public GSE222011 TCR contig CSVs, normalize paired alpha-beta
chains, and count exact post-vaccine clonotypes that were already seen in a
pre-vaccine sample:

```bash
python scripts/fetch_pdac_vaccine_tcr_contigs.py
python scripts/build_pdac_vaccine_tcrs.py
python scripts/build_pdac_vaccine_preexisting_summary.py
python scripts/build_pdac_vaccine_viral_trajectory.py
python scripts/build_pdac_vaccine_recall_enrichment.py
python scripts/build_pdac_vaccine_recall_expansion_sensitivity.py
```

This writes `data/processed/pdac_vaccine_paired_tcrs.tsv`,
`results/tables/pdac_vaccine_tcr_sample_summary.tsv`, and
`results/tables/pdac_vaccine_preexisting_clone_summary.tsv`. The viral
trajectory script additionally writes
`results/tables/pdac_vaccine_viral_trajectory.tsv` and
`results/figures/pdac_vaccine_viral_trajectory.png`; the recall enrichment
scripts write `results/tables/pdac_vaccine_recall_viral_enrichment.tsv` and
`results/tables/pdac_vaccine_recall_expansion_sensitivity.tsv`.

## GEO inventory

Fetch the Lynch syndrome GEO Series records and their linked sample metadata:

```bash
python scripts/fetch_geo_metadata.py
```

This writes cached SOFT records under `data/raw/geo/` and parsed summaries under
`results/tables/`. Both locations are ignored by git because they can be
rebuilt.

Build paired barcode-level alpha-beta TCR tables from the Duzagac single-cell
10x VDJ outputs linked from the GEO inventory:

```bash
python scripts/build_duzagac_single_cell_tcrs.py
```

This reads `GSE313246` TCR contig CSVs matched to the sibling `GSE313248`
scRNA samples and writes normalized paired-cell rows under `data/processed/`
plus a per-sample yield summary under `results/tables/`.

After the broad recurrent viral-neighbor beta groups are built, score the
Duzagac barcode-level TCRs against their exact CDR3-beta/V/J keys:

```bash
python scripts/build_duzagac_single_cell_beta_group_score.py
```

This writes per-cell beta-group matches and sample/status summaries under
`results/tables/`.

Compare each Duzagac antigen-sorted well to that same patient's pan-T well for
the same recurrent viral-neighbor LS beta groups:

```bash
python scripts/build_duzagac_antigen_pan_t_enrichment.py
python scripts/build_duzagac_antigen_beta_group_drivers.py
python scripts/build_duzagac_antigen_beta_group_driver_figure.py
python scripts/build_duzagac_antigen_pan_t_figure.py
```

This writes target-level and LS-status enrichment summaries under
`results/tables/`.

Check whether the paired VDJ barcodes are ready to join against the public
GSE313248 scRNA Seurat object for cell-state scoring:

```bash
python scripts/build_duzagac_gex_state_readiness.py
```

This writes `results/tables/duzagac_gex_state_readiness.tsv`.

Download the public GSE313248 Seurat object and export its cell-level metadata:

```bash
python scripts/fetch_duzagac_seurat_object.py
/usr/local/bin/Rscript scripts/export_duzagac_seurat_metadata.R \
  data/raw/geo/supplementary/GSE313248_seurat_object.RDS \
  data/processed/duzagac_gex_cell_metadata.tsv \
  results/tables/duzagac_seurat_object_summary.tsv
python scripts/build_duzagac_tcr_state_join.py
python scripts/build_duzagac_tcr_state_signal.py
python scripts/build_duzagac_tcr_clonotype_state_signal.py
python scripts/build_duzagac_antigen_beta_group_driver_states.py
python scripts/build_duzagac_antigen_beta_group_well_modes.py
python scripts/build_duzagac_antigen_beta_group_well_mode_figure.py
python scripts/build_duzagac_antigen_beta_group_driver_state_enrichment.py
python scripts/build_duzagac_antigen_beta_group_driver_state_enrichment_figure.py
python scripts/build_duzagac_antigen_beta_group_driver_state_figure.py
python scripts/build_duzagac_tcr_state_figure.py
python scripts/build_duzagac_single_cell_report.py
```

The RDS is about 7.4 GB and is ignored by git.

## Supplement inventory

Fetch the Lynch syndrome supplemental Excel workbooks and summarize their sheets:

```bash
python scripts/fetch_ls_supplements.py
```

This writes cached workbooks under `data/raw/supplements/duzagac_2026/` and
the parsed workbook/sheet inventory under `results/tables/`.

## Deng/Vilar bulk LS TCRseq

Fetch the Zenodo file manifest for the large Deng/Vilar bulk TCR-beta archive:

```bash
python scripts/fetch_deng_cohort.py
```

This writes `data/references/deng_zenodo.tsv`. Add `--download` to cache the
3.55 GB `AB-TCR_ALL_277_samples.zip` under `data/raw/deng_2025/`.

After the ZIP is cached, inspect its sample members and normalize productive
Adaptive immunoSEQ beta-chain rows:

```bash
python scripts/build_deng_archive_inventory.py
python scripts/normalize_deng_tcr_beta.py
```

These write one-row-per-sample and archive-member inventories, plus
`data/processed/deng_tcr_beta.tsv` for downstream LS-viral beta-burden scoring.

After broad recurrent viral-neighbor beta groups are built, score the 277
Deng/Vilar blood samples against exact LS and public-viral CDR3-beta/V/J keys:

```bash
python scripts/build_deng_beta_atlas_score.py
```

This streams the normalized 35M-row beta table in chunks and writes a compact
per-sample burden TSV and PNG under `results/`.

Fetch the Deng/Vilar Supplementary Data 12 metadata and attach true cohort
status and PBMC/whole-blood material labels to the exact beta-burden rows:

```bash
python scripts/fetch_deng_sample_metadata.py
python scripts/build_deng_beta_atlas_cohort_report.py
```

These write normalized metadata under `data/processed/` and cohort-level beta
burden tables and plots under `results/`.

To keep exact beta-chain reuse separate from antigen-presentation plausibility,
rescore the Deng/Vilar beta rows against each donor's HLA-A and HLA-B calls:

```bash
python scripts/build_deng_hla_compatible_beta_burden.py
```

This writes HLA-compatible exact-match burdens, a compact table of matched LS
epitopes with `donor_has_hla` flags, and a cohort-stratified PNG under
`results/`.

Summarize the HLA-compatible hits by LS epitope, restricting HLA, and
Deng/Vilar cohort:

```bash
python scripts/build_deng_hla_epitope_summary.py
```

This writes epitope-level and cohort-by-epitope TSVs plus an LS epitope source
plot under `results/`.

Inspect which exact recurrent LS beta groups drive those HLA-compatible
epitope hits:

```bash
python scripts/build_deng_hla_beta_group_summary.py
```

This writes `results/tables/deng_beta_atlas_hla_beta_group_summary.tsv` and a
top RNF43-3/TGFBR2-4 beta-group plot under `results/`.

Rank the Deng-supported candidate pairs to decide which LS-vs-viral TCR-pMHC
structures to model next:

```bash
python scripts/build_deng_structure_priority_queue.py
```

This writes `results/tables/deng_structure_priority_queue.tsv` and
`results/figures/deng_structure_priority_queue.png`.

Build ready Boltz JSON payloads for the top Deng-supported unmodeled native
LS/viral structures:

```bash
python scripts/build_deng_boltz_append_batch.py
```

By default this writes `results/tables/deng_boltz_append_batch.tsv` and
payloads under `results/model_inputs/ls_viral_tcr_pmhc/boltz_deng_priority/`
for the top non-CMV pair and the top two public-CMV controls.

Summarize local run folders for that append batch, keeping the Deng support
rank and exact beta-group metadata next to each Boltz job status:

```bash
python scripts/build_deng_boltz_append_run_summary.py
```

This writes `results/tables/deng_boltz_append_run_summary.tsv`.

Extract native CDR3-to-peptide contact footprints for those Deng structures:

```bash
python scripts/build_deng_boltz_append_contacts.py
```

This writes native atom-contact, contact-overlap, and footprint PNG outputs
under `results/`.

Build reciprocal cross-dock payloads for the same Deng-supported pairs, then
summarize completed Boltz downloads and contact-footprint preservation:

```bash
python scripts/build_deng_boltz_cross_dock_batch.py
python scripts/build_deng_boltz_cross_dock_run_summary.py
python scripts/build_deng_boltz_cross_dock_contacts.py
python scripts/build_deng_boltz_decision_summary.py
```

These write the Deng cross-dock manifest, run summary, contact-preservation
tables, compact decision TSV, Markdown report, and PNG summaries under
`results/`.

Build a small same-HLA wrong-pMHC null for those Deng cross-docks:

```bash
python scripts/build_deng_boltz_decoy_batch.py
python scripts/build_deng_boltz_decoy_submit_batch.py
python scripts/build_deng_boltz_decoy_run_summary.py
python scripts/build_deng_boltz_decoy_null.py
python scripts/build_deng_boltz_decoy_null_report.py
```

The first two commands write Boltz JSON payloads and a capped submission
manifest; after those jobs are downloaded, the remaining commands write the
observed-vs-decoy TSV, PNG, and Markdown report under `results/`.

## MMRd CRC immuneACCESS tumour overlap

After immuneACCESS exports for the public MMRd colorectal tumour TCR-beta
repertoires are downloaded as one TSV per sample under
`data/raw/immuneaccess/mmrd_crc/`, normalize the productive TCR-beta rows and
match them to the recurrent LS viral-neighbour beta groups:

```bash
python scripts/normalize_mmrd_crc_immuneaccess.py
python scripts/build_mmrd_crc_recurrent_overlap.py
```

These write `data/processed/mmrd_crc_tcr_beta.tsv`,
`results/tables/mmrd_crc_ls_viral_overlap.tsv`, and
`results/tables/mmrd_crc_ls_viral_overlap_summary.tsv`. The overlap is an exact
CDR3-beta/TRBV/TRBJ tumour-side check against MMRd CRC bulk repertoires, not a
paired-alpha-beta specificity assay.

## SOTON dMMR CRC VDJServer overlap

Fetch the public SOTON dMMR CRC tumour/adjacent-normal TRB repertoires from
VDJServer's AIRR Data Commons API, normalize productive TCR-beta rows, and
match them to the recurrent LS viral-neighbour beta groups:

```bash
python scripts/fetch_soton_vdjserver_tcrb.py
python scripts/normalize_soton_vdjserver_tcrb.py
python scripts/build_soton_dmmr_crc_recurrent_overlap.py
python scripts/build_soton_dmmr_crc_sample_context.py
python scripts/build_soton_dmmr_crc_overlap_figure.py
```

These write `data/references/soton_dmmr_crc_samples.tsv`,
`data/raw/vdjserver/soton_dmmr_crc/soton_trb_rearrangements.tsv.gz`,
`data/processed/soton_dmmr_crc_tcr_beta.tsv`,
`results/tables/soton_dmmr_crc_ls_viral_overlap.tsv`, and
`results/tables/soton_dmmr_crc_ls_viral_overlap_summary.tsv`. The sample-context
step preserves zero-hit samples under `results/tables/soton_dmmr_crc_sample_context.tsv`
and `results/tables/soton_dmmr_crc_sample_type_context.tsv`. The final figure step
renders `results/figures/soton_dmmr_crc_ls_viral_overlap.png`.

## CRC single-cell VDJ background

Fetch the public `GSE164522` colorectal cancer paired VDJ table, normalize
productive paired alpha-beta TCRs by patient and tissue, and compare exact
CDR3-beta/TRBV/TRBJ keys against the recurrent LS viral-neighbour beta groups:

```bash
python scripts/fetch_crc_gse164522_vdj.py
python scripts/normalize_crc_gse164522_vdj.py
python scripts/build_crc_gse164522_recurrent_overlap.py
python scripts/build_crc_gse164522_report.py
```

These write `data/processed/crc_gse164522_paired_tcrs.tsv`,
`results/tables/crc_gse164522_sample_summary.tsv`,
`results/tables/crc_gse164522_ls_viral_overlap.tsv`, and
`results/tables/crc_gse164522_ls_viral_overlap_summary.tsv`, plus a compact
Markdown report under `results/reports/`. `GSE164522` is a generic CRC
single-cell tissue/PBMC background, not a Lynch/MMRd outcome cohort.

## Supplement normalization

Normalize the priority supplement tables into rebuilt analysis TSVs:

```bash
python scripts/normalize_ls_supplements.py
```

This writes LS epitopes, recurrent clonotypes, tissue/MMRd CRC overlap evidence,
validated Jurkat TCRs, and a canonical LS manifest under `data/processed/`.

## Viral TCR references

Fetch the pinned VDJdb release and normalize human MHC-I viral beta-chain
records:

```bash
python scripts/fetch_viral_tcr_sources.py
python scripts/build_viral_tcr_references.py
```

This writes cached VDJdb files under `data/raw/viral/` and the normalized viral
reference table to `data/processed/viral_tcrs.tsv`.

## LS-vs-viral exact matches

Find exact CDR3-beta overlaps between the validated Lynch syndrome TCR manifest
and normalized viral references:

```bash
python scripts/build_ls_viral_exact_matches.py
```

This writes `data/processed/ls_viral_exact_matches.tsv` with LS annotations,
viral annotations, and exact-match flags for HLA, paired CDR3-alpha, and V/J
genes.

## Peptide similarity

Add LS and viral peptide similarity scores to the exact TCR reuse table:

```bash
python scripts/build_ls_viral_peptide_similarity.py
```

This writes `data/processed/ls_viral_peptide_similarity.tsv` with peptide
identity for equal-length pairs and edit-distance similarity for every pair.

## LS-vs-viral near neighbors

Find the nearest non-identical viral CDR3-beta neighbors for each validated
Lynch syndrome TCR among viral TCRs with the same HLA:

```bash
python scripts/build_ls_viral_neighbors.py
```

This writes `data/processed/ls_viral_neighbors.tsv` with the top
edit-distance-ranked viral neighbors and peptide similarity scores.

## LS-vs-viral near-neighbor report

Summarize the nearest-neighbor table into compact per-clone,
per-viral-species, and top-hit report TSVs:

```bash
python scripts/build_ls_viral_neighbor_report.py
```

This writes `ls_viral_neighbor_*` tables under `results/tables/`.

## LS-vs-viral near-neighbor figures

Plot the compact nearest-neighbor report tables:

```bash
python scripts/build_ls_viral_neighbor_figures.py
```

This writes clone-level and viral-species PNGs under `results/figures/`.

## Broad recurrent viral-neighbor scan

Scan every HLA-typed recurrent LS clonotype row from Table S5 for same-HLA
public viral CDR3-beta sequences within edit distance 2:

```bash
python scripts/build_ls_recurrent_viral_neighbors.py
python scripts/build_ls_recurrent_viral_neighbor_report.py
```

This writes the broad exact/near viral-neighbor table under `data/processed/`
and clinical feature-enrichment TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent viral-neighbor null

Shuffle broad viral-neighbor labels within HLA, CDR3-beta length, and
publicness strata:

```bash
python scripts/build_ls_recurrent_viral_stratified_null.py
```

This writes a matched null TSV, PNG, and Markdown report under `results/`.

## Broad recurrent viral-neighbor beta groups

Collapse repeated Table S5 rows to epitope-specific TCR-beta groups and rerun
the same viral-neighbor feature and matched-null readouts:

```bash
python scripts/build_ls_recurrent_viral_beta_groups.py
```

This writes grouped recurrent viral-neighbor TSV, PNG, and Markdown summaries
under `results/`.

## Broad recurrent viral-target strata

Summarize the best public viral target for each recurrent LS TCR-beta group:

```bash
python scripts/build_ls_recurrent_viral_target_strata.py
```

This writes the recurrent viral-target TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent viral-species sensitivity

Rerun the beta-group matched null after withholding each viral species:

```bash
python scripts/build_ls_recurrent_viral_species_sensitivity.py
```

This writes viral-species withholding TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent viral-target sensitivity

Rerun the beta-group matched null after withholding the dominant viral
species-epitope targets:

```bash
python scripts/build_ls_recurrent_viral_target_sensitivity.py
```

This writes viral-target withholding TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent LS-epitope sensitivity

Rerun the beta-group matched null after withholding each LS neoepitope:

```bash
python scripts/build_ls_recurrent_viral_epitope_sensitivity.py
```

This writes LS-epitope withholding TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent discovery-sample burden

Collapse the broad recurrent scan to per-sample beta-group burden:

```bash
python scripts/build_ls_recurrent_viral_sample_burden.py
```

This writes sample-burden TSV, PNG, and Markdown summaries under `results/`.

## Broad recurrent discovery-sample sensitivity

Rerun the beta-group matched null after withholding the discovery samples with
the most viral-neighbor rows, then summarize which clinical labels are
well-supported:

```bash
python scripts/build_ls_recurrent_viral_sample_sensitivity.py
```

This writes sample-withholding TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent VDJdb confidence sensitivity

Rerun the beta-group matched null after dropping low-confidence VDJdb records:

```bash
python scripts/build_ls_recurrent_viral_vdjdb_sensitivity.py
```

This writes VDJdb score-cutoff TSV, PNG, and Markdown summaries under
`results/`.

## Broad recurrent clinical endpoint readiness

Summarize which clinical claims are source annotations in the current scan and
which still need donor-matched outcome data:

```bash
python scripts/build_ls_recurrent_viral_endpoint_readiness.py
```

This writes endpoint-readiness TSV and Markdown summaries under `results/`.

## Broad recurrent viral-neighbor robustness dashboard

Plot the row-level, beta-group, viral-species, LS-epitope, and discovery-sample
robustness checks in one summary figure:

```bash
python scripts/build_ls_recurrent_viral_robustness_dashboard.py
```

This writes `results/figures/ls_recurrent_viral_robustness_dashboard.png`.

## Viral negative controls

Sample deterministic HLA-matched VDJdb viral controls for each validated Lynch
syndrome TCR:

```bash
python scripts/build_ls_viral_negative_controls.py
```

This writes `data/processed/ls_viral_negative_controls.tsv` with viral rows
that match the LS HLA but do not exactly reuse the LS CDR3-beta sequence.

## Descriptive exact-reuse benchmark

Stack exact CDR3-beta reuse hits with HLA-matched controls:

```bash
python scripts/build_ls_viral_benchmark.py
```

This writes `data/processed/ls_viral_benchmark.tsv` with `label = 1` for exact
TCR-reuse hits and `label = 0` for sampled viral controls. The label is defined
from exact CDR3-beta reuse, so this table is a descriptive sanity-check input,
not an independent cross-reactivity benchmark.

## Benchmark summary

Summarize the labeled benchmark for sanity checks:

```bash
python scripts/build_benchmark_summary.py
```

This writes per-clone, HLA, viral-species, and peptide-quantile summary TSVs
under `results/tables/`.

## Benchmark features

Build a numeric feature table for first-pass baseline scoring:

```bash
python scripts/build_benchmark_features.py
```

This writes `data/processed/ls_viral_benchmark_features.tsv` with numeric HLA,
TCR-gene, CDR3 edit-distance, and peptide-similarity features for each labeled
benchmark row. TCR-side similarities are label-definitional diagnostics because
the positive class is exact TCR reuse; the report leaderboard therefore ranks
only peptide-side scores.

## LS-vs-viral near-neighbor signal

Compare each closest HLA-matched viral neighbor against the matching LS clone's
sampled viral controls:

```bash
python scripts/build_ls_viral_neighbor_signal.py
```

This writes `results/tables/ls_viral_neighbor_signal.tsv` with per-clone
nearest-neighbor percentiles against the HLA-matched control distribution.

## LS-vs-viral candidate shortlist

Collapse exact CDR3-beta reuse events and close HLA-matched viral neighbors into
one triaged candidate table:

```bash
python scripts/build_ls_viral_candidate_shortlist.py
```

This writes `results/tables/ls_viral_candidate_shortlist.tsv` with one row per
LS clone, viral epitope, and viral HLA candidate.

## LS-vs-viral clinical overlap

Join the viral-mimicry shortlist back to clinical and tissue-overlap fields from
the validated recurrent Lynch syndrome TCR table:

```bash
python scripts/build_ls_viral_clinical_overlap.py
```

This writes per-candidate, per-clone, and group-level clinical overlap TSVs
under `results/tables/`.

## LS-vs-viral clinical report

Render a compact clinical-context summary for the LS-vs-viral shortlist:

```bash
python scripts/build_ls_viral_clinical_report.py
python scripts/build_ls_viral_clinical_figures.py
```

These write `results/reports/ls_viral_clinical_overlap.md` and
`results/figures/ls_viral_clinical_clone_overlap.png`.

## LS-vs-viral structure readiness

Check what each candidate still needs before a TCR-pMHC structure prediction:

```bash
python scripts/build_ls_viral_structure_readiness.py
```

This writes `results/tables/ls_viral_structure_readiness.tsv`.

## LS-vs-viral structure model plan

Explode each candidate pair into planned LS-side and viral-side TCR-pMHC model
rows:

```bash
python scripts/build_ls_viral_structure_model_plan.py
```

This writes `results/tables/ls_viral_structure_model_plan.tsv`.

## LS-vs-viral structure sequence requirements

Explode each planned TCR-pMHC model into missing alpha, beta, HLA, and B2M
sequence requirements:

```bash
python scripts/build_ls_viral_structure_sequence_requirements.py
```

This writes `results/tables/ls_viral_structure_sequence_requirements.tsv`.

## LS-vs-viral structure sequence targets

Deduplicate per-model sequence requirements into unique alpha, beta, HLA, and
B2M targets to fill:

```bash
python scripts/build_ls_viral_structure_sequence_targets.py
```

This writes `results/tables/ls_viral_structure_sequence_targets.tsv`.

## LS-vs-viral TCR variable sequences

Assemble observed CDR3 loops with IMGT/GENE-DB V and J germline segments:

```bash
python scripts/build_ls_viral_tcr_variable_sequences.py
```

This writes `results/tables/ls_viral_tcr_variable_sequences.tsv`.

## LS-vs-viral structure sequence target summary

Summarize unique structure-sequence targets by sequence type and fill status:

```bash
python scripts/build_ls_viral_structure_sequence_target_summary.py
```

This writes `results/tables/ls_viral_structure_sequence_target_summary.tsv`.

## LS-vs-viral structure model inputs

Join filled alpha, beta, HLA, and B2M sequences back onto the planned
TCR-pMHC rows and write ready AlphaFold 3 JSON plus multichain FASTA files:

```bash
python scripts/build_ls_viral_structure_model_inputs.py
```

This writes `results/tables/ls_viral_structure_model_inputs.tsv` and ready
inputs under `results/model_inputs/ls_viral_tcr_pmhc/`.

## LS-vs-viral structure model input report

Summarize ready AlphaFold 3/FASTA jobs and the model rows still blocked by
missing sequences:

```bash
python scripts/build_ls_viral_structure_model_input_report.py
python scripts/build_ls_viral_structure_model_input_figures.py
```

These write `results/tables/ls_viral_ready_model_inputs.tsv`,
`results/tables/ls_viral_blocked_model_inputs.tsv`, and
`results/figures/model_input_status.png`.

## LS-vs-viral top ready models

Pair candidates where both the LS and viral TCR-pMHC jobs are ready, then
select the first four mirrored pairs for structure prediction:

```bash
python scripts/build_ls_viral_top_ready_models.py
```

This writes `results/tables/ls_viral_ready_model_pairs.tsv` and
`results/tables/ls_viral_top_ready_model_inputs.tsv`.

## LS-vs-viral Boltz first batch

Convert the selected AF3/FASTA model inputs into Boltz structure-and-binding
JSON payloads for the first mirrored LS-vs-viral structure batch:

```bash
python scripts/build_ls_viral_boltz_first_batch.py
```

This writes `results/tables/ls_viral_first_structure_batch.tsv` and ready
Boltz JSON files under `results/model_inputs/ls_viral_tcr_pmhc/boltz/`.

## LS-vs-viral Boltz cross-dock batch

Build swapped Boltz payloads that place each selected TCR on the opposite
peptide/HLA:

```bash
python scripts/build_ls_viral_boltz_cross_dock_batch.py
```

This writes `results/tables/ls_viral_boltz_cross_dock_batch.tsv` and ready
Boltz JSON files under
`results/model_inputs/ls_viral_tcr_pmhc/boltz_cross_dock/`.

## LS-vs-viral Boltz decoy batch

Build same-HLA wrong-pMHC Boltz payloads for the ready LS-vs-viral model
pairs:

```bash
python scripts/build_ls_viral_boltz_decoy_batch.py
```

This writes `results/tables/ls_viral_boltz_decoy_batch.tsv` and ready
decoy Boltz JSON files under
`results/model_inputs/ls_viral_tcr_pmhc/boltz_decoys/`.

## LS-vs-viral Boltz decoy submit batch

Prioritize the matched wrong-pMHC decoys for a first Boltz null run:

```bash
python scripts/build_ls_viral_boltz_decoy_submit_batch.py
```

This writes `results/tables/ls_viral_boltz_decoy_submit_batch.tsv`, with
one `submit_rank` ordering the decoy JSON payloads to run first.

## LS-vs-viral Boltz decoy run summary

Summarize completed wrong-pMHC decoy Boltz downloads:

```bash
python scripts/build_ls_viral_boltz_decoy_run_summary.py
```

This writes `results/tables/ls_viral_boltz_decoy_run_summary.tsv`, retaining
the decoy source and target metadata next to each Boltz score.

## LS-vs-viral Boltz decoy null

Compare observed LS/viral cross-docks with matched wrong-pMHC Boltz decoys:

```bash
python scripts/build_ls_viral_boltz_decoy_null.py
```

This writes `results/tables/ls_viral_boltz_decoy_null.tsv` with the observed
cross-dock score, matched decoy score range, and empirical decoy tail count per
source TCR.

Render the decoy null plot and readable report:

```bash
python scripts/build_ls_viral_boltz_decoy_null_report.py
```

This writes `results/figures/ls_viral_boltz_decoy_null.png` and
`results/reports/ls_viral_boltz_decoy_null.md`.

## LS-vs-viral Boltz run summary

Summarize completed Boltz downloads back onto the first-batch manifest:

```bash
python scripts/build_ls_viral_boltz_run_summary.py
```

This writes `results/tables/ls_viral_boltz_run_summary.tsv` with Boltz job
status, confidence metrics, and local CIF/PAE paths for each selected model.

## LS-vs-viral Boltz pair overlay

After a mirrored LS/viral Boltz pair has been downloaded, align the viral
structure back onto the LS structure by HLA/B2M C-alpha atoms and plot the
first completed pair:

```bash
python scripts/build_ls_viral_boltz_pair_overlay.py
```

This writes `results/tables/ls_viral_boltz_pair_geometry.tsv` with first-pass
peptide and CDR3 geometry metrics plus `results/figures/ls_viral_boltz_first_pair_overlay.png`.

## LS-vs-viral Boltz CDR3 contacts

After a mirrored LS/viral Boltz pair has been downloaded, list CDR3-to-peptide
atom contacts and compare the LS and viral contact footprints:

```bash
python scripts/build_ls_viral_boltz_contacts.py
```

This writes `results/tables/ls_viral_boltz_cdr3_peptide_contacts.tsv` with
atom-level CDR3 alpha/beta peptide contacts plus
`results/tables/ls_viral_boltz_contact_overlap.tsv` with LS-vs-viral contact
overlap summaries and `results/figures/ls_viral_boltz_first_contact_footprint.png`.

## LS-vs-viral native plus cross-dock contacts

After mirrored native and cross-docked LS/viral Boltz jobs have been
downloaded, compare all four structures in one HLA/B2M-aligned frame:

```bash
python scripts/build_ls_viral_boltz_cross_dock_run_summary.py
python scripts/build_ls_viral_boltz_native_cross_dock_contacts.py
```

These write `results/tables/ls_viral_boltz_cross_dock_run_summary.tsv`,
`results/tables/ls_viral_boltz_native_cross_dock_contacts.tsv`,
`results/tables/ls_viral_boltz_native_cross_dock_geometry.tsv`,
`results/tables/ls_viral_boltz_cross_dock_contact_summary.tsv`, and
`results/figures/ls_viral_boltz_native_cross_dock_contacts.png`.

Render a compact RNF43-3/YFV interpretation report that links the native
overlay, native contact footprint, and four-way cross-dock contact grid:

```bash
python scripts/build_ls_viral_boltz_case_report.py
```

This writes `results/reports/ls_viral_boltz_rnf43_yfv_report.md`.

Render a multi-case atlas for every completed native/cross-dock Boltz
candidate:

```bash
python scripts/build_ls_viral_boltz_atlas_report.py
```

This writes `results/reports/ls_viral_boltz_structure_atlas.md`.

Join completed Boltz structure metrics back to clinical context for the full
candidate shortlist:

```bash
python scripts/build_ls_viral_structure_clinical_context.py
```

This writes `results/tables/ls_viral_structure_clinical_context.tsv`.

Render the Boltz decoy-null calls beside LS clinical clone annotations:

```bash
python scripts/build_ls_viral_boltz_decoy_clinical_report.py
```

This writes `results/tables/ls_viral_boltz_decoy_clinical_context.tsv`,
`results/figures/ls_viral_boltz_decoy_clinical_context.png`, and
`results/reports/ls_viral_boltz_decoy_clinical_context.md`.

Collapse those Boltz decoy-null calls to one row per LS clone:

```bash
python scripts/build_ls_viral_boltz_decoy_clone_clinical_report.py
```

This writes `results/tables/ls_viral_boltz_decoy_clone_clinical_context.tsv`,
`results/figures/ls_viral_boltz_decoy_clone_clinical_context.png`, and
`results/reports/ls_viral_boltz_decoy_clone_clinical_context.md`.

Unify that first-batch summary with the later Deng-supported Boltz
cross-docks and matched decoys:

```bash
python scripts/build_ls_viral_unified_boltz_support.py
```

This writes unified candidate- and clone-level LS structure support tables,
figures, and Markdown reports under `results/`. It also writes a compact clone
decision table and count plot to
`results/tables/ls_viral_unified_boltz_clone_decisions.tsv` and
`results/figures/ls_viral_unified_boltz_clone_decisions.png`, plus the unified
observed-vs-decoy Boltz score table and plot at
`results/tables/ls_viral_unified_boltz_decoy_null.tsv` and
`results/figures/ls_viral_unified_boltz_decoy_null.png`. The same command also
writes a ranked candidate atlas to `results/tables/ls_viral_boltz_evidence_atlas.tsv`
and `results/reports/ls_viral_boltz_evidence_atlas.md`.

Compare those clone subsets with the full recurrent LS TCR blood/tissue source
skew:

```bash
python scripts/build_ls_viral_clinical_source_enrichment.py
```

This writes `results/tables/ls_viral_clinical_source_enrichment.tsv`,
`results/figures/ls_viral_clinical_source_enrichment.png`, and
`results/reports/ls_viral_clinical_source_enrichment.md`.

Plot row-level, beta-group, and clone-level Boltz signal together:

```bash
python scripts/build_ls_viral_clinical_signal_dashboard.py
```

This writes `results/figures/ls_viral_clinical_signal_dashboard.png`.

## LS-vs-viral TCR germline targets

Deduplicate missing TCR variable-domain targets into the unique V/J genes to
fetch for reconstruction:

```bash
python scripts/build_ls_viral_tcr_germline_targets.py
```

This writes `results/tables/ls_viral_tcr_germline_targets.tsv`.

To refresh the curated IMGT/GENE-DB amino-acid sequences for those targets:

```bash
python scripts/fetch_imgt_tcr_germline_sequences.py
```

This caches IMGT FASTA pages under `data/raw/imgt/` and writes
`data/references/tcr_germline_sequences.tsv`.

## LS-vs-viral candidate report

Merge shortlist scores and structure-readiness fields into a compact ranked
candidate table:

```bash
python scripts/build_ls_viral_candidate_report.py
```

This writes `results/tables/ls_viral_candidate_report.tsv`.

## LS-vs-viral readable candidate report

Render the compact candidate table into a Markdown report with at-a-glance
counts, top candidates, and missing structure-modeling inputs:

```bash
python scripts/build_ls_viral_candidate_markdown.py
```

This writes `results/reports/ls_viral_candidate_report.md`.

## LS-vs-viral candidate figures

Plot the candidate shortlist:

```bash
python scripts/build_ls_viral_candidate_figures.py
```

This writes `candidate_shortlist.png` under `results/figures/`.

## Diagnostic benchmark scores

Score the exact-reuse benchmark with untrained single-feature diagnostics:

```bash
python scripts/build_baseline_scores.py
```

This writes per-example scores under `data/processed/` and score-level ranking
metrics under `results/tables/`. The scores table still includes TCR-side
identity diagnostics, but those are intentionally excluded from the ranked
report because benchmark positives are defined by exact CDR3-beta reuse.

## Benchmark report

Build compact v0.1 report tables from the benchmark summaries and baseline
metrics:

```bash
python scripts/build_benchmark_report.py
```

This writes overview, positive-clone, positive-viral-species, and peptide-only
sanity-score TSVs under `results/tables/`.

## Benchmark figures

Plot the compact v0.1 report tables:

```bash
python scripts/build_benchmark_figures.py
```

This writes positive-clone, positive-viral-species, and peptide-only sanity-score
PNGs under `results/figures/`.

## Literature cases

Score hand-curated literature examples of positive and negative TCR
cross-reactivity and plot their simple peptide similarity scores:

```bash
python scripts/build_literature_case_scores.py
python scripts/build_literature_case_figures.py
```

This reads `data/references/known_crossreactive_pairs.tsv` and writes simple
peptide/HLA similarity scores under `data/processed/`, plus a compact PNG under
`results/figures/`.

Use `notebooks/14_figure_dashboard.ipynb` to preview all rebuilt PNGs in one
place.

