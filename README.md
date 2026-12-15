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
HLA, CDR3-beta-length, and publicness-matched null: any blood was 283/957
observed versus 233/957 at the null median, survivor blood was 210/957 versus
183/957 and previvor blood was 209/957 versus 188/957 (`p_ge = 0.000999` for
all three). The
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

Detailed one-off fetch/build commands live in [`docs/build_cookbook.md`](docs/build_cookbook.md).
