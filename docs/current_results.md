# Current result map

## Central question

Do pathogen-specific TCRs overlap TCRs that see recurrent Lynch syndrome or
MMRd tumour antigens often enough to make viral-memory mimicry a plausible
mechanism?

The current answer is mixed in the useful way:

- the LS repertoire data contain a reproducible blood/PBMC signal;
- some RNF43-3/YFV, RNF43-3/CMV and TGFBR2-4/EBV candidates survive a first
  Boltz wrong-target structure check;
- bulk LS blood does not support a simple "previvors have more exact
  LS/viral beta hits than survivors" story;
- current public cancer-vaccine and ICB datasets are useful stress tests but
  do not yet provide the outcome-matched, clone-to-neoepitope evidence that
  would prove the mechanism.

## Evidence layers

| Layer | Current readout | Interpretation |
| --- | --- | --- |
| Recurrent LS beta-chain scan | 957 of 2,544 recurrent LS beta groups had public viral neighbours | A broad discovery layer, still beta-chain-only |
| Matched source null | Blood/PBMC viral-neighbour groups exceeded matched nulls; tumour/adenoma overlap stayed sparse | The strongest source-annotation signal is circulating LS blood, not yet tumour protection |
| LS dextramer single-cell check | Antigen-sorted wells were enriched for recurrent viral-neighbour beta groups in 5/5 powered hit comparisons | A patient-matched mechanistic check, not a clinical endpoint |
| Boltz structure triage | 4 of 9 LS/viral candidates with decoys beat matched wrong-pMHC decoys in all completed observed directions | A short list for experimental validation |
| Deng/Vilar bulk LS blood | Control/previvor/survivor bulk beta data did not give a protective previvor signal | Exact beta hits are too sparse and source/status effects are not an incidence outcome |
| Public dMMR CRC tumour overlap | SOTON dMMR CRC has only two exact recurrent LS beta-group overlaps so far | Useful negative context, not enough for tumour-side enrichment |
| PDAC vaccine recall | CTMS1 post-vaccine clones seen pre-vaccine were not enriched for viral beta neighbours | This argues against a universal vaccine-recall effect |
| TCRi ICB response | Rarefied public-viral TCR fractions were shallow and unstable across small patient groups | Not a decisive responder/non-responder test |

## What looks most robust

### LS blood signal

The broad recurrent LS beta-chain scan found **957 viral-neighbour beta groups
among 2,544 recurrent LS beta groups**. After HLA, CDR3-beta-length and
publicness matching, the blood/PBMC annotations stayed above the matched null
median:

| Endpoint | Observed | Null median | Tail |
| --- | ---: | ---: | ---: |
| Any blood source | 283/957 | 233/957 | `p_ge = 0.000999` |
| Survivor blood | 210/957 | 183/957 | `p_ge = 0.000999` |
| Previvor blood | 209/957 | 188/957 | `p_ge = 0.000999` |

That is a source-annotation result. It is still not donor-matched cancer
incidence, relapse-free survival or viral-exposure history.

![Matched recurrent LS viral-neighbour blood signal](figures/ls_recurrent_viral_robustness_dashboard.png)

### Antigen-sorted single-cell support

Within the Duzagac LS single-cell data, recurrent viral-neighbour beta groups
were broader in LS antigen-sorted wells than in the same patient's pan-T
background in **5/5 powered hit comparisons**. The assay helps because it is
patient matched and clone collapsed, but the cohort contains only three
previvors and three survivors.

### Structural candidates

Nine LS/viral pairs now have matched wrong-pMHC Boltz decoys. The best current
structure-supported candidates are:

| Call | Candidate | Clone | Decoy readout |
| --- | --- | --- | --- |
| Supported | RNF43-3 / YFV LLWNGPMAV | RNF43-3_C5 | 2/2 observed directions beat 3 decoys |
| Supported | TGFBR2-4 / EBV RPPIFIRRL | TGFBR2-4_C2 | 1/1 observed direction beat 1 decoy |
| Supported | RNF43-3 / YFV LLWNGPMAV | RNF43-3_C4 | 2/2 observed directions beat 3 decoys |
| Supported | RNF43-3 / CMV NLVPMVATV | RNF43-3_C2 | 2/2 observed directions beat 3 decoys |

See [`ls_structure_result.md`](ls_structure_result.md) for the full structural
triage and caveats.

![Unified Boltz observed cross-docks versus wrong-pMHC decoys](figures/ls_viral_unified_boltz_decoy_null.png)

## What looks negative or unresolved

### Bulk LS blood did not show a protective previvor pattern

The 277-sample Deng/Vilar LS blood/PBMC archive is useful because it is much
deeper than the dextramer-sorted LS single-cell table. It is also beta-chain
only. Exact LS/viral beta hits were sparse, and the material-adjusted contrasts
did not show previvors carrying more exact LS/viral beta groups than controls or
survivors.

This weakens the simplest version of the protection hypothesis:

> unaffected LS carriers are protected because they carry many circulating
> public viral-like exact beta chains to recurrent LS antigens.

It does not rule out paired-chain cross-reactivity, tissue-resident clones,
rare clones below the bulk detection floor, HLA-specific effects, or protection
through a small number of high-affinity clones.

### Tumour-side MMRd support is still thin

SOTON dMMR CRC has sixty tumour/adjacent-normal TRB repertoires, but the exact
recurrent LS beta overlap currently finds only **two viral-neighbour beta
groups**. The GSE164522 colorectal scTCR data add generic CRC tissue/PBMC
background, but they are not LS/MMRd-specific and have no HLA or outcome labels.

The key public missing piece remains donor-level, treatment-naive MMRd or LS CRC
TCRseq with enough depth to ask whether viral-neighbour LS groups accumulate in
tumour tissue.

### Vaccine and ICB cohorts are not decisive yet

The public PDAC autogene-cevumeran test was the cleanest public cancer-vaccine
pilot because CloneTrack links some post-vaccine clones back to pre-vaccine
samples. In the one fully public CTMS1 case, viral beta neighbours were not
enriched among post-vaccine clones already seen before vaccination
`188/610 = 30.8%` versus `7,674/24,068 = 31.9%`, Fisher `p = 0.598`.

The TCRi ICB reanalysis currently functions as a feasibility check. Public
viral beta-chain fractions can be calculated pre/post ICB, but the small,
uneven cell counts mean the rarefied responder/non-responder comparison should
not be read as a clinical conclusion.

## Best next data

| Need | Best current route |
| --- | --- |
| LS prevention endpoint | longitudinal LS blood with age, HLA, surveillance history, person-time and future CRC incidence |
| Tumour validation | treatment-naive MMRd CRC bulk TCRbeta with enough depth and donor-level metadata |
| Experimental cross-reactivity | paired-alpha-beta LS candidates stained or stimulated with both tumour and viral ligands |
| Vaccine recall | pre/post vaccine TCRseq with clone-to-neoepitope mappings for responders and non-responders |
| ICB response | pretreatment tumour or blood TCRseq with HLA, response and tumour-antigen specificity labels |
