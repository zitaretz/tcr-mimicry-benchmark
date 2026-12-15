# Viral-to-tumour TCR mimicry benchmark

## The bet

Cancer vaccines and shared-neoantigen responses may be partly explained by
pre-existing pathogen-specific memory. If a donor already carries TCRs that
cross-recognize a tumour pMHC because those TCRs were primed by a virus, then
vaccine or checkpoint response is not only a property of the chosen peptide; it
is also a property of the donor repertoire.

This benchmark asks for that signal from the TCR side:

```text
known tumour-reactive TCRs
  -> public pathogen-specific TCR neighbours
  -> HLA-aware nulls
  -> paired-chain structure models
  -> clinical or source labels
```

## Why Lynch syndrome first

Lynch syndrome / MMRd cancers give a cleaner first benchmark than arbitrary
private neoantigens because the same frameshift antigens recur across patients:
RNF43, TGFBR2, BMPR2 and MSH3 have validated HLA-A*02:01 or HLA-B*07:02 TCRs.

The public data are still imperfect, but they contain several complementary
views:

| Dataset | What it contributes |
| --- | --- |
| Duzagac LS dextramer scTCR | paired alpha/beta TCRs with direct recurrent LS antigen sorting |
| Recurrent LS beta tables | a broad beta-chain atlas across source labels |
| Deng/Vilar LS bulk blood/PBMC | deep donor-level beta repertoires across controls, previvors and survivors |
| SOTON dMMR CRC | tumour/adjacent-normal TRB repertoires from treatment-naive dMMR CRC |
| Public pathogen TCR references | viral specificity labels for exact or near beta-chain reuse |

## What exists now

The repo now contains a reproducible TCR mimicry workflow:

1. Normalize LS TCR supplements and public viral TCR references.
2. Scan for exact and one-edit viral beta-chain neighbours.
3. Compare hits with HLA-aware screens, generation-probability controls and
   HLA/length/publicness-matched recurrent-clone nulls.
4. Promote paired-alpha-beta LS/viral candidates to Boltz TCR-pMHC structures.
5. Compare observed LS/viral cross-docks with matched wrong-pMHC decoys.
6. Stress-test the hypothesis in LS blood, dMMR CRC tissue, PDAC vaccine and
   ICB TCR datasets.

## What it has found

The main positive result is a circulating LS signal: recurrent LS beta groups
with public viral neighbours are enriched in blood/PBMC annotations after
matched nulls.

The main structural result is a small RNF43-3/TGFBR2-4 shortlist. Four LS/viral
candidates currently beat matched wrong-pMHC decoys in all completed Boltz
directions:

| Pair | Clone | Readout |
| --- | --- | --- |
| RNF43-3 / YFV LLWNGPMAV | RNF43-3_C5 | 2/2 observed directions beat 3 decoys |
| RNF43-3 / YFV LLWNGPMAV | RNF43-3_C4 | 2/2 observed directions beat 3 decoys |
| TGFBR2-4 / EBV RPPIFIRRL | TGFBR2-4_C2 | 1/1 observed direction beat 1 decoy |
| RNF43-3 / CMV NLVPMVATV | RNF43-3_C2 | 2/2 observed directions beat 3 decoys |

The cleanest negative result is that the 277-sample Deng/Vilar blood/PBMC
archive does not support the simplest exact-beta protection story: previvors do
not simply carry more exact LS/viral beta hits than controls or survivors.

## Where a model belongs

The benchmark should not jump straight to a black-box classifier. The current
positive labels are still too sparse and biased toward public pathogen TCR
databases.

The right next model is an interpretable structure-aware score that ranks
candidate TCR/tumour/viral triples by:

- HLA-compatible viral-neighbour support;
- beta-chain generation probability;
- paired-alpha-beta availability;
- observed-vs-decoy Boltz ipTM margin;
- CDR3-to-peptide contact preservation;
- pathogen-database/publicness penalties.

That score can nominate clones for wet-lab testing. Once the field has measured
TCRs that bind both the tumour and viral ligand, plus matched wrong-ligand
negatives, the same benchmark becomes training data for a supervised mimicry
model.

## What would make it decisive

The decisive experiment is paired specificity in outcome-labeled samples:

1. find tumour-specific TCRs in pre/post vaccine, pre/post ICB or longitudinal
   LS blood;
2. stain or stimulate the same cells with both the tumour pMHC and the
   candidate viral pMHC;
3. map the exact paired TCR to state by single-cell RNA plus VDJ;
4. ask whether responder or protected donors were enriched for cross-reactive
   memory clones before treatment or cancer onset.

That is the big project: connect pathogen-primed memory, TCR specificity,
structure and clinical response in one benchmarkable loop.
