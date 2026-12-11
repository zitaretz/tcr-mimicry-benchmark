# Lynch syndrome viral-mimicry structural triage

## Claim so far

Some validated Lynch syndrome frameshift-neoantigen TCRs have public
viral-specific neighbours, and a small subset of those candidates still look
LS/viral-specific after TCR-pMHC structure prediction against matched
wrong-pMHC decoys.

The result is a triage signal, not a binding claim. It says which LS/viral
pairs are worth spending experimental effort on.

## What was tested

- **Starting set:** validated LS frameshift-neoantigen TCRs from the
  GSE313246/GSE313248 supplements.
- **Discovery layer:** viral TCR neighbours from VDJdb and related public
  specificity resources, with HLA-aware, generation-probability-aware and
  matched recurrent-clone null models.
- **Structural layer:** paired-alpha-beta LS/viral candidate pairs submitted to
  Boltz in both directions, where possible:
  - the LS TCR on the viral peptide-HLA
  - the viral TCR on the LS peptide-HLA
- **Specificity control:** each observed LS/viral cross-dock was compared with
  matched wrong-pMHC decoys, so a high ipTM only counted when it beat the
  wrong target.

The current unified Boltz run covers **9 LS/viral candidates with matched
decoys**. Seven have observed LS/viral cross-docks; four have observed
cross-docks that beat every matched decoy in all completed directions.

## Current structural calls

| Call | Candidate | Clone | Readout |
| --- | --- | --- | --- |
| Supported | RNF43-3 / YFV LLWNGPMAV | RNF43-3_C5 | 2/2 observed directions beat 3 decoys |
| Supported | TGFBR2-4 / EBV RPPIFIRRL | TGFBR2-4_C2 | 1/1 observed direction beat 1 decoy |
| Supported | RNF43-3 / YFV LLWNGPMAV | RNF43-3_C4 | 2/2 observed directions beat 3 decoys |
| Supported | RNF43-3 / CMV NLVPMVATV | RNF43-3_C2 | 2/2 observed directions beat 3 decoys |
| Contested | RNF43-3 / SARS-CoV-2 LLYDANYFL | RNF43-3_C1 | 0/2 observed directions beat 3 decoys |
| Contested | RNF43-3 / SARS-CoV-2 VLQVRDVLV | RNF43-3_C4 | 1/2 observed directions beat 3 decoys |
| Contested | RNF43-3 / CMV NLVPMVATV | RNF43-3_C1 | 1/2 observed directions beat 3 decoys |
| Decoys only | RNF43-3 / CMV NLVPMVATV | RNF43-3_C6 | observed cross-dock not completed yet |
| Decoys only | MSH3 / CMV NLVPMVATV | MSH3_C1 | observed cross-dock not completed yet |

## What this means

The strongest current examples are two independent **RNF43-3 / yellow fever**
neighbours. They pass the structure sanity check in both TCR-to-target
directions, and RNF43-3 is the same LS frameshift antigen that also appears in
the broader recurrent-beta blood signal.

The **CMV** candidates are weaker as discovery evidence even when Boltz ranks
one structure above its decoys, because CMV TCRs are highly public and
over-represented in pathogen-specific TCR databases. The atlas keeps them
visible, but tags them as lower-priority until there is paired-chain or clinical
support.

The **SARS-CoV-2** RNF43-3 candidates are useful negative controls: they looked
interesting at the sequence-neighbour stage, but the matched structural decoys
competed with or beat the observed LS/viral target.

## What this is not yet

- It is **not** experimental binding or activation data.
- It is **not** an outcome-matched LS protection result.
- It is **not** proof that a clone was pathogen-primed in the donor.
- It is **not** a trained model that predicts mimicry from unseen TCRs.

At this point the atlas is a deterministic evidence table. The biology enters
through sequence-neighbour selection, public beta-chain recurrence, HLA-aware
filters, generation-probability controls and Boltz structure models;
the final call is rule based: observed LS/viral ipTM must beat matched
wrong-pMHC ipTM.

## What would settle it

The next decisive dataset would have TCR sequence, HLA and phenotype/outcome in
the same donors:

1. LS/MMRd blood or tissue with validated neoantigen specificity and cancer
   prevention or recurrence outcome.
2. Pre/post vaccine or checkpoint-blockade samples with clone-to-neoepitope
   specificity, so responder clones can be traced back into the pre-treatment
   repertoire.
3. Paired-alpha-beta pMHC-multimer single-cell VDJ data, ideally staining each
   candidate clone with both the tumour ligand and the candidate viral ligand,
   to see whether the same cell is physically cross-reactive.
