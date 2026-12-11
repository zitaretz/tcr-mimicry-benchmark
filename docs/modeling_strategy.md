# Modeling strategy

## What is modeled now

The project currently uses three kinds of model-like evidence:

1. **TCR neighbourhood scoring.** LS TCR beta chains are compared with public
   pathogen-specific TCRs by exact CDR3-beta/V/J reuse or one-edit beta-chain
   neighbourhoods.
2. **Matched null models.** Candidate signals are re-counted against matched
   backgrounds so that HLA, antigen source, publicness, sampling depth and
   beta-chain generation probability are not mistaken for mimicry.
3. **Boltz TCR-pMHC structural models.** Paired-alpha-beta candidates are
   cross-docked onto the candidate LS or viral pMHC and compared with
   same-HLA wrong-pMHC decoys.

The ranked LS-vs-viral structure atlas is **not** a trained classifier. It is a
transparent evidence table: a candidate must come from the sequence screen and
its observed Boltz cross-dock must beat its matched wrong-pMHC decoys before it
is marked as structurally supported.

## Why not train a predictor yet

The limiting reagent is labelled data, not algorithms.

| Label needed | Why it matters | Current state |
| --- | --- | --- |
| Same TCR binds tumour and viral pMHC | Defines true cross-reactive positives | Rare; mostly literature examples and Boltz hypotheses |
| Same TCR fails to bind matched decoy pMHCs | Defines specificity, not just docking plausibility | Only a small in-silico wrong-pMHC set so far |
| Donor HLA and clone abundance | Makes per-donor mimicry burden meaningful | Present in the LS blood/PBMC bulk set, missing from many CRC/ICB backgrounds |
| Clinical outcome | Lets mimicry be associated with prevention or response | Missing for LS prevention; present but antigen-sparse in public ICB |
| Viral exposure history | Tests pathogen priming rather than public TCR coincidence | Missing from the public LS and cancer cohorts |

Training a high-capacity mimicry model before those labels exist would mostly
teach the model VDJdb/public-TCR bias.

## Near-term statistical model

For the existing LS and Deng/Vilar tables, the right model is still modest:

```text
sample mimicry burden ~ LS status + sample material + HLA + depth offset
```

Useful endpoints are:

- number of HLA-compatible viral-neighbour LS beta groups per sample;
- Shannon/effective diversity across LS epitopes or specificity profiles;
- top-clone dominance among LS/viral groups;
- presence of structure-supported RNF43-3/YFV-like beta groups.

The null should permute LS status within sample-material blocks and preserve
read depth. That asks whether the **profile** differs by control, previvor or
survivor status after accounting for Blood versus PBMC sampling.

## Structure-aware score

For paired-alpha-beta candidates, a compact mimicry score can combine:

```text
TCR mimicry score =
  sequence support
  + HLA match
  + log generation-probability penalty
  + observed-vs-decoy Boltz ipTM margin
  + CDR3-to-peptide contact overlap
  - pathogen-database/publicness penalty
```

The first version should stay interpretable and monotonic. The important
operation is ranking candidates for wet-lab follow-up, not assigning a precise
probability of cross-reactivity.

## Bigger model once labels exist

When there are enough experimentally tested TCR/tumour/viral triples, this can
become a supervised pair model:

| Component | Input |
| --- | --- |
| TCR encoder | paired CDR3 alpha/beta plus V and J genes |
| pMHC encoder | peptide sequence plus HLA allele |
| structural encoder | predicted contact map, ipTM margin and peptide-facing CDR geometry |
| donor covariates | HLA, sample type, viral serology or vaccine history |
| endpoint head | binding, activation, expansion, tumour infiltration or clinical outcome |

The cleanest target is not "is this TCR viral?" but:

```text
P(tumour reactivity | TCR, tumour pMHC, nearest viral pMHCs, HLA, donor context)
```

This would let the model rank neoantigens by whether a donor already carries
TCRs likely to cross-recognize them.

## Experimental loop

The model should be trained against new measurements, not only public labels:

1. Select candidate LS/viral pMHC pairs from the current atlas.
2. Test the same paired TCR against the tumour ligand, the viral ligand and
   matched wrong ligands.
3. Feed true positive and true negative pairs back into the scoring model.
4. Expand to vaccine or ICB samples where responding clones are known.

That loop is the Future House-scale version of the benchmark: use structure and
public repertoires to nominate molecular mimicry pairs, then close the loop with
new specificity measurements instead of treating database annotation as truth.
