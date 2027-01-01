# 0014. Correlation structure of the generalisation gap by holdout design (gap_correlation_structure_v1)

- Status: accepted
- Date: 2026-12-20
- Applies to: `benchmark/cohorts/ecoli_research_v1/gap_correlation_structure_v1.json`
  (config 1.0.0), read by `bin/gap_correlation_structure.py` 1.0.0
- Written before: any statistic of this design. What was read first: the 84
  drug and holdout pairs of
  `error_decomposition_v1/explain_generalisation_drop.tsv` and their counts per
  holdout design (lineage 24, country 16, project 16, geography 15, temporal
  13), the two correlations already published from that table, the bootstrap
  block of the error_decomposition_v1 config, and the round 1 review.

## Context

The published reading of the benchmark rests on two numbers taken over the 84
drug and holdout pairs: the gap follows the fraction of resistant test isolates
whose mechanism was absent from training (Spearman 0.656653) and not lineage
shift (-0.181352).

Pooling the five holdout designs into one correlation may be an artifact,
because the designs are not structurally alike. A lineage holdout
keeps the full training size and mixes the other metadata evenly; a geographic
or temporal holdout shrinks the training set and introduces a breakpoint in
submission batch. That poses a direct question: with the lineage
holdouts removed, does the trend survive?

Two further features of the table bear on this. The 24 lineage pairs are the
largest single block, so they carry the most weight in a pooled rank
correlation. And the 84 pairs are not independent observations: each
antimicrobial contributes up to five of them, one per design, computed from
overlapping isolates.

## Question

Does the association between the gap and mechanism novelty hold within holdout
designs, or does it exist only because the designs were pooled?

## Hypotheses

1. With the 24 lineage pairs removed, the correlation with the
   unseen-mechanism fraction stays positive and of similar size.
2. The correlation with lineage shift stays near zero in every subset, and is
   not rescued by removing the lineage holdouts.
3. The association with mechanism novelty is visible within single designs, not
   only across them, although 13 to 24 pairs per design give wide intervals.

## Decisions

1. **Scope.** The unit is the drug and holdout pair as
   `explain_generalisation_drop.tsv` defines it: 84 rows, common cohort, 24
   antimicrobials, five designs. No fit is repeated and no new prediction is
   made. The response variable is `delta_AUROC`, the published gap, so this
   stage reports the same quantity the paper reports.

2. **Predictors.** The eight the decomposition already associates with the gap:
   `lineage_shift`, `lineage_unseen_fraction`, `mechanism_shift`,
   `mutation_shift`, `phenotype_prevalence_shift`, `unseen_mechanism_fraction`,
   `mutation_not_captured_fraction` and `representation_failure_fraction`.
   Reporting all eight, not only the two published, keeps the stage from
   looking like a search for the one subset that holds.

3. **Subsets.** Four, each reported for every predictor: all 84 pairs, the 60
   with the lineage design removed, each design on its own, and the 44 of the
   designs that shrink the training set (country, geography, temporal). The all-84 subset must reproduce the two published values to the
   six decimals they are written to, which is what shows the stage is reading
   the same table.

4. **Statistic.** Spearman rho, as published, computed by the same helper. A
   subset with fewer than five usable pairs, or with no variation in either
   variable, reports a missing rho rather than a number.

5. **Intervals.** Two, because the pairs are not independent. The primary
   interval resamples antimicrobials with replacement and takes all of a drawn
   drug's pairs, so a drug that contributes five pairs enters or leaves
   together. The secondary interval resamples pairs, which is the interval the
   84 pairs would support if they were independent, and is reported only so the
   difference between the two is visible. Both are percentile intervals at the
   95% level from 1,000 replicates with seed 20261028, the bootstrap block
   error_decomposition_v1 already uses.

6. **Permutation control.** For each subset and predictor, the gap is shuffled
   within the subset 1,000 times under the same seed and the share of shuffles
   whose absolute rho reaches the observed one is reported. This is the control
   the representation stage used for its mutation features, and it is what
   distinguishes a weak association in a small subset from none.

7. **No model selection.** Nothing here chooses a predictor, a subset or a
   cutoff for the manuscript. The output is a table to be read and quoted
   alongside the published numbers.

8. **Reading the result.** Hypothesis 1 is supported if the
   unseen-mechanism correlation on the 60 non-lineage pairs stays positive with
   a drug-clustered interval that excludes zero. It is contradicted if that
   correlation falls to near zero or changes sign, in which case the pooled
   value is driven by the lineage block and the manuscript's framing has to
   change with it.

9. **Stop rule.** The stage ends with the table. If a design's correlation
   cannot be computed for want of pairs, that is reported as missing and no
   pairs are merged across designs to make it computable.

## Consequences

No fit and no matrix load: the stage reads one committed table and writes one.
It costs seconds on the workstation and no allocation.

The drug-clustered interval will be wider than the pair interval, possibly much
wider for the designs with 13 to 16 pairs. That is the honest width, and saying
so is part of answering the point about non-independence.

The stage cannot settle whether the designs differ for a biological reason or
because they differ in training size; decision 0013's controls address the
second, and the two results are read together.

## Alternatives considered

**Report only the lineage-removed correlation.** Rejected. One subset answers the question as posed but leaves the next
one open, and reporting a single alternative subset invites the reading that it
was the one that worked.

**Fit a model with a design term instead of correlating within designs.** With
84 non-independent pairs and eight correlated predictors, a model would need
its own specification decisions and would not be more convincing than the rank
correlations the paper already reports. Rejected for this round.

**Weight the pooled correlation so that each design contributes equally.**
Rejected: it answers a different question, and a weighted rank correlation
would not be comparable with the published value.
