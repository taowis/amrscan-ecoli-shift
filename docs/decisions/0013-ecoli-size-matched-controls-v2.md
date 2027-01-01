# 0013. Size-matched random training controls, second design (size_matched_controls_v2)

- Status: accepted
- Date: 2026-12-20
- Supersedes: [0012](0012-ecoli-size-matched-controls.md), whose decisions 2, 4
  and 5 cannot work. Its context, question and hypotheses are carried over.
- Applies to: `benchmark/cohorts/ecoli_research_v1/size_matched_controls_v2.json`
  (config 2.0.0), read by `bin/size_matched_controls.py` 2.0.0
- Written before: any fit of this design. What was read first: the
  generalisation_v1 and error_decomposition_v1 outputs already reported in
  decisions 0007 and 0008, the training sizes and class counts of
  `generalisation_v1/fold_metrics.tsv`, the per-fit timings of the frozen task
  records, the stage 07 fit pilot at scaled 200, the round 1 review,
  and the degenerate draws of decision 0012, which produced two fits of the
  smallest task and no reported quantity.

## Context

Decision 0012 drew a control training set from the drug's eligible isolates
minus the holdout's test isolates. That pool is exactly the holdout's own
training set, for all 292 tasks, so the only possible draw reproduced the
holdout and the residual gap was zero by construction. Analysis log 10.3 and
10.4 record how this was found.

The error was in the premise, not the arithmetic. A holdout task trains on
everything that is not its test set, so nothing is wasted and there is nothing
to redraw. What makes a holdout's training set small is the size of its test
set. The quantity the published gap is measured against is the random
five-fold split, which trains on about 80% of the drug's eligible isolates: for
cefazolin that is 2,016 training isolates against the 161 left once the USA is
held out. The deficit is a deficit against the random
comparator, and that is where the control has to be built.

Reading the split sizes of the five random folds of each drug against the 292
holdout tasks gives the structure of the problem:

- 192 tasks train on at least as many isolates as every random fold of their
  drug. For these a smaller training set cannot explain any part of the gap.
  Most lineage folds (82 of 120) and most project holdouts (67 of 95) are here,
  as are 29 of the 49 country holdouts.
- 41 tasks are smaller than every random fold and their resistant and
  susceptible counts can both be supplied by every fold.
- 59 tasks are smaller than every random fold but their training class balance
  cannot be reproduced from one: 48 hold more resistant training endpoints than
  a random 80% fold holds, and 11 hold more susceptible ones. This is itself an
  effect of the holdout, not a property of size.

## Question

For each holdout task that trains on less than the random comparator does, how
much of its published gap is reproduced by the random comparator itself when
its training set is cut to the same size?

## Hypotheses

Stated before any fit and open to being falsified:

1. For most drugs and strategies the matched control reproduces only a small
   part of the holdout gap.
2. The cefazolin country gap is the exception and is reproduced in large part by
   the matched control: 161 training isolates against the comparator's 2,016.
3. The temporal gaps are not explained by size; 11 of the 13 temporal holdouts
   have no size deficit at all.
4. The lineage gaps are not explained by size; 82 of 120 lineage folds have no
   deficit, and the rest are within a few percent of a random fold.
5. The central relation survives the correction: the residual gap, after the
   matched control is subtracted, still correlates with mechanism novelty more
   strongly than with lineage shift.

Hypothesis 2 weakens a result of the submitted manuscript and is stated here for
that reason.

## Decisions

### 1. Scope and the size deficit

The common cohort, all 292 holdout tasks of the lineage, country, project,
geography and temporal strategies. The deficit of a task is its training size
subtracted from the smallest training size among the five random folds of its
drug. A task with a deficit of zero or less is recorded as `no_size_deficit`
with its sizes, is not fitted, and carries a matched gap of zero: its training
set is not smaller than the comparator's, so size has nothing to explain. The
maximal cohort stays out of scope.

### 2. What the control is

For a deficient task with n training isolates of which r are resistant, and for
each of its drug's five random folds:

- the control training set is drawn from that fold's own training isolates,
  without replacement, and has exactly n isolates;
- the fold's test isolates are untouched and are predicted as the frozen
  benchmark predicts them, so the control is a random split whose only
  difference from the comparator is training size;
- pooling the five folds gives one out-of-fold prediction for every eligible
  isolate of the drug, per draw: a complete size-reduced random split.

Two variants are drawn:

- `size_only`, n isolates drawn at random from the fold's training set, which
  keeps the fold's own class balance. This applies to every deficient task.
- `size_and_balance`, the same with exactly r resistant and n minus r
  susceptible isolates. This applies to the 41 tasks whose counts every fold
  can supply; for the other 59 it is recorded as `balance_not_available` with
  the shortfall, and only `size_only` is reported.

Nothing else is constrained. The draw is free to cross lineages, countries,
projects and years, which is what makes it the random-split comparison.

A control is identified by its drug, variant and target size, not by the task
it came from, so tasks with the same target share their fits: 94 `size_only`
and 41 `size_and_balance` targets cover the 100 deficient tasks.

### 3. Replicates and seeds

Twenty draws per target and fold. Each draw's seed comes from a base seed fixed
in the config and the identity of the draw (variant, antimicrobial, random fold,
target size, target resistant count, draw index), so every draw is reproducible
from the config alone and no draw depends on the order in which fits are run.
The number of draws is fixed here and is not changed after any result is seen.

### 4. Features and model

The R0 representation of decision 0007, scaled 200, reused as it is: the
generalisation_v1 feature matrix is read, not rebuilt. The model, the C grid,
the inner cross-validation, the balanced class weights and the fixed 0.5
threshold are those of generalisation_v1, unchanged. The per-task feature
filter is recomputed on each drawn training set, because the filter is part of
the model and is defined on training isolates only.

### 5. Quantities reported

Every quantity is computed on the holdout task's own test isolates, taking each
isolate's prediction from the random fold that held it out, exactly as the
published random comparator does. Per task and variant, over the twenty draws:

- matched-control AUROC, median and 5th to 95th percentile;
- matched gap, the published random-split AUROC on those isolates minus the
  matched-control AUROC;
- residual gap, the published holdout gap minus the matched gap;
- size share, the matched gap divided by the holdout gap, reported only where
  the holdout gap's published interval is above zero, because the ratio is
  unstable near zero.

Pooled to the drug and strategy pair for the manuscript, by the pooling of
decision 0008. The recomputed random and holdout AUROC of every task and pair
are checked against `generalisation_drop.tsv` to the six decimals it is written
to, and any difference stops the stage, so only the control is new. Holdout gap
intervals stay the paired bootstrap intervals already published; the matched
gap's interval comes from the draws.

### 6. Effect on the correlations

The 84 drug and holdout pairs of decision 0008 are recomputed with the residual
gap in place of the gap: the Spearman correlation with the share of resistant
test endpoints carrying a mechanism rare or absent from training, and with
lineage shift. Both are reported next to the published values, from the
`size_only` variant, which covers every deficient task. The mechanism novelty
and lineage shift values themselves do not depend on training size and are read
unchanged from error_decomposition_v1.

### 7. Reading the result

- Small matched gaps and a surviving mechanism relation: the holdout gaps
  measure population shift, and the published conclusion stands with the control
  added.
- Large matched gaps for the deficient holdouts only: those drugs are restated
  as size-limited rather than shift-limited, and the affected sentences of the
  Results and Discussion are rewritten.
- Large matched gaps throughout: the central claim is weakened and is reported
  as weakened, with the residual gaps given in place of the gaps.

Results fitting none of these are reported as they are. The control bounds what
training size contributes to the gap within a random split; it does not identify
a causal mechanism, and for the 59 tasks whose class balance cannot be matched
it leaves that difference inside the residual, where the holdout put it.

### 8. Stop rule

No draw is repeated or replaced after its metrics are read, no task is dropped,
and the number of draws, the matching rule, the deficit rule and the reported
quantities are not revised once the first fit has run. If a draw fails on
resources it is recorded as `resource_failed` with its reason and rerun
unchanged. A draw whose training set holds one phenotype is recorded as
`failed`, not redrawn.

## Consequences

- The generalisation_v1, error_decomposition_v1 and representation_sensitivity_v1
  outputs are not changed or overwritten; this analysis writes to its own
  directory, and the degenerate draws of decision 0012 are kept where they are
  as the record of what was tried.
- 135 targets by five folds by twenty draws is 13,500 fits at scaled 200. The
  per-fit timings of the frozen task records put that near 80 CPU-hours, and
  the stage 07 fit pilot puts the largest target at about 10 GB, so the fits
  pack 26 to a 28-core 256 GB node. The budget for the stage is 600 service
  units, which leaves room for the Gadi cores being slower than the workstation
  and for a failed submission. It runs under the project and paths of decision
  0010.
- 192 of the 292 tasks are answered without a fit. That is a result, not an
  omission: a holdout that trains on as much as the comparator cannot be losing
  anything to training size.
- The result may require rewriting published sentences about the cefazolin
  country gap and about the share of the gap attributable to shift. That is
  accepted as the point of running the control.

## Alternatives considered

- Matching size and class balance for every task: impossible. For 59 deficient
  tasks no random fold holds enough resistant or enough susceptible isolates to
  supply the holdout's counts.
- Repartitioning the cohort at random into a training and test set of the
  holdout's sizes, and scoring on the drawn test set: never degenerate and
  applies to all 292 tasks, but it moves the comparison off the holdout's own
  test isolates, so the matched and holdout gaps would no longer be measured on
  identical endpoints. Rejected for that reason; the chosen design keeps every
  comparison on the holdout's test isolates.
- Subsampling the holdout's own training set: measures the sensitivity of the
  holdout to its own size, not what a random split of that size achieves.
- Learning curves per drug, fitted at several sizes and interpolated: fewer fits
  than one control per target, but it reports an interpolated number where a
  measured one is needed. Not chosen for this round.
- Five draws instead of twenty: rejected now that the fits are known to be
  cheap. Five gives intervals too wide to separate hypothesis 1 from
  hypothesis 2.
- Running the control at scaled 50 as well: out of scope. Density is the subject
  of decision 0011 and mixing the two would confound them.
