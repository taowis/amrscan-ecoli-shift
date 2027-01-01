# 0012. Design of the size-matched random training controls (size_matched_controls_v1)

- Status: superseded. Decisions 2, 4 and 5 below do not work: once a task's
  test isolates are removed the eligible pool is exactly that task's own
  training set, so the only possible draw reproduces the holdout and the
  residual gap is zero by construction for all 292 tasks. Found after the draw
  step and two model fits, before any result was read. Analysis log 10.3 and
  10.4; a replacement record is to follow. The context, question and hypotheses
  below still hold.
- Date: 2026-12-20
- Applies to: `benchmark/cohorts/ecoli_research_v1/size_matched_controls_v1.json`
  (config 1.0.0), read by `bin/size_matched_controls.py` 1.0.0
- Written before: any matched-control draw, fit, metric or gap of this
  analysis. The only results read were the generalisation_v1,
  error_decomposition_v1 and representation_sensitivity_v1 outputs already
  reported in decisions 0007, 0008 and 0011, the task sizes in
  `generalisation_v1/fold_metrics.tsv`, and the round 1 review.

## Context

Training sets shrink under the group holdouts, over a country range of 161 to
7,512 isolates. That calls for size-matched random training controls on the
same test isolates, so that the loss from having less training data can be
separated from the loss from a shifted population.

The submitted manuscript already lists this control as missing. Its limitations
say that the holdout gaps are not matched for training-set size, and the
cefazolin country gap of 0.260 is attributed in part to a training set of 161
isolates without a control to show how much of it size alone would produce. Any
gap reported here therefore mixes two causes, and the mixture is not
resolved.

Across the common cohort the holdout tasks are 120 lineage folds, 49 country,
95 project, 15 geography and 13 temporal holdouts, 292 tasks in all, with
training sets from 161 to 7,512 isolates.

## Question

For each holdout task, how much of its gap is reproduced by a random split that
has the same number of training isolates and the same training class balance
and is scored on the same test isolates?

## Hypotheses

Stated before any result and open to being falsified:

1. For most drugs and strategies the matched control reproduces only a small
   part of the holdout gap, so the gaps are not mainly an artefact of training
   size.
2. The cefazolin country gap is the exception and is reproduced in large part
   by the matched control, because its training set falls to 161 isolates.
3. The temporal gaps are not explained by size; those training sets are large.
4. Lineage matched controls are near zero, because lineage folds keep almost
   the full training set.
5. The central relation survives the correction: the residual gap, after the
   matched control is subtracted, still correlates with mechanism novelty more
   strongly than with lineage shift.

Hypothesis 2 weakens a result of the submitted manuscript and is stated here
for that reason.

## Decisions

### 1. Scope

The common cohort, every holdout task that generalisation_v1 completed: all 24
benchmark antimicrobials under the lineage, country, project, geography and
temporal strategies, 292 tasks. The maximal cohort is out of scope, as it is
for the analysis tables of decisions 0008 and 0011. The random and
random_cluster strategies are the reference, not a target, and are not
redrawn.

### 2. What is matched, and what is held fixed

For a holdout task with n training isolates of which r are resistant for that
drug:

- The test isolate list, the test endpoints and their phenotypes are the
  holdout task's, unchanged.
- A control training set is drawn from the drug's eligible common-cohort
  isolates minus that task's test isolates, without replacement.
- The draw has exactly n training isolates and exactly r resistant training
  endpoints, so training size and class balance both match.
- Nothing else is constrained. The draw is free to cross lineages, countries,
  projects and years, which is what makes it the random-split comparison.

A task whose remaining pool cannot supply r resistant or n minus r susceptible
isolates is recorded as not_applicable with the shortfall, and is not matched
approximately.

### 3. Replicates and seeds

Twenty draws per task. The seed of each draw is derived from a base seed fixed
in the config and the task identity (cohort, antimicrobial, strategy, holdout
id, draw index), so every draw is reproducible from the config alone and no
draw depends on the order in which tasks are run. The number of draws is fixed
here and is not changed after any result is seen.

### 4. Features and model

The R0 representation of decision 0007, scaled 200, reused as it is: the
generalisation_v1 feature matrix is read, not rebuilt. The model, the C grid,
the inner cross-validation, the balanced class weights and the fixed 0.5
threshold are those of generalisation_v1, unchanged. The per-task feature
filter is recomputed on each drawn training set, exactly as it is for any task,
because the filter is part of the model and is defined on training isolates
only.

### 5. Quantities reported

Per task, over the twenty draws:

- matched-control AUROC, median and 5th to 95th percentile;
- matched gap, the random-split AUROC of the same drug and cohort minus the
  matched-control AUROC;
- residual gap, the holdout gap minus the matched gap;
- size share, the matched gap divided by the holdout gap, reported only where
  the holdout gap's interval is above zero, because the ratio is unstable
  near zero.

Pooled to the drug and strategy pair for the manuscript, by the pooling of
decision 0008. Holdout gap intervals stay the paired bootstrap intervals
already published; the matched gap's interval comes from the draws.

### 6. Effect on the correlations

The 84 drug and holdout pairs of decision 0008 are recomputed with the residual
gap in place of the gap: the Spearman correlation with the share of resistant
test endpoints carrying a mechanism rare or absent from training, and with
lineage shift. Both are reported next to the published values. The mechanism
novelty and lineage shift values themselves do not depend on training size and
are read unchanged from error_decomposition_v1.

### 7. Reading the result

- Small matched gaps and a surviving mechanism relation: the holdout gaps
  measure population shift, and the published conclusion stands with the
  control added.
- Large matched gaps for the small-training holdouts only: those drugs are
  restated as size-limited rather than shift-limited, and the affected
  sentences of the Results and Discussion are rewritten.
- Large matched gaps throughout: the central claim is weakened and is reported
  as weakened, with the residual gaps given in place of the gaps.

Results fitting none of these are reported as they are. The control bounds the
contribution of training size to the gap; it does not identify a causal
mechanism, and it cannot separate size from the loss of whatever structure a
group holdout removes beyond its size.

### 8. Stop rule

No draw is repeated or replaced after its metrics are read, no task is dropped,
and the number of draws, the matching rule and the reported quantities are not
revised once the first fit has run. If a draw fails on resources it is recorded
as resource_failed with its reason and rerun unchanged.

## Consequences

- The generalisation_v1, error_decomposition_v1 and representation_sensitivity_v1
  outputs are not changed or overwritten; this analysis writes to its own
  directory.
- 292 tasks by 20 draws is 5,840 fits at scaled 200, about five and a half
  times the original benchmark. This runs on Gadi under the project and paths
  of decision 0010, not on the workstation.
- The result may require rewriting published sentences about the cefazolin
  country gap and about the share of the gap attributable to shift. That is
  accepted as the point of running the control.

## Alternatives considered

- Matching training size only, not class balance: rejected. The group holdouts
  change the resistant share as well as the size, and a control that matched
  size alone would leave that difference inside the residual.
- Subsampling the holdout training set itself instead of drawing a random one:
  rejected. That changes size without removing the shift, so it measures a
  different thing: the sensitivity of the holdout to its own size.
- Learning curves per drug, fitted at several sizes: a better description of
  the size effect, but it needs many more fits and does not give the one measured
  number this stage needs. Not chosen for this round.
- Five draws instead of twenty: rejected now that compute is available. Five
  gives intervals too wide to separate hypothesis 1 from hypothesis 3.
- Running the control at scaled 50 as well: out of scope here. Density is the
  subject of decision 0011 and mixing the two would confound them.
