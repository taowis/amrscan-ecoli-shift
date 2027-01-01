# 0018. A second and a third model family on the frozen splits (model_family_v1)

- Status: accepted
- Date: 2026-12-24
- Applies to: `benchmark/cohorts/ecoli_research_v1/model_family_v1.json`
  (config 1.0.0), read by `bin/model_family.py` 1.0.0
- Written before: any fit of this design. What was read first: the model and
  feature blocks of `generalisation_v1.json`, `fit_model`, `select_C` and
  `run_task` in `bin/generalisation_benchmark.py`, the 532 common-cohort rows
  of `fold_metrics.tsv`, the run record of the published benchmark, the
  coefficient audit of stage 12, and the round 1 review.

## Context

The same thing is wanted in three ways: a comparison between the logistic
regression and a few other common machine learning methods; a test of the
reasoning that strong L1 regularisation promotes sparsity and favours
high-signal acquired resistance genes, whereas L2-regularised regression or
tree ensembles readily aggregate lineage signals and may suffer far greater
clonal overfitting; and at least one nonlinear approach on the same splits,
compared by generalisation gap rather than by peak performance.

The submitted paper reports one family: L1-penalised logistic regression on
FracMinHash 31-mers. Its two central claims are that random splitting is only
mildly optimistic and that lineage novelty costs little. If L1 sparsity is
itself what keeps the model off the lineage background, both claims are
properties of the penalty and not of the problem, and the paper should say so.

That reasoning is a testable prediction, not an objection. It predicts
that a model free to spread weight over many correlated features will track the
genomic background more and will lose more when the population shifts. The
prediction can be wrong in either direction and both outcomes are worth
reporting: larger gaps for the other families support that reasoning
and make the sparsity a result rather than an unexamined choice, while matching
gaps say the conclusion is a property of the data and not of the penalty.

Stage 12 already looked at where the fitted L1 weight falls, and found it on
called determinants for the acquired-gene drugs (0.64 of the positive weight)
and on neither determinants nor sequence type for the quinolones (0.997 for
nalidixic acid under random folds). That audit describes one family. It cannot
say what a different family would have learned from the same rows.

## Decision

Fit two further families on the frozen common-cohort tasks of
generalisation_v1, with everything outside the model held at the published
values, and compare the generalisation gap rather than the peak AUROC.

### The families

1. **L2-penalised logistic regression.** Same solver family, same class
   weights, same inner selection, same grid positions. Only the penalty
   changes. This isolates the sparsity mechanism: it is the single comparison
   in which sparsity is the only thing that differs.
2. **Gradient-boosted trees, LightGBM.** The nonlinear family. LightGBM and
   XGBoost are both named as candidates.

Only one tree library is run. The question is whether a tree ensemble
aggregates lineage signal more than a sparse linear model does, and one tuned
tree ensemble answers it. A second library would measure the difference between
two implementations of the same idea, which is not what is asked, and would
take the compute the first one needs. The response letter states this.

### What is held fixed

Every input outside the model block is the published object, used as it stands:

- the frozen task list, split by split, including the inner-CV fold assignment
  seed;
- the feature matrix of generalisation_v1 at scaled 200, with its manifest hash
  checked before any fit;
- the per-task feature filter, training isolates only, at least five present and
  at least five absent;
- the decision threshold, fixed at 0.5 and not tuned, for every family;
- the bootstrap: 1,000 replicates over split_unit, paired so that a drop
  resamples the same units for the random and the holdout predictions.

Class imbalance is handled the same way in each family: every family is given
`class_weight="balanced"`, which the LightGBM scikit-learn wrapper accepts and
applies by the same rule as scikit-learn's own estimators, so the relative
weight on the two classes is identical across the three.

The feature matrix is int8 presence and LightGBM reads float32 or float64 only,
so one task's training and test submatrices are cast on the way into that
family. The cast is exact for a 0/1 matrix and touches a submatrix rather than
the whole matrix.

### Hyperparameter selection

Each family selects one hyperparameter from a grid of three by the same
three-fold grouped inner cross-validation on training isolates alone, grouped by
split_unit, with the published inner seed, choosing the highest mean inner
AUROC and breaking ties towards the more constrained setting. This is the
published protocol, used unchanged, so no family gets a selection advantage.

- L2: C over the published grid, 0.03, 0.1 and 0.3.
- LightGBM: `num_leaves` over 7, 31 and 127, with the number of trees, the
  learning rate and the leaf minimum fixed. `num_leaves` is the knob that sets
  how finely the trees may carve the feature space, so it is the one that
  decides how much lineage structure the model can memorise. Tying the grid to
  that knob puts the sparsity mechanism inside the selection rather than outside
  it.

### Determinism

LightGBM is not bitwise reproducible across thread counts. Every fit therefore
runs with `num_threads=1`, `deterministic=true` and `force_row_wise=true`, and
parallelism is across tasks, which is how the published run was parallelised.
The stage records the library version and the per-fit peak memory, and a sample
of fits is repeated on a second machine; predictions must be byte-identical.

### The reproduction gate

Before any comparison, the stage refits the published L1 family on the same
tasks through its own code path and requires the recomputed AUROC, AUPRC,
sensitivity, specificity and gap of all 84 published drug and holdout pairs to
equal `generalisation_drop.tsv` to six decimals. A difference stops the stage.
This is the rule every stage of this round has followed, and it is what makes
the three families comparable rather than merely adjacent.

## Hypotheses, written before the fits

1. L2 uses more features than L1 at the same C and tracks the genomic
   background more, so its coefficient audit places less weight on called
   determinants than the 0.64 of stage 12.
2. LightGBM reaches the higher random-split AUROC of the three for most drugs.
3. The holdout gaps of L2 and LightGBM are at least as large as L1's for most
   of the 84 pairs, and the ordering L1 smallest, LightGBM largest holds under
   the lineage and project holdouts, where clonal memorisation is what the
   holdout removes.
4. The relation between the gap and mechanism novelty survives in all three
   families, because a resistance mechanism absent from training cannot be
   learned by any of them. The correlation of 0.656653 is expected to stay
   positive and of similar size for L2 and LightGBM.
5. No family recovers nalidixic acid or ciprofloxacin, because the sampled
   k-mers do not carry gyrA S83L and a model cannot split on a feature the
   representation does not hold. This is the prediction that would most clearly
   fail if the representation claim were wrong.

## Alternatives considered

**Tuning each family on its own grid.** Rejected. A family given a wider grid
or a different selection rule would be compared on its tuning budget rather
than on its inductive bias.

**Early stopping for LightGBM.** Rejected. It needs a validation split carved
out of training, which no other family gets, and it would make the number of
trees a fitted quantity selected on data the logistic models do not see.

**Running XGBoost as well.** Declined, with the reason stated in the response
letter. See above.

**Unitig features.** Declined. Building a unitig representation replaces the
whole feature stage, and the introduction is being rewritten to scope the
representation finding to subsampled sketches, which is where the claim belongs.
A lossless representation retains point mutations by construction, so the
comparison would confirm an argument rather than test one.

**The maximal cohort as well as the common cohort.** Rejected for this stage.
The gap comparison the comments ask for is defined on the common cohort, where
every strategy sees the same isolates, and running both cohorts would double the
compute for a secondary table.

## Consequences

- LightGBM enters the pinned environment, with its version recorded in the run
  record and in the methods.
- Three families, 532 tasks each, produce three sets of predictions on the same
  test isolates, so the comparison is paired throughout.
- Whatever the outcome, the manuscript stops resting its two central claims on
  one penalty. If the gaps widen for the other families, the sparsity becomes a
  reported result. If they do not, the claims hold across families.
- A new table reports, per drug and holdout, the gap of each family, and a
  second table the paired difference between each added family and the
  published one, with a percentile bootstrap over the drug and holdout pairs
  and a signed-rank test. That interval says whether a difference holds across
  drugs; the per-pair precision stays where it already is, in the published
  table's own bootstrap intervals. The response letter answers E1, R2.1 and A4
  from these two tables.
- The cost is carried by the two added families, not by the published one. At
  the same training size the L2 family costs about nine times an L1 fit and
  LightGBM about seventeen, measured on real tasks before the full run. Over
  the 532 tasks that is roughly 24, 180 and 300 core-hours, and between 800 and
  900 service units for the three runs together. Memory is not binding: the
  published family is the heaviest of the three at about 10.6 GiB for the
  largest task, so pacing the run against it is conservative for the others.
