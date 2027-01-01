# 0016. Refitting without the cohort-wide feature steps (transductive_filter_check_v1)

- Status: accepted
- Date: 2026-12-21
- Applies to: `benchmark/cohorts/ecoli_research_v1/transductive_filter_check_v1.json`
  (config 1.0.0), read by `bin/transductive_filter_check.py` 1.0.0, corrected
  to 1.0.1 so that the fit pilot records each fit's peak memory; no decision
  below changed
- Written before: any fit of this design. What was read first: the feature
  matrix manifest of generalisation_v1, the per-task filter in
  `bin/generalisation_benchmark.py`, the feature block of the benchmark config,
  the 532 common-cohort rows of `fold_metrics.tsv`, the sketch sizes of 200
  sampled genomes, the stage 07 fit pilot, and the round 1 review.

## Context

Methods lines 258 to 262 can be read as saying that feature filtering used all
10,521 genomes, which raises the question whether information from the test
genomes entered feature selection.

Two steps have to be separated, because only one of them is what that reading
describes.

The per-task filter is not cohort-wide. For each task it counts carriers among
that task's training isolates alone, keeping a feature present in at least five
and absent from at least five of them, and labels never enter it. Nothing about
the test isolates is used, so the comment does not apply to this step.

Two steps before it are cohort-wide, and the comment does apply to them.

1. A prune at matrix build time drops features present in fewer than five, or
   absent from fewer than five, of all 10,521 genomes. 921,736 sampled 31-mers
   were observed and 419,872 kept.
2. K-mers with identical presence over all 10,521 rows are merged into one
   matrix column, which took the 419,872 kept k-mers to 271,797 columns.

Both read the test genomes' presence patterns, so both are transductive in the
sense the comment means, even though neither reads a label.

Both also have an argument that they cannot change a fitted model, and the
arguments are worth stating because they are what the empirical check is
expected to confirm.

The prune's thresholds are the per-task filter's thresholds, five and five, and
a task's training isolates are a subset of the 10,521 rows. A feature carried by
fewer than five genomes is therefore carried by fewer than five training
isolates in every task, and the per-task filter drops it in every task. The same
holds for the absence threshold. The prune removes only features no task could
ever have used.

The merge keeps a group of k-mers together only when their presence agrees on
every row, test rows included, so a group's single column is equal to each of
its members on every row of the matrix. For an L1-penalised linear model,
spreading a weight w over k identical columns at w/k each gives the same fitted
values and the same penalty as one column at w, so the objective, the chosen C
and the predictions are unchanged. Where the merge uses the test rows at all, it
uses them to decline to merge: two k-mers that agree on the training isolates
but differ on a test isolate stay separate.

An argument is not a measurement, and the measurement is what is owed
here. The cheapest honest answer is to remove both steps and refit.

## Question

Does removing both cohort-wide feature steps change any reported number?

## Hypotheses

1. The number of features each task retains rises, by at least the ratio of
   kept k-mers to merged columns, 1.54, and by more where the prune mattered.
   The matrix itself goes from 271,797 columns to all 921,736 observed k-mers.
2. Per-task AUROC is unchanged beyond solver tolerance, median absolute
   difference below 0.001, because the arguments above hold.
3. The published random against holdout gaps move by less than 0.005 at the
   median.
4. Any task that does move materially is a small one whose inner
   cross-validation picks a different C, not a task that loses an advantage it
   had been getting from the test genomes.

## Decisions

1. **Both cohort-wide steps are removed together**, in one variant: the matrix
   is rebuilt with both prune thresholds at zero, which keeps every observed
   feature including those carried by every genome, and with the merge switched
   off. A threshold of one would still drop the features present in all 10,521
   rows, which is a cohort-wide decision of the same kind. The
   two steps are transductive in the same sense, and answering for one while
   leaving the other in place invites the same comment a second time. Nothing
   else about the features changes: the same sketches, k of 31, scaled 200,
   hash seed 42.
2. **Scope is every common-cohort task**, all 532 folds across the seven split
   strategies, so the answer cannot be read as resting on a chosen subset. The
   common cohort is the one the paper's figures and the review's comments are
   about.
3. **The frozen splits are reused unchanged.** Each refit recomputes the split
   hash of its frozen record and the stage stops if any task differs, so only
   the feature matrix is allowed to vary between the two runs.
4. **The comparison is per-task AUROC and the published gaps.** For each task,
   AUROC on its own test isolates under the two matrices; then the pooled
   AUROC per drug and strategy, assembled exactly as the published tables are,
   and the random against holdout gaps recomputed from them. The stage refuses
   to continue unless the frozen predictions reproduce the published random and
   holdout AUROC of `generalisation_drop.tsv` to six decimals.
5. **A fit pilot runs first.** The wider matrix changes the bytes a fit needs
   per training isolate, and the stage 07 packing rate was measured on the
   merged matrix. Four tasks spanning the training size range are fitted and
   their peak memory recorded before the full job is sized.
6. **Nothing is selected on the outcome.** The 532 tasks, the comparison and the
   thresholds above are fixed here.
7. **Reading the result.** If per-task AUROC is unchanged, the cohort-wide steps
   gave the model nothing, and the methods text can say so with a measurement
   behind it. If performance falls when the steps are removed, the published
   numbers were flattered by them and the affected tasks must be reported. If
   performance rises, the steps cost the model something, which is also
   reportable and does not touch the concern.
8. **The methods text is corrected either way.** The current wording lets a
   careful reader conclude that the per-task filter is cohort-wide, which it is
   not. The revision separates the three steps explicitly and says which of them
   reads the test genomes.

## Consequences

- One matrix build of about 266 million non-zero entries, built on the
  workstation where the merged matrix peaked at 5.8 GB, then transferred to the
  national facility for the fits.
- 532 refits at scaled 200 with roughly 1.5 times the columns of the published
  run. The pilot sizes the job; the expectation is a few hundred service units,
  against the 4.85 KSU left in the quarter.
- The per-fit records and the alternative matrix stay local. The published
  tables are the per-task comparison, the pooled gaps and the run record.

## Alternatives considered

- **Drop only the prune.** Cheaper, and the prune is the step those line
  numbers point at. Rejected: the merge is transductive in the same sense, so
  the question would simply return.
- **Answer with the argument alone.** The invariance arguments are sound and
  cost nothing. Rejected as the whole answer: the question is about the data,
  and an unverified proof about one's own pipeline is what the hash provenance
  in this project exists to avoid.
- **Refit a representative subset.** Would save most of the compute. Rejected
  because the quarter's allocation covers the full set, and a subset invites a
  question about how it was chosen.
- **Rebuild the per-task filter to use training rows for the merge as well.**
  This would merge within each task's training isolates, which is defensible but
  changes the feature space per task and makes the two runs harder to compare.
  Rejected in favour of removing the steps outright.
