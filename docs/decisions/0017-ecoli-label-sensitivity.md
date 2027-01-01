# 0017. Sensitivity of the main analysis to the PRJNA1322038 label correction (label_sensitivity_v1)

- Status: accepted
- Date: 2026-12-22
- Applies to: `benchmark/cohorts/ecoli_research_v1/label_sensitivity_v1.json`
  (config 1.0.0), read by `bin/label_sensitivity.py` 1.0.0
- Written before: any fit of this design. What was read first: decision 0004
  and its MIC evidence, decision 0001 on the drug tiers, the endpoint table of
  `genotype_baseline_20261024`, the split engine and the leakage rules in
  `bin/generalisation_benchmark.py`, the 532 common-cohort rows of
  `fold_metrics.tsv`, the two published correlations, and the round 1 review.

## Context

One submitting project, PRJNA1322038, reported R and S the wrong way round.
Decision 0004 established this from the project's own MICs: the median MIC of
the records labelled R is below the median of those labelled S for 26 of 26
antimicrobials, no other MIC-reporting project is inverted for even one
antimicrobial, and the I labels sit between the two groups, which fits a swap
of two labels and not a scrambling of records. Correction PC0001 swaps R and S
for every binary endpoint of the project; after the swap 3 of its 3,281 R/S MIC
observations remain on the wrong side of the other group's median. The
correction was fixed before the corrected baseline was built, and every
endpoint row keeps the uncorrected label in `phenotype_pr5` beside the label
used in `phenotype`.

None of this should be taken on trust. Three things are wanted: the original labels set against the corrected ones, the main analysis
repeated with the project excluded from training and testing, and a statement
of whether the MIC evidence supports a consistent reversal across all
antimicrobials. The third is already answered by the evidence above and needs
no computation, only a clear statement in the response.

The first two need the analysis run again. The manuscript already reports that
leaving the project's test endpoints out of the evaluation moves the median gap
by 0.004 or less under every holdout, and says plainly that this was done with
the models unchanged. That is an accurate statement of a rescoring, and it
answers how much of the measured gap those isolates carry. It does not answer
the question, which is what the study would have concluded without
them, because the project's isolates were in the training sets of almost every
task and no model was refitted.

What the project contributes to the common cohort is small in isolates and
concentrated in drugs the manuscript discusses. It is 134 of 7,850 isolates and
1,906 of 107,205 endpoints, 1.8%, from Pakistan (741 endpoints), Zambia (561),
Thailand (334), Nepal (107), Egypt (77), Nigeria (70) and Ecuador (16). Its
share of a drug's resistant endpoints reaches 31% for
piperacillin-tazobactam, 25% for ertapenem, 21% for ceftiofur, 16% for
meropenem, 15% for aztreonam and 13% for cefepime. Piperacillin-tazobactam is
the drug with the largest lineage gap in the manuscript, 0.112, which stage 10
showed is not a training-size effect and stage 12 showed is carried by weights
that track neither a determinant nor a sequence type. So the project sits
exactly where the manuscript's unexplained findings are.

## Question

Would the study have reached the same conclusions if the project had been
excluded, and what would it have concluded if the labelling error had never
been found?

## Hypotheses

1. The excluded arm loses 134 isolates and 1,906 endpoints. The PRJNA1322038
   project holdout disappears, and the Pakistan, Zambia and Thailand country
   holdouts shrink or become infeasible.
2. Over the drug and strategy pairs the excluded arm shares with the published
   run, the random against holdout gap moves by less than 0.01 at the median.
   1.8% of the endpoints cannot carry the published result.
3. Both published correlations survive the exclusion: the gap still tracks
   mechanism novelty above a Spearman of 0.5 and lineage shift stays near zero.
4. The original-labels arm is the one that moves, and it moves most for the
   drugs whose resistant endpoints came largely from the project. At least one
   drug changes tier, since decision 0001 excluded polymyxin B on the
   uncorrected labels and kept the carbapenems secondary partly because of this
   project.

## Decisions

1. **Two arms, each compared with the published run.** `excluded` drops every
   endpoint of PRJNA1322038 before anything else is derived.
   `original_labels` restores `phenotype_pr5` as the label of every endpoint,
   which undoes PC0001 and nothing else, and drops no isolate.
2. **Each arm re-derives the drug plan, the cohort and the splits** with the
   same config, the same split seed and the same rules, and validates every
   task with the same leakage checks and the same cross-validation
   reconciliation. The frozen splits are not reused: the excluded arm has a
   different cohort, and in the original-labels arm the labels that the
   stratified fold assignment balances have changed. Reusing them would make
   each arm a different analysis from the published one in two ways at once.
3. **Scope is the common cohort over all seven split strategies**, and within
   each arm every drug its own plan makes feasible. Comparisons are limited to
   the drug and strategy pairs an arm shares with the published run, and the
   drugs that enter or leave are named rather than quietly dropped.
4. **The feature matrix and the per-task filter are unchanged**, so that the
   labels and the cohort are the only things that move. Stage 13 has already
   shown that the matrix build does not carry the result.
5. **Primary quantities**: pooled random and pooled holdout AUROC per drug and
   strategy, the random against holdout gap, and the two published Spearman
   correlations recomputed on the arm's own gaps. Each arm is scored against
   its own labels, because the question is what the study would have reported,
   not how a model fitted on one set of labels scores against another.
6. **The determinant-rule comparison is not recomputed here.** Under the
   original labels its answer is already on record: the Effect table of
   decision 0004 gives rule sensitivity and specificity before and after the
   correction for the seven drugs the project tested heavily, and it is that
   table, not a new fit, that shows what the rule baseline looked like on the
   uncorrected labels.
7. **Every published value this stage recomputes must match the committed
   tables to six decimals before any comparison is made**, as in stages 10, 12
   and 13: the pooled holdout AUROC against `generalisation_drop.tsv` and the
   two correlations against their published values of 0.656653 and -0.181352.
8. **Nothing is selected on the outcome.** Both arms are reported whatever they
   show, and the manuscript's existing exclusion paragraph keeps its figures
   and gains the refitted ones beside them, so that a reader can see which
   question each answers.

## Consequences

The published run stays the primary analysis; neither arm replaces it. The
paragraph that reports a median gap change of 0.004 or less keeps that figure
and says, as it already does, that the models were unchanged; the refitted
figures of both arms join it, and Table S6 gains the refitted columns.

Both arms fit against the published matrix, and the memory per fit is the one
stage 07 measured for it. The estimate written here before the stage ran was
about 8 core-hours for 532 tasks and roughly 150 service units for the two arms
on 28 cores, with a margin for a failed submission. That was wrong by a factor
of four. It scaled the published run's per-fit timings over the 532 frozen
tasks, but each arm derives its own splits and the two arms carry 1,061 tasks
between them, the original-labels arm holding the extra imipenem tasks and more
resistant endpoints per task. The measured cost is 22.3 and 25.5 core-hours,
about 660 service units in all.

A drug that changes tier in the original-labels arm is a finding, not a
nuisance: it shows that the error reached the study's design and not only its
numbers.

## Alternatives considered

- **Rescore the published predictions without the project**, as the manuscript
  does now: rejected as the only answer. It cannot say what the study would
  have concluded, because the project's isolates trained almost every model. It
  is kept as a second figure beside the refit, since the two answer different
  questions.
- **Reuse the frozen splits in the original-labels arm**, on the ground that
  the isolate membership does not change: rejected. The fold assignment
  balances R and S counts per unit, so the splits a study would have frozen on
  the uncorrected labels are not the splits that were frozen.
- **Rebuild from the uncorrected baseline `genotype_baseline_20261018`**:
  rejected. The corrected baseline carries the uncorrected label of every
  endpoint in `phenotype_pr5`, so one hash-pinned input serves both arms, and
  the earlier build differs in a second way, having been made before the
  mapping revision.
- **Drop the project from the study**: rejected in decision 0004 and not
  reopened here. It would remove all of the Pakistani and Zambian isolates and
  half of the Thai ones, and its MICs are usable.
- **Re-derive every label from MIC values under harmonised breakpoints**: a
  different question, and answered where the MIC coverage allows rather than
  here.
