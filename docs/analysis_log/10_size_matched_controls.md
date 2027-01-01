# 10 Size-matched random training controls

## 10.1 Why this stage exists and what was frozen

This stage builds the control the gap comparison needs: a random training set
with the same size as each holdout's, scored on the same test isolates, so
that the holdout gap can be split into the part that comes from having less
training data and the part that comes from the shift itself. The submitted manuscript
already listed this control as missing, and attributed part of the cefazolin
country gap of 0.260 to its training set of 161 isolates without measuring how
much of that a random split of the same size would produce.

The design was frozen in decision 0012 before any draw was made. The decisions
that mattered:

- Match both training size and training class balance. A control that matched
  size alone would leave the change in resistant share inside the residual,
  and the group holdouts change both.
- Draw the control from the drug's eligible isolates minus the task's test
  isolates, with nothing else constrained, so that the control is the
  random-split comparison and not a second structured split.
- Twenty draws per task rather than five. Five gives intervals too wide to tell
  a small matched gap from a moderate one, and compute was available.
- Keep the features, the model, the C grid, the inner cross-validation and the
  threshold of the frozen benchmark, and recompute the per-task feature filter
  on each drawn training set, because that filter is part of the model and is
  defined on training isolates only.
- Report the residual gap as well as the matched gap, and recompute the 84-pair
  correlations on the residual, so that the central claim is retested rather
  than restated.

Hypothesis 2 of the decision record predicts that cefazolin under the country
holdout will be reproduced in large part by the control. It is stated in
advance because it would weaken a published sentence, and the stage is run to
test it, not to confirm the earlier reading.

Scope from `generalisation_v1/fold_metrics.tsv`: 292 common-cohort holdout
tasks, 120 lineage folds, 49 country, 95 project, 15 geography and 13 temporal
holdouts, with training sets from 161 to 7,512 isolates. The smallest of
these are the country holdouts, where the size concern is sharpest. Twenty draws per task gives
5,840 fits at scaled 200, about five and a half times the original benchmark,
which is why the fits go to Gadi and not to the workstation.

## 10.2 Inputs and scope, checked

The configuration was written by the freeze step with the upstream hashes read
from the frozen stages. Its ten shared upstream entries repeat the
representation_sensitivity_v1 hashes without change; the six new ones cover the
files this stage reads directly, the two drop tables and the stage 07 fit pilot
the memory packing uses.

The check step rebuilt every frozen task from the committed inputs, confirmed
each split hash against the benchmark manifest, and found the scope the
decision record states: 292 common-cohort holdout tasks, 120 lineage, 49
country, 95 project, 15 geography and 13 temporal, over 24 antimicrobials,
with training sets from 161 to 7,512 isolates.

## 10.3 The control as designed is degenerate, for every task

The draw step produced 20 draws for all 292 tasks and reported none as
not applicable. Each draw was then checked on its own: every one holds exactly
the task's number of training isolates and exactly its number of resistant
training endpoints, none overlaps the task's test isolates, none repeats an
isolate, and all 5,840 draws carry a distinct seed. Repeating the step gave a
byte-identical draw summary.

The draws are nonetheless useless, and the reason is structural. For every one
of the 292 tasks the eligible pool, once the task's test isolates are removed,
is exactly the task's own training set: the slack between pool and training
size is zero for all 292, under every strategy. A holdout task trains on
everything that is not its test set, so after removing the test isolates there
is nothing left to choose from and the single possible draw is the holdout's
own training set.

Two fits on the smallest task, cefazolin under the country holdout with its 161
training isolates, confirmed what that implies: the two draws selected the same
161 isolates, used the same 65,510 features and 37 non-zero coefficients, and
produced predictions identical to each other and an AUROC of 0.658756,
identical to the published holdout AUROC. The matched gap equals the holdout
gap and the residual gap is zero by construction, for every task and every
drug, however many draws are made.

The premise in decision 0012 was wrong. It assumed a group holdout wastes
training data that a random split of the same test size could have used. It
does not. What makes a holdout's training set small is the size of its test
set, and those isolates are unusable by definition. The comparison the gap is
measured against is the random five-fold split, which trains on about 80% of
the cohort: for cefazolin that is 2,016 training isolates against the 161 left
once the USA is held out. The size difference is real,
but it cannot be controlled by redrawing a training set of the same size from
the same remainder.

The cost of finding this was two model fits. Decisions 2, 4 and 5 of decision
0012 have to be replaced before any further compute is spent, and the stage
cannot report anything until they are.

## 10.4 What a working control looks like

The control has to shrink the comparator rather than redraw the holdout. For
each holdout task, take the random five-fold split of the same drug, subsample
each random fold's training set to the holdout's training size and resistant
count, and score it on that random fold's own test isolates. The matched gap is
then the full random-split AUROC minus the size-reduced random-split AUROC on
identical test isolates, which is what a random split loses from training size
alone, and the residual gap is the published holdout gap minus that quantity.

Both gaps are then measured against the same full random-split baseline, and
both keep the discipline of comparing predictions on identical endpoints,
although the two sets of endpoints are not the same: the holdout gap is
measured on the holdout's test isolates and the matched gap on the random
fold's. That difference is a real limitation of the control and is reported
with it.

The sampling is no longer degenerate under this design: a random fold's
training set holds about 80% of the drug's eligible isolates, so subsampling it
to a holdout's size leaves a genuine choice, and the 20 draws measure the
variability of that choice.

The report stage reproduced the published numbers it checks against: the
recomputed random and holdout AUROC of all 292 tasks and 84 drug and strategy
pairs match `generalisation_drop.tsv` to the six decimals it is written to, and
the two published correlations come back as 0.656653 with the unseen-mechanism
fraction and -0.181352 with lineage shift. That part of the machinery is sound
and is kept.

## 10.5 The second design, and what the split sizes say before any fit

Decision 0013 replaces decisions 2, 4 and 5 of 0012. The control now cuts the
comparator instead of redrawing the holdout: for each deficient holdout task,
each of the drug's five random folds has its training set cut to that holdout's
size, the fold's own test isolates are predicted as the benchmark predicts
them, and pooling the five folds gives one out-of-fold prediction for every
eligible isolate per draw. Every quantity is still computed on the holdout's
own test isolates, each isolate's prediction taken from the fold that held it
out, which is exactly how the published random comparator is assembled, so the
holdout gap and the matched gap are measured on identical endpoints after all.
Two variants are drawn, one matching size only and one matching size and
training class balance.

Reading the five random folds of each drug against the 292 holdout tasks
settles most of the question without a model. The deficit of a task is its
training size subtracted from the smallest random fold's:

- 192 of the 292 tasks have a deficit of zero or less. Their training sets are
  at least as large as the comparator's, so training size cannot explain any
  part of their gap, and they are not fitted. This covers 82 of the 120 lineage
  folds, 67 of the 95 project holdouts, 29 of the 49 country holdouts and 11 of
  the 13 temporal holdouts. Hypotheses 3 and 4 of decision 0013 are already
  largely answered by this count.
- 100 tasks are deficient. For 41 of them every fold can supply the holdout's
  resistant and susceptible counts, so both size and balance can be matched.
  For the other 59 no fold can: 48 holdouts train on more resistant endpoints
  than a random 80% fold holds, and 11 on more susceptible ones. That is itself
  an effect of the holdout, and for those tasks only the size-matched variant is
  reported, with the shortfall recorded.
- cefazolin under the country holdout, the case the manuscript singles out, has
  the largest deficit in the set: 161 training isolates against the
  comparator's 2,016, a deficit of 1,855, and both variants are available for
  it.

Controls are identified by drug, variant and target counts rather than by the
task they came from, so tasks with the same target share their fits: the 100
deficient tasks need 94 size-only and 41 size-and-balance targets, which with
five folds and twenty draws is 13,500 fits.

The plan was checked the same way the first design's draws were. Every rebuilt
control training set holds exactly its target's isolate count, and its resistant
count where the variant matches balance; every one is drawn only from its
random fold's own training isolates and never reaches into that fold's test
isolates; every control's test set equals the frozen random fold's test set;
and all 13,500 carry a distinct seed and a distinct split hash. The degeneracy
of the first design is gone: four fits of the cefazolin size-and-balance target
gave four different models, with 73,663 to 75,081 features kept and 37 to 64
non-zero coefficients.

## 10.6 Cost, and why the fits are affordable

The per-fit timings in the frozen task records put the whole original benchmark
at 15.6 CPU-hours for 1,069 fits, and the control targets are mostly smaller
than a full benchmark task, so 13,500 fits come to about 80 CPU-hours. The
stage 07 fit pilot at scaled 200 gives 1.72 MB of peak memory per training
isolate, so the largest target, at 5,862 training isolates, needs about 10 GB
and the fits pack 26 to a 28-core 256 GB node. The budget written into decision
0013 is 600 service units, which leaves room for Gadi cores being slower than
the workstation and for one failed submission.

The report stage runs end to end on the plan with the controls missing, and its
checks pass: the recomputed random and holdout AUROC of all 292 tasks and of
every complete pooled row match the published table, the 84 complete size-only
pooled rows cover the 84 published drug and strategy pairs, and the 192 tasks
with no deficit already carry a matched gap of exactly zero.

## 10.7 Moving the stage to Gadi, and the platform agreement

The feature matrix is 972 MB and the stage 07 checkout on Gadi already held a
copy, so it was taken from there instead of being sent again; its
`feature_manifest.json` hashes to the value the config pins, so it is the right
matrix. Everything else the upstream check reads was sent from the workstation
and arrived with the same hashes, the plan and the config among them. The first
attempt at the fit stage on Gadi stopped on its own upstream check with three
files missing, because the sync script did not carry the two result tables and
the drop explanation that the check hashes; they were added to the script and
sent.

One fit was repeated on Gadi before the jobs were submitted,
`size_and_balance__cefazolin__n161__r98__fold1__draw00`. Its prediction file is
byte for byte identical to the workstation's, with the same split hash, the
same 73,937 features and the same 64 non-zero coefficients, which is the same
agreement stage 07 found for R0.

The 13,500 fits were submitted as two jobs, one per variant, 28 cores and
256 GB each with the stage 07 memory packing turned on. Rebuilding the control
training sets before the first fit takes about a minute of one core, which the
resumable checkpoints pay for only once per job.

Open at this point: the jobs are queued, so no control result exists yet. The
report and the platform check are the remaining steps.

## 10.8 The fits, and one defect in how they were recorded

Both jobs finished and exited 0. All 13,500 fits carry status `success`, none
is `failed` or `resource_failed`, every fit has its prediction file, and the
split hashes are distinct within each variant, 9,400 and 4,100. The two run
records pin the same config, targets, task scope and feature manifest hashes
that the plan was frozen with, so nothing upstream moved between the plan and
the fits.

`size_only` ran 12 h 03 m for 297.8 core-hours and `size_and_balance` 3 h 57 m
for 103.6 core-hours, both holding 2808% of their 28 cores. Memory stayed well
inside the request, 122 GB and 144 GB of 256 GB, and the largest single fit
peaked at 7.9 GB, close to the 10 GB the stage 07 pilot predicted for the
largest target. The project's quarterly use rose from 24.09 to 24.23 KSU, which
matches the 600 SU budgeted in the decision record. An earlier estimate of 900
to 1,000 SU assumed both jobs would run the full wall time; `size_and_balance`
finished in four hours, so it did not.

One defect was found while checking the results. Both variants were fitted into
the same output directory, and the run stage wrote its record to a single
`run_record.json`, so the record of the variant that finished first was
overwritten and only `size_only` survived. The fits themselves were not
affected. The stage now writes one `run_record_<variant>.json` per variant, the
two records were rebuilt from the finished fits without refitting, and the
13,500 per-fit records were checked independently of the run record before the
rebuild.

## 10.9 What the control shows: sample size explains little of the gap

192 of the 292 holdout tasks have no size deficit at all, so for them the
matched gap is exactly zero and the question does not arise. Over the 100 tasks
that do have a deficit, the median holdout gap is 0.0088, the median matched
gap 0.0004 and the median residual gap 0.0093. By holdout type the median
matched gap is 0.002 for country, 0.003 for temporal, 0.001 for geography and
0.000 for both lineage and project.

Pooled per drug and holdout, the pattern holds where the losses are largest.

| Antimicrobial | Holdout | Holdout gap | Matched | Residual | Size share |
| --- | --- | --- | --- | --- | --- |
| Cefazolin | country | 0.260 | 0.064 | 0.195 | 0.25 |
| Ceftazidime | temporal | 0.222 | 0.005 | 0.217 | 0.02 |
| Cefepime | country | 0.187 | 0.019 | 0.168 | 0.10 |
| Cefepime | temporal | 0.185 | 0.001 | 0.183 | 0.01 |
| Nalidixic acid | project | 0.177 | -0.013 | 0.189 | -0.07 |
| Nalidixic acid | geography | 0.175 | 0.007 | 0.168 | 0.04 |
| Piperacillin-tazobactam | lineage | 0.112 | -0.017 | 0.130 | -0.16 |

Cefazolin under the country holdout is the one case where training size carries
a real share of the loss: a quarter of its 0.260 gap is reproduced by cutting
the random comparator to the same 161 training isolates, leaving 0.195. It is
also the extreme case, the holdout with the largest deficit of all 292 tasks.
Everywhere else the matched gap is close to zero and the loss survives the
control almost intact. Two pooled rows have a slightly negative matched gap,
which means the cut comparator scored a little above the full one; with 20
draws that is within the spread rather than a real gain from less training
data.

Piperacillin-tazobactam under the lineage holdout deserves its own note,
because it carries the largest lineage gap of the 24 antimicrobials and was not
discussed when the benchmark was first written up. Its matched gap is negative,
so training size explains none of it.

Recomputing the two correlations on the residual gap leaves both as published:
0.627373 against 0.656653 for the fraction of resistant test isolates whose
mechanism was absent from training, and -0.181797 against -0.181352 for lineage
shift. Removing the part of the gap that a smaller training set alone would
produce does not change which variable the gap follows.

Conclusion: shrinking training sets are a real but minor contributor, confined
to the few holdouts that remove most of a drug's data, and the mechanism
reading of the benchmark stands after the control. The limitation to state with
the result is that the control measures what a random split loses from training
size alone, which is the right comparison for the published gap but is not a
measure of how hard the held-out population itself is.

## 10.10 Platform agreement after the fits

Twenty fits of the amikacin `size_and_balance` target were repeated on the
workstation and compared with the Gadi fits. The 20 prediction files are byte
for byte identical, and the 20 metrics records differ only in `finished_at`,
`seconds` and `max_rss_bytes`: AUROC, the chosen C, the features used, the
non-zero coefficients and the split hash all agree exactly. This is the same
agreement stage 07 found between the two platforms, now on fits produced by
this stage rather than on a single rehearsal fit.
