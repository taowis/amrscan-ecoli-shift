# Stage 14. Label and project sensitivity

## 14.1 Why the stage was run

Three things have to be shown about PRJNA1322038, the project whose resistant
and susceptible labels were found inverted and corrected by rule PC0001 before
any model was fitted: that the correction is right, what the study would
report without the project, and what it would report under the original
labels.

The first question needs no new computation. The evidence in decision 0004 is
already complete: within the project the resistant group's median MIC is below
the susceptible group's for 26 of 26 antimicrobials, no other MIC-reporting
project shows an inversion for any antimicrobial, intermediate labels sit
between the two groups, and after the swap only 3 of 3,281 resistant and
susceptible MIC observations remain on the wrong side. The response letter
cites that table rather than a new fit.

The other two questions do need refits, because the project's isolates sit in
the training set of almost every task. The manuscript already reports that
dropping the project's test endpoints with the models unchanged moves the
median gap by no more than 0.004, and that statement is accurate, but it
answers how much measured gap those isolates carry, not what the study would
have concluded without them.

The project is 134 of the 7,850 common-cohort isolates and 1,906 of its 107,205
endpoints, 1.8 per cent. It is a much larger share of some drugs' resistant
endpoints: piperacillin-tazobactam 31 per cent, ertapenem 25, ceftiofur 21,
meropenem 16, aztreonam 15, cefepime 13. Three of those drugs carry findings
the study cannot otherwise explain, so the sensitivity analysis is worth its
compute.

## 14.2 What was frozen before anything was computed

Two arms. `excluded` drops the project's endpoints before the drug tiers, the
cohort and the splits are derived. `original_labels` restores each endpoint's
submitted label, undoing PC0001 and only PC0001, without dropping an isolate.

Both arms re-derive the plan, the cohort and the splits with the published
configuration, seed and rules, and each task passes the same leakage checks and
cross-validation reconciliation as the published run. The frozen splits are not
reused: the `excluded` cohort has changed, and the fold assignment balances the
resistant and susceptible counts that `original_labels` changes. Reusing them
would make each arm differ from the published analysis in two places at once.

The feature matrix and the per-task filter are unchanged, since stage 13 showed
the matrix build carries none of the result. Each arm is scored against its own
labels, because the question is what the study would have reported, not how a
model fitted on one label set scores on another. Nothing was selected on the
outcome, and every published value the stage recomputes had to match the
committed tables to six decimals before any comparison was allowed.

## 14.3 A rounding defect found by the reproduction gate

The check stage failed the first time, on ampicillin under the country
holdout: the recomputed lineage shift was 0.6697053603034133 against a
published 0.669706. The stage's own fold table rounded each fold's total
variation distance to six decimals before taking the test-size-weighted mean,
while the published pipeline averages the unrounded folds. The value is now
kept at full precision in the row and rounded only when the table is written.
With that fixed the check reproduced both published correlations exactly,
0.656653 and -0.181352, along with all five per-pair quantities for all 84
pairs.

This is the gate doing its job. A six-decimal disagreement in the sixth place
would have been easy to wave away, and it would have meant every arm figure was
computed by a slightly different rule from the published one.

## 14.4 An addition to the benchmark module

The arms have to recompute the drug tiers, which the published endpoint loader
cannot do because it returns only the drugs the published plan selected. The
loader gained an option to return every drug, tiers included; the default
behaviour is unchanged. The change was checked by rebuilding all 1,069 published
splits through the benchmark module's own frozen-split check, which reproduced
every split hash, so nothing published depends on it.

## 14.5 The uncorrected labels would have changed the study's design

The clearest result does not need a single fit. Under the original labels
imipenem moves from excluded to secondary: it goes from 0 resistant endpoints to
163, and from 0 tasks to 15. The study would have covered 25 antimicrobials
rather than 24. Ceftriaxone gains a Thailand country holdout. Several drugs gain
resistant endpoints: amikacin 59 to 189, meropenem 78 to 189, ertapenem 90 to
192.

So the label error, left uncorrected, would not only have moved numbers. It
would have decided which drugs the study covered, because decision 0001 selected
the tiers on resistant-endpoint counts.

## 14.6 Dropping the project barely moves the findings

On the 84 pairs the `excluded` arm shares with the published run, the gap shifts
by a median of 0.000, with a 5th to 95th percentile range of -0.009 to +0.030
and a largest absolute shift of 0.078. Two pairs move by more than 0.05 and none
by more than 0.1. The two correlations become 0.605 for the unseen mechanism
fraction and -0.208 for lineage shift, against the published 0.657 and -0.181.
Direction, magnitude and conclusion all hold.

The individual movers are consistent with the project's share of each drug.
Ceftazidime under the temporal holdout rises from +0.222 to +0.300, and the
project holds 10 per cent of that drug's resistant endpoints. Ertapenem under
the lineage holdout falls from +0.078 to +0.014, and the project holds 25 per
cent.

One mover needs to be reported in the manuscript rather than left in a table.
Piperacillin-tazobactam has the largest lineage-holdout gap of all 24
antimicrobials at +0.112, and stage 10 showed it is not a training-size effect
and stage 12 that its weights track neither determinants nor sequence type.
Without this project the gap is +0.063. The project holds 31 per cent of that
drug's resistant endpoints, so part of the study's largest lineage gap does rest
on one submission, and the revision should say so.

## 14.7 The uncorrected labels would have inflated domain shift

On the same 84 shared pairs the `original_labels` arm shifts the gap by a median
of +0.007, a 95th percentile of +0.165 and a largest shift of +0.325, with 23
pairs above 0.05 and 12 above 0.1. The shifts are almost all positive: under the
original labels the model's generalisation looks considerably worse than it is.
The extreme cases are ceftriaxone under the temporal holdout, +0.010 to +0.335;
ceftazidime under geography, +0.166 to +0.405; ceftazidime under country,
+0.071 to +0.256; ampicillin under temporal, +0.018 to +0.201; cefepime under
geography, +0.112 to +0.277; and trimethoprim-sulfamethoxazole under country,
+0.012 to +0.176.

The central correlation weakens as well: the unseen mechanism fraction falls
from 0.657 to 0.583 across the arm's 85 pairs, or 0.615 on the 84 shared ones,
and lineage shift moves from -0.181 to -0.255.

Taken with the tier change, this is the sensitivity result worth reporting. An
uncorrected label inversion in 1.8 per cent of the endpoints would have changed
which drugs the study covered, inflated the headline domain-shift gaps, and
weakened the correlation the paper's main claim rests on. The determinant-rule
comparison under the original labels is not recomputed here, because decision
0004 already records it: sensitivity falls to 0.158 for ertapenem, 0.214 for
imipenem and 0.306 for meropenem, against 0.506, 0.886 and 0.857 after the
correction.

## 14.8 Platform agreement

Thirty-one fits were repeated on the workstation, 15 per arm plus the fit kept
from the smoke test. All 31 prediction tables are byte-identical to the
facility's. The metrics records differ only in the finish timestamp, the elapsed
seconds and the peak memory; AUROC, the selected C, the feature counts, the
non-zero coefficient counts and the split hashes agree.

## 14.9 Compute, and a bad estimate

The two jobs together used about 660 SU: 513 fits in 22.3 core-hours and 548 in
25.5, each on 28 cores with a peak of about 138 GB of the 256 GB requested.

Decision 0017 budgeted 150 SU, so the estimate was out by a factor of four. It
was made by scaling the published run's per-fit timings over the 532 frozen
tasks, but each arm re-derives its own splits and the two arms together carry
1,061 tasks, with `original_labels` holding the extra imipenem tasks and more
resistant endpoints per task, which makes its fits dearer. The budget line in
the decision record has been corrected to the measured figure.
