# Stage 13. Refitting without the cohort-wide feature steps

## 13.1 Why this stage exists

The question is whether the feature filtering used all 10,521 genomes, and, if
so, whether information from the test isolates entered feature selection.

Half of the question is answered by the code as it stands. The per-task filter
counts training rows only and never looks at a label, so no label of a test
isolate reached any fit. The half that stands up is narrower: before any task
was defined, the matrix was built once over the whole cohort, k-mers present in
fewer than five or absent from fewer than five of the 10,521 genomes were
dropped, and columns with identical presence patterns were merged into one.
Both steps read the presence pattern of every genome, test isolates included.
No label was used, so this is transductive rather than leakage in the usual
sense, but it is still a decision taken with the test isolates in view, and the
manuscript does not say so.

The way to settle it is to remove both steps and refit everything. Decision
0016 fixes the design: both prune thresholds at zero and the merge switched
off, in one variant, because a threshold of one would still drop the features
carried by all 10,521 genomes, which is a cohort-wide decision of the same
kind; all 532 common-cohort tasks, not a sample; the frozen splits reused
unchanged, with a task whose split hash has moved stopping the stage; and the
methods text corrected either way, whatever the refits show.

## 13.2 The task scope

All 532 common-cohort rows of `fold_metrics.tsv` are in scope: 24
antimicrobials over random 120, random_cluster 120, lineage 120, project 95,
country 49, geography 15 and temporal 13 folds, with training sizes from 161 to
7,512. Every one of them has a successful frozen fit whose split hash equals
the one rebuilt here, so the refits differ from the published fits in the
feature matrix and in nothing else.

## 13.3 The alternative matrix

Rebuilt from the frozen sketches, so no genome was downloaded or sketched
again. All 921,736 observed features are kept as 921,736 columns, against
419,872 kept and 271,797 columns in the published matrix, which is 3.39 times
as many columns over 263,732,146 non-zero entries, 4.2% more than the published
252,981,846. The build peaked at 13.7 GB against 5.8 GB for the published one.
The stage refuses to go on unless the row count and the observed feature count
equal the published matrix's, the column count equals the kept feature count,
and the kept feature count equals the observed count, so a matrix that had been
pruned or merged by accident could not be used.

## 13.4 A defect in the first pilot, and what it cost

The first pilot job fitted its four tasks successfully and then failed on its
last line, trying to take the largest ratio of peak memory to training size
from an empty list. The cause was a wrong choice of runner: the pilot called
the plain serial runner, which fits in the current process and records timing
and feature counts but not memory, while only the packed runner of stage 07
starts one child process per task and records that child's own peak memory.
Measuring memory is the entire purpose of a fit pilot, so the pilot had been
unable to produce its one number all along.

The pilot now uses the packed runner with one worker and no memory cap, which
also matches the full run more closely, since there too each child loads the
matrix itself and that load belongs in the measurement. A checkpoint left by an
earlier pass without a memory figure is now deleted rather than reused, so the
fit is repeated instead of being silently accepted without the number the stage
exists to collect. The cost was 4.55 service units and half an hour of
walltime; nothing had to be discarded, because no result depended on it.

## 13.5 What one fit needs

Peak memory over the four pilot tasks: 1.14 GB at 161 training isolates, 4.26
GB at 2,772, 7.67 GB at 5,084 and 11.20 GB at 7,512, with the fits taking 3.4,
62, 108 and 160 seconds. Memory is affine rather than proportional in training
size: about 0.72 GB fixed, which is the matrix load, plus 1.41 MB per training
isolate.

The packing rule, frozen before the pilot ran, takes the largest ratio of peak
memory to training size and adds 10%, which gives 7.95 MB per training isolate.
Because that largest ratio comes from the smallest task, where the fixed matrix
load dominates, the rule estimates the largest task at 58 GB against a measured
11.2 GB, roughly fourfold conservative. The rule was left as frozen: at 28
cores it still puts the run at about 2.4 hours against a 12 hour limit, and
changing how a job is sized after seeing the pilot buys nothing but idle
memory. A later stage that needs the memory could fit the affine model instead.

## 13.6 The refits

All 532 fits succeeded and none failed, in 3 h 14 min of walltime and 19.1
core-hours, peaking at 34.9 GB of the 256 GB requested, for 114.91 service
units. The run record pins the config, the task scope and this stage's matrix
manifest.

The 532 fits carry 522 distinct split hashes. The ten repeats are not an error:
they are country and project holdouts that select exactly the same isolates,
because all of that country's isolates for that drug come from a single
BioProject, as with the Netherlands and PRJNA885502 and with Germany and
PRJNA380388. The frozen run has the same structure.

## 13.7 Neither cohort-wide step changed a reported number

Every recomputed published value had to agree with the committed tables before
any comparison was made, and all of them did: 532 fold AUROC values against
`fold_metrics.tsv` and 84 pooled holdout AUROC values against
`generalisation_drop.tsv`, each to six decimals.

Removing both steps gives the fits 1.40 times as many features to choose from
(p05 1.20, p95 1.49) and slightly denser models, with a median of 226.5
non-zero coefficients against 214.5 and more non-zero coefficients in 394 of
532 fits. The chosen C is unchanged in 488 of 532.

The AUROC does not move. Over the 532 folds the median change is 0.000, with
p05 -0.0029 and p95 0.0026; 31 folds are identical to six decimals, 26 move by
more than 0.005, 12 by more than 0.01 and 3 by more than 0.05. Within every
split strategy the median change is at most 0.0001 in absolute value. Of the 84
pooled random against holdout gaps, 4 move by more than 0.01 and the largest
move is 0.0246.

The three folds that move most are small or unusual rather than systematic. The
largest single change is amoxicillin-clavulanic acid held out on PRJNA809394,
from 0.692386 to 0.870965, which pulls that drug's pooled project gap down from
0.0399 to 0.0219. Ciprofloxacin held out on Germany falls from 0.754274 to
0.697650 on 90 test isolates, and the same split appears a second time as the
PRJNA380388 project holdout. The largest gap changes are cefazolin under the
country holdout, from 0.259561 to 0.235002, and ceftazidime under the geography
holdout, from 0.175421 to 0.195816, in opposite directions.

Of the twelve folds that move by more than 0.01, eight chose a different C,
and they are small in the way that matters: a median of 30.5 resistant test
isolates over a median of 406 test isolates. That is what hypothesis 4
expected, although four of the twelve moved without any change of C.

Hypothesis 1 is the one that fails, and it fails in an informative direction.
It predicted that each task would retain at least 1.545 times as many features,
the ratio of kept k-mers to merged columns, since the matrix itself grew by
3.39 times. The observed median is 1.399. The per-task filter absorbs most of
the difference: the k-mers that the cohort-wide prune removed are rare, and a
column present in fewer than five or absent from fewer than five of a task's
own training isolates is dropped again before the fit. Hypotheses 2 and 3 hold,
with a median absolute AUROC change of 0.000465 against a predicted 0.001 and a
median gap change of 0.00007 against a predicted 0.005.

Conclusion: the cohort-wide prune and the merge of identical presence patterns
did not produce the reported results.
The concern is nonetheless worth stating plainly in the methods,
which will now say that the matrix was built once over the cohort, that this
reads the presence patterns of the test isolates although no label is involved,
and that refitting every task without either step leaves the AUROC unchanged at
a median of 0.000 and every pooled gap within 0.025.
