# Stage 16. A second and a third model family

## 16.0 Why the stage exists

The study needs a comparison against a few commonly used machine learning
methods. The objection behind that is specific and reasonable. The study's two central claims,
that random splitting is only mildly optimistic and that lineage novelty costs
little, rest on an L1-penalised linear model whose sparsity favours a handful
of high-signal acquired resistance genes. A family that aggregates weak signals
across the genome, such as an L2 penalty or a tree ensemble, has more
opportunity to learn the clonal background and could lose more when the
lineage changes. There is no way to answer that except by fitting them.

## 16.1 The environment

LightGBM was added to a copy of the published benchmark pins rather than to the
published environment itself, so that the refitted L1 family has to reproduce
the published numbers from packages installed separately. The pins came back
identical on the workstation and at the national facility: numpy 2.3.3,
scipy 1.16.2, scikit-learn 1.7.2, LightGBM 4.7.0.

## 16.2 The matrix is int8 and LightGBM is not

The first fit failed with "Expected np.float32 or np.float64, met type(int8)".
The published feature matrix is an int8 presence matrix, which the linear
solvers accept and LightGBM does not. Casting the whole matrix would have
tripled its footprint, so the cast was put behind a thin wrapper that converts
one task's training and test submatrices on the way into the fit. The cast is
exact for a 0/1 matrix. The published family's path is untouched by this.

## 16.3 The published path survives the patch

Adding the family switch meant editing the module that produced the published
fits, which is the one thing this round has to avoid breaking. Two checks were
run afterwards. The 1,069 frozen splits were rebuilt through the patched module
and every hash matched the frozen manifest, including the matrix figures. The
268 tests of the suite passed. The L1 code path is byte for byte the one that
produced the submitted results.

## 16.4 Which solver the L2 family uses

The published family uses liblinear. An L2 fit can also be done with lbfgs,
which was about a third faster on the two tasks tried, but changing the solver
would have introduced a second difference alongside the penalty, and the point
of the stage is to vary one thing. The L2 family therefore keeps liblinear, and
the extra cost is carried.

## 16.5 What the fit pilot measured

The pilot fitted the two largest tasks and the median one for each family. It
reached the four-hour wall time during the second LightGBM task and was killed,
so the stage record was never written; the numbers below are read from the job
log. They are what the full run needed.

| family | ampicillin, Pakistan holdout (n_train 7,512) | ampicillin, project holdout (7,512) | chloramphenicol, lineage fold 1 (3,506) |
|---|---|---|---|
| L1 | 303.9 s, 10.6 GiB | 300.8 s, 10.6 GiB | 153.2 s, 5.4 GiB |
| L2 | 2,875.8 s, 7.9 GiB | 3,328.6 s, 7.9 GiB | 808.7 s, 4.1 GiB |
| LightGBM | 5,291.3 s, 8.4 GiB | not reached | not reached |

Each figure covers a whole task, that is the three inner cross-validation folds
at each of the three candidate values and the final fit, ten fits in all.

Two things follow. Memory is not the binding constraint and the published
family is the heaviest of the three, so pacing the run against the memory the
L1 fits need is conservative for the other two. Time is the constraint: at the
same training size the L2 family costs about nine times the published one and
LightGBM about seventeen. Over the 2,060,465 training isolates the 532 tasks
hold in total, that is roughly 24 core-hours for L1, 180 for L2 and 300 for
LightGBM, so the three jobs were given five, twenty and thirty-six hours of
wall time on a 28-core node. The fits are resumable, so a job that still runs
short is resubmitted rather than restarted.

The pilot itself cost 35.85 service units and the three runs are expected to
cost between 800 and 900, against the 4.4 thousand left in the quarter.

## 16.6 What has not been decided yet

Nothing is compared until the refitted L1 family reproduces the 84 published
drug and holdout pairs to six decimals. The hypotheses written before the fits
are in the decision record and are left as written.

## 16.7 The fits

All three families finished with 532 successful fits and no failure. The
published family took 19.7 core-hours, the L2 family 177.8 and LightGBM 528.6.
The LightGBM figure is about three quarters above what was planned for it. The
pilot had fitted only the largest task of that family before it ran out of wall
time, and the estimate assumed that the cost per training isolate would fall
for smaller tasks, as it does for the published family. It does not: the median
LightGBM task cost 3,270 seconds against a largest of 7,496. The wall time
asked for was wide enough that nothing was lost, and the three runs together
cost about 800 service units, which is what had been set aside.

The LightGBM job's own log was not written back, so its wall time is taken from
the time its run record was written rather than read from the scheduler. The
run itself finished cleanly: the record is only written when the stage ends,
and it reports 532 successes.

## 16.8 Three faults of mine, caught before any result was used

The report stage looked for the prediction tables in a directory that the
fitting stage does not write to, and failed on the first family. The fitting
stages of this study write one table per task under `fits/tasks`; the report had
been written against `fits/predictions`.

The reproduction gate then stopped the stage on the first drug, with a
recomputed gap of 0.0094 against a published -0.0651. The published table holds
several rows for each drug and holdout: one per comparator, one per fold and
one pooled, and one per cohort. The report was keeping whichever row came last,
which is the fold five row of the clustered comparator. The quantity the paper
reports is the pooled gap against the random comparator on the same test
isolates, and against that row the recomputed value agrees exactly. This is the
gate doing its job on the person who wrote it.

The Wilcoxon p value was written through the same six-decimal rounding as the
AUROC columns, so a p of 3.6e-13 appeared in the table as zero. It is now
written to three significant figures.

A fourth thing was missing rather than wrong. The decision record promised a
paired interval for each family's gap and the report produced no paired
quantity at all. A contrast table was added: for each added family, the paired
difference in gap over the drug and holdout pairs both families fitted, with a
percentile bootstrap over those pairs and a Wilcoxon signed-rank test. The
interval answers whether a difference holds across drugs. It is not the
per-pair interval the published table already carries, and the decision record
now says so.

## 16.9 The reproduction gate

The refitted published family reproduced all 84 published pairs on the pooled
holdout AUROC and on the gap to six decimals, and returned both published
correlations, 0.656653 and -0.181352, from packages installed separately for
this stage. Only then were the other two families read.

## 16.10 What the three families show

The objection behind the comment was that a family which aggregates weak
signals across the genome would learn the clonal background and lose more when
the lineage changes. That is not what happened.

| family | holdout AUROC, median | comparator AUROC, median | gap, median |
|---|---|---|---|
| published L1 | 0.9571 | 0.9746 | 0.0128 |
| L2 | 0.9124 | 0.9641 | 0.0411 |
| LightGBM | 0.9615 | 0.9744 | 0.0114 |

LightGBM has the narrowest gap of the three and the highest holdout AUROC, so
its narrow gap is not bought with a weak comparator. Over the 84 pairs its gap
differs from the published family's by a median of -0.0012, with a bootstrap
interval of [-0.003486, 0.000570], 36 pairs wider and 47 narrower, and a signed
rank p of 0.56. There is no systematic difference.

The L2 family is the one that loses. Its gap is wider by a median of 0.0263,
interval [0.017141, 0.032546], in 74 of the 84 pairs, p = 3.61e-13, and it is
wider under every one of the five holdout designs separately. It is also worse
in absolute terms, by about 0.045 AUROC on the holdout.

Gap by holdout design, median over drugs:

| design | pairs | L1 | L2 | LightGBM |
|---|---|---|---|---|
| lineage | 24 | 0.0048 | 0.0228 | 0.0042 |
| geography | 15 | 0.0106 | 0.0518 | 0.0084 |
| temporal | 13 | 0.0175 | 0.0460 | 0.0287 |
| project | 16 | 0.0192 | 0.0449 | 0.0142 |
| country | 16 | 0.0253 | 0.0638 | 0.0211 |

The lineage result, the one the comment was aimed at, holds in the tree
ensemble and is if anything smaller there. The mechanism novelty correlation
holds in all three families, 0.657, 0.607 and 0.578, and the lineage shift
correlation stays negative in all three, -0.181, -0.218 and -0.238.

## 16.11 Two drugs worth naming

The largest lineage gap in the study belongs to piperacillin-tazobactam,
0.1124, and under LightGBM it is 0.0109. Together with the earlier stages,
which showed that it is not a training size effect, that its weights track
neither the determinants nor the sequence type, and that it falls to 0.063 when
the inverted-label project is removed, the gap looks like a property of the
sparse linear model rather than of the data. It should be described that way
rather than left unexplained.

Nalidixic acid behaves differently. Its lineage gap falls from 0.1039 to
0.0638, a real reduction but far from disappearing, which is consistent with
the study's reading that the quinolone losses come from the features and not
from the model family: no family can use a mutation the sketch never samples.

The cephalosporins run the other way. Under the country holdout LightGBM is
clearly worse than the published family for cefepime, 0.3003 against 0.1869,
and for ceftazidime, 0.1496 against 0.0705. The more flexible family loses more
when the country changes for exactly the drugs whose calls depend on which
allele is present.

## 16.12 How sparse the families are

The comment asked what fraction of the fitted weight sits on known resistance
determinants rather than on the chromosomal background, which stage 12 answers
for the published family. The three families make the contrast concrete: the
published family keeps a median of 214.5 non-zero coefficients per task, the L2
family 218,715, which is nearly every column it is given.

## 16.13 Two limits of the grids

In 230 of the 532 tasks LightGBM selected the largest value of its grid, 127
leaves. The L2 family went to an edge in 461 of 532 tasks, but to both edges:
the weakest of its three penalties, C = 0.3, in 230 tasks and the strongest,
C = 0.03, in 231. So a wider grid might find better models of either family,
and for L2 it would have to be wider in both directions. For LightGBM that cannot change the conclusion, since it already
matches the published family. For L2 it could: part of its wider gap may be the
grid rather than the penalty, and the response letter should say so.

## 16.14 The L2 family is not reproducible across machines

Three tasks per family were refitted on the workstation and compared with the
facility's copies. The published family and LightGBM are byte-identical on
every table. The L2 family is not: probabilities differ by up to 1.3e-3, the
pooled AUROC by up to 2.6e-5, and one predicted label out of 2,359 changes in
one task. The inner cross-validation scores differ in two of the three tasks as
well, although the same penalty was selected in all three.

The likely reason is the solver. Both linear families use liblinear, but its L1
path is coordinate descent on the data as given, while its L2 path is a
trust-region Newton method whose matrix-vector products depend on the numerical
library and on the processor. That is a known property of such solvers and not
a fault in this stage.

What it means for the paper is narrow but worth stating. The fourth decimal of
an L2 AUROC is stable across machines and the sixth is not, and nothing in the
comparison turns on a difference of 1e-5. To keep the published tables internally
consistent, the facility's copies of the nine refitted tasks were put back
before the tables were written, so every fit in them comes from one run.
