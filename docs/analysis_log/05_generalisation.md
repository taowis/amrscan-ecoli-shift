# 05 Generalisation benchmark

## 5.1 to 5.3 Sketches, matrix and frozen splits

All 10,521 genomes matched their recorded SHA-256, with no duplicates. 8,194
isolates and 109,865 endpoints entered; the common cohorts hold 107,205
(excluded once per endpoint: 1,631 without a country, 734 without a lineage
component, 295 without a year). The feature matrix kept 419,872 of 921,736
observed k-mer features (271,797 patterns). 1,069 tasks were frozen; 72
strategy and drug pairs were not feasible: the 64 secondary-drug group
holdouts, no temporal task for cefazolin, streptomycin and sulfisoxazole, and
no USA country or USA-to-other task for levofloxacin (19 R, 79 S). Three
random, three random_cluster and four lineage folds have fewer than 10 R or
10 S and are marked.

## 5.4 Fits

The 28 amoxicillin-clavulanic acid common-cohort tasks were run first as a
pilot after freezing and reviewed for leakage and split behaviour; their
checkpoints were reused. The run process later stopped without an error with
600 of 1,069 tasks checkpointed (no reboot, no traceback, cause not found).
It was restarted with the same command, code and config; every split was
rebuilt and checked against the frozen manifest, the 600 checkpoints were
reused and the remaining 469 run. An alignment job from another project
shared the machine for part of the run; this affects task timings only. All
1,069 tasks succeeded. C was 0.03 in 168 tasks, 0.1 in 444 and 0.3 in 457;
models kept a median of 224 non-zero coefficients (5 to 1,121).

## 5.5 Results

The random split was only mildly optimistic for most drugs. Median ΔAUROC
(random minus holdout on the same test isolates): lineage 0.005, country
0.025, project 0.019, geography 0.011, temporal 0.018. Against
random_cluster the drops are almost the same, so dividing SNP clusters
between training and test added little, except for the drugs with few R
(ertapenem 0.055, amikacin 0.045, kanamycin 0.027).

The larger drops were confined to a few drugs: nalidixic acid under every
holdout (0.104 to 0.177), cefazolin under country (0.260) and project
(0.080), cefepime (up to 0.187) and ceftazidime (up to 0.222) under the group
and temporal holdouts, and ciprofloxacin (up to 0.079). Chloramphenicol,
tetracycline and gentamicin showed almost no drop. The one interval below
zero was meropenem under lineage (57 R).

Leakage audit: in the random split 90.9% of test isolates had their ST and
67.0% of clustered test isolates their SNP cluster in training;
random_cluster brought the cluster share to 0 and the lineage holdout both to
0. The group holdouts still had 3 to 9% of clustered test isolates sharing a
cluster with training and the temporal holdout 22%; these were left as they
are (decision 0007).

Fold-level results vary much more than the pooled drops: the lowest held-out
AUROCs were nalidixic acid in Canada (0.64) and in PRJNA966974 (0.65),
cefazolin in the USA (0.66) and in PRJNA278886 (0.68), and cefoxitin in
Zambia (0.67, 15 R). Country, project, source and year move together in this
cohort, so these are differences between test populations, not effects of
country. Being in an unseen ST did not by itself mark an isolate as hard to
predict (median difference in balanced accuracy 0.014 or less under the
holdouts).

The curated determinant calls tied or beat the model under every holdout.
Median balanced accuracy, determinant against model: random 0.953 and 0.948
(model better for 6 drugs, determinant for 5); lineage 0.953 and 0.941 (3
and 12); country 0.957 and 0.911 (0 and 13); project 0.957 and 0.933 (1 and
12); geography 0.967 and 0.930 (2 and 9); temporal 0.914 and 0.848 (0 and 8).

The model called R for 309 of 928 resistant endpoints without a mapped
determinant under the random split, but under the group holdouts most such
calls were for isolates whose ST was in training. This is not evidence of a
new mechanism.

Conclusion and next step: lineage leakage explains little; the drug-specific
drops needed explaining, which is the error decomposition (stage 06).

## 5.5 Replay check

The comparison script run on the original outputs finds the 25 committed
result files the same as those under `datasets/`.
