# 06 Error decomposition

## 6.1 and 6.2 Catalogue and frozen design

The design, the drug groups (7 high-loss, 4 intermediate, 13 stable) and the
mechanism catalogue were committed before any capture status was computed.
The catalogue has 43,890 rows (5,428 genes, 63 point mutations).

Replay check: the catalogue regenerated with the code of this repository is
identical byte for byte, with the SHA-256 recorded in the run record
(`c41ae6fd...da03eb34`).

## 6.3 Calls

10,521 call sets read, all success: 99,319 AMR calls and 36,524 known-mutation
rows. The genome-hash check in this step at first compared a provenance field
that does not exist, so it never ran; it was fixed before any capture result
was read (decision 0008, corrections after freezing), and all 10,521 call sets
pass the corrected check.

## 6.4 Representation audit

Gene calls were captured by the sampled k-mers almost always (79,882 of
80,486 captured, 516 not represented, 88 partially). Point mutations were
not: gyrA S83L was spanned by a kept k-mer in 0 of 2,298 calls. This is the
representation problem behind the quinolone failures.

## 6.5 Error context

1,030,746 predictions over 1,069 tasks; 980,240 correct and 50,506 errors.
The first context build read the NA determinant status that the benchmark
writes for the 2,826 mapping-uncertain endpoints as "genotype unavailable",
putting 805 false negatives in the wrong category. The status now comes from
the baseline for endpoints that have calls, and context was rebuilt; the rule
in decision 0008 did not change.

## 6.5 Mechanism novelty

A test endpoint's mechanism counts as seen when all its established
determinants are carried by at least 5 training endpoints. The share of
resistant determinant-positive test endpoints with an unseen mechanism was
2.1% under random splitting, 2.7% lineage, 3.1% project, 7.0% geography, 8.2%
temporal and 8.8% country. An unseen lineage, country or project costs one to
four points of sensitivity when the mechanism is seen; an unseen mechanism
costs 14 to 40 points whether or not the population is new. Across the 84
drug and holdout pairs the AUROC drop correlated with the unseen-mechanism
fraction (Spearman ρ 0.66) more than with mechanism composition shift (0.36),
mutation-associated fraction (0.36), prevalence shift (0.33) or lineage shift
(-0.18).

## 6.6 Mutation-aware refit

Sensitivity analysis only; the benchmark results stay primary. 62 indicator
columns, one per catalogue point mutation with a resistance or component
rule, set from the AMRFinderPlus calls. Ten drugs qualified (at least 20
carriers and under 90% captured): amoxicillin-clavulanic acid, ampicillin,
cefazolin, cefoxitin, ceftazidime, ceftriaxone, ciprofloxacin, levofloxacin,
nalidixic acid and trimethoprim-sulfamethoxazole. Their 262 tasks were refitted
on the exact frozen splits with the same model and grid, and again with the
indicator rows shuffled across isolates as a permuted control (seed
20261029). All 524 refits succeeded. Adding the known mutations raised
nalidixic acid holdout AUROC from 0.69 to 0.78 up to 0.91 to 0.97; the
permuted control gave nothing.

## 6.7 Report

The first report run stopped with a KeyError because one function did not
return the endpoint counts listed in its output fields; they were added and
the report rerun, with no metric changed. Two small code fixes found by the
tests (no Spearman coefficient for a constant input, NA instead of an empty
detail field) led to a rerun of audit from its checkpoint and of report; every
committed table was identical apart from the detail column, gzip timestamps
and `generated_at`.

Conclusion: the larger drops follow the resistance mechanism, not the
lineage, and for the quinolones the k-mer sampling cannot see the mutations.
Next step: test whether denser k-mers alone fix this (stage 07).

## 6.7 Replay check

The comparison script run on the original outputs finds the 27 committed
result files the same as those under `datasets/`. Four of them (three
gzip tables and the summary JSON) differ from the `SHA256SUMS` entries only in
the gzip header time and `generated_at`, which is why the script compares
content rather than SHA-256.
