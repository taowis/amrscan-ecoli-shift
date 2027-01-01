# 07 Representation sensitivity

The question: how much of the stage 06 loss was the k-mer sampling rather
than the biology? R0 is the stage 05 representation (scaled 200), R1 the
same k-mers four times denser (scaled 50), R2 the stage 06 mutation
indicators on R0, R3 the indicators on R1, and R2_permuted and R3_permuted
the shuffled controls. Design and hypotheses were frozen in decision 0011
before any denser sketch was made.

## 7.1 and 7.2 Inputs and denser sketches

1,069 tasks matched the frozen manifest. All 10,521 genomes were sketched at
scaled 20 and verified; downsampling to scaled 200 reproduced the stage 05
sketch hash for hash for every genome.

## 7.3 Capture pilot

The scaled 200 feature space read back equals stage 05 and there were 0
capture mismatches. The feature spaces were read from the matrices the fit
pilot had built instead of a one-pass bucket scan, which needs one random
read per sketch and bucket and was impractical on the workstation's external
disk; tests show both routes give the same spaces. When an isolate carries
several copies of one determinant, capture takes the best status of the
copies, as stage 06 does; the stage 06 audit table had taken the last copy,
which changes one endpoint (trimethoprim-sulfamethoxazole, dfrA12, an isolate
with 22 copies: 210 against 211 of 211 captured).

## 7.4 Fit pilot

The first submission of the four fit-pilot jobs measured the fits and then
failed writing their JSON because `pilot/` did not exist on the Gadi copy;
79.5 SU were spent and the numbers lost. The directory is now created and the
record also printed to the job log; the jobs were resubmitted and reused the
matrices from the first submission. Memory used: 11.6, 21.8, 41.4 and 104.2
GB at scaled 200, 100, 50 and 20.

## 7.5 Selection

The frozen rule selected scaled 50 for R1. The budget was set at 1,300 SU
after the resource pilot, then raised to 1,600 SU before any R1 fit after a
schedule simulation (tasks packed by estimated memory, a quarter of each job's
memory kept free) projected about 1,490 SU. The rule gives scaled 50 for any
budget from 1,239 to 11,197 SU, so the selection did not change.

## 7.6 to 7.9 Gadi runs

R1 matrix, R1 refits (532 common and 537 maximal tasks), R3 and R3_permuted
(262 each) and the R0 platform check (532 tasks) all exited 0, on normalbw
nodes with 256 GB and tasks packed by estimated memory; tests show the packed
runner gives byte-identical predictions. 1,154.7 SU for these jobs, 1,296.2
including both fit pilot submissions. Task memory figures in the R1 and R3
checkpoints are upper bounds: the child process's `ru_maxrss` on Linux starts
from the parent's resident size at fork.

## 7.10 Results

Platform check: the 532 R0 tasks refitted on Gadi gave identical predictions
to the workstation run (largest absolute probability difference 0.0), so any
difference between representations is not a platform effect.

Capture at scaled 50: gyrA S83L went from 0 to 2,295 of 2,298 calls, gyrA
D87N from 0 to 1,610 of 1,627, parC S80I from 0 to 865 of 1,685. Carrier
endpoints captured: nalidixic acid 1.1% to 85.0%, ciprofloxacin 0.3% to
76.0%, levofloxacin 0.2% to 74.8%. Acquired-gene capture was already complete
or nearly so and stayed that way.

- Nalidixic acid: denser k-mers alone removed 55 to 97% of every holdout gap,
  about as much as the explicit indicators (R1 rescue 0.093 to 0.115, R2
  0.057 to 0.123). Holdout sensitivity rose from 0.29 to 0.47 under R0 to 0.73
  to 0.85 under R1. The random-split AUROC rose too (0.880 to 0.972).
- Ciprofloxacin: R1 removed 21 to 42% of the country, project, geography and
  temporal gaps, against 44 to 71% for the explicit indicators.
- The permuted control R2_permuted rescued nothing for either drug; R3_permuted
  rescued as much as R1, as expected if the rescue comes from the k-mers.
- Levofloxacin is a counter-example: capture rose to 74.8% but nothing
  changed (gaps -0.033 to 0.007 under R0, 0.002 to 0.017 under R1). Poor
  mutation representation was not enough on its own to cause a loss.
- Stable drugs (chloramphenicol, tetracycline, gentamicin) stayed stable:
  every R1 rescue within 0.005.
- Cefazolin, against hypothesis 5: R1 rescued part of the country drop (gap
  0.260 to 0.154, rescue 0.106), R3 and R3_permuted the same, R2 none, so it
  comes from the denser k-mers, not the catalogue mutations. What the denser
  k-mers see is not known from this analysis (gene capture was already
  complete; finer allele or promoter resolution is a candidate) and is listed
  for review. The remaining country gap of 0.154 is the largest of any drug
  and holdout.
- Cefepime and ceftazidime stay largely unresolved; the determinant baseline
  still beats the model on ceftazidime geography and on cefepime country,
  project and geography.
- Across all 132 common-cohort drug and strategy pairs, R1 raised AUROC with
  an interval above zero in 50 and lowered it in 4 (largest fall 0.007).

Mechanism novelty stays the stronger correlate of the drop (ρ 0.48, against
-0.14 for lineage shift). Conclusion: the stage 06 finding stands with a
change of weight; more of the original loss than stage 06 could show was a
matter of representation, including part of the cefazolin country drop. For
the quinolones, explicit mutation features did at least as well as denser
sampling, which needed about four times the compute.

The direct comparisons between representations (R2 and R3 against R1, R3
against R3_permuted and R2) were added after the report had been read; they
use the same paired bootstrap and change no other table.

## 7.10 Replay check

The comparison script run on the original outputs finds the 56 committed
result files the same as those under `datasets/`. The PBS job logs are
excluded, because their committed copies have the project code replaced.
