# 04 Calls and determinant baseline

## 4.1 Calls

All 10,521 isolates had a genome (10,500 QC pass, 21 warning) and a
successful, provenance-checked AMRFinderPlus call; no call failed,
mismatched its provenance or failed harmonisation. The run was interrupted
and resumed; 22 incomplete outputs were quarantined and called again, and no
validated call was overwritten. The control isolate reproduced its earlier
raw report byte for byte (3.3).

## 4.2 First baseline, labels as submitted

Built with mapping v1 against the cohort labels unchanged. Reviewing its
carbapenem and amikacin endpoints that were resistant without a mapped
determinant (R_DET_NEG) showed that most came from one submitting project,
PRJNA1322038: 118 of 160 ertapenem, 120 of 125 imipenem and 119 of 129
meropenem R_DET_NEG endpoints, and 97 of 109 amikacin ones.

## 4.3 Label check

PRJNA1322038 has 137 isolates, mostly from Pakistan, Zambia and Thailand, 107
collected in 2022, all tested on Vitek. Its labels run opposite to its own
MICs: ampicillin MIC >32 mg/L is labelled S in 118 records and MIC <2 mg/L R
in 16; meropenem MIC <0.25 mg/L is labelled R in 120. Comparing median MICs
of R and S records per project and antimicrobial (at least 3 of each), R sits
below S for 26 of 26 antimicrobials in this project and for none in the other
21 projects that report MICs. The I labels lie between the two groups, which
fits a swap of R and S rather than general scrambling. Projects that report
only disk zones or categories cannot be checked this way. The check uses
MICs and labels only, not the genotype calls.

## 4.4 Correction

Decision 0004: swap R and S for every binary endpoint of PRJNA1322038, as one
rule (`PC0001`) in a versioned table whose hash is pinned in the baseline
config. The cohort files are not changed; each endpoint keeps its submitted
label next to the one used. The correction was found while reviewing
discordant endpoints, but the rule depends only on the MICs, and it was fixed
before any model was fitted.

## 4.5 Corrected baseline

3,281 endpoints corrected (2,041 metric-eligible); no denominator changes.
After the correction the project supplies 2 ertapenem, 1 meropenem and no
imipenem or amikacin R_DET_NEG endpoints. Sensitivity before and after for
the most affected drugs: ertapenem 0.158 to 0.506, imipenem 0.214 to 0.886,
meropenem 0.306 to 0.857, amikacin 0.423 to 0.797, piperacillin-tazobactam
0.443 to 0.731, gentamicin 0.869 to 0.921.

Counts of the corrected baseline: 162,629 endpoints, 121,689 binary R/S,
113,143 for study drugs, 110,317 metric-eligible; R_DET_POS 21,962,
R_DET_NEG 1,013, S_DET_POS 3,344, S_DET_NEG 83,998; 2,826 mapping-uncertain
endpoints excluded. Sensitivity and specificity are high for most primary
drugs (for example tetracycline 0.982 and 0.989, ceftriaxone 0.981 and
0.977). The weak points are specificity for cefazolin (0.732), cefepime
(0.832), ceftazidime (0.844) and levofloxacin (0.847), and sensitivity for
nalidixic acid (0.867) and cefoxitin (0.883); among secondary drugs, ertapenem
sensitivity is 0.506 and amikacin PPV 0.164.

Where errors concentrate: `aac(6')-Ib-cr5` makes 97% of the 240 amikacin
S_DET_POS; `blaTEM-1` 91% of the 438 cefazolin S_DET_POS, almost all from
one USA project (PRJNA809394), from a rule inferred from cephalothin;
CTX-M-27 and CTX-M-15 most cefepime and ceftazidime S_DET_POS. In ST131,
ciprofloxacin specificity is 0.34 and 70 of its 86 S_DET_POS carry
`gyrA_S83L;parE_I529L`. Many error groups sit mostly in one country and
project (ampicillin R_DET_NEG: USA 90%, PRJNA292663 69%). Project, country
and period overlap heavily in this cohort, so these groups cannot be
attributed to any one of them.

The mapping audit flags 22 rules with at least 20 carriers and an R fraction
below 0.5 (31 before the correction; the `blaNDM-5` flags came from
PRJNA1322038). No rule was changed because of the audit.

## 4.5 Replay check

`genotype_baseline_20261024` was rebuilt with the code of this repository
from the original calls. All 14 files listed in `SHA256SUMS` are the same; in
the manifest only `code_commit` and `builder_sha256` differ.
`genotype_baseline_20261018` cannot be rebuilt exactly with the current
builder (1.1.0 adds two endpoint columns and reads the correction table); it
is kept as the record of the uncorrected labels and no later stage reads it.

## 4.6 Label check after the correction

No antimicrobial of PRJNA1322038 is inverted. 3 of its 3,281 R/S MIC
observations remain on the wrong side of the other group's median, one each
for amoxicillin-clavulanic acid, cefoxitin and ticarcillin-clavulanic acid.

## 4.7 Mapping v2

On the corrected baseline, mapping v2 changes gentamicin from 1,129 TP and
97 FN to 1,151 and 75 (sensitivity 0.921 to 0.939) and gives kanamycin one
more FP; no other drug changes. v2 stays exploratory.

## 4.8 Gadi alternative

The Gadi scripts and the input bundle `gadi_inputs_20261017.tar` were
prepared as a second route for the calls, on one Gadi node. The reported
calls are the workstation calls of 4.1 and no Gadi call set is kept with the study
outputs. The scripts stay as a documented route for a rerun.
