# Stage 17. Harmonised breakpoints

The beta-lactam and fluoroquinolone gaps may be confounded by the submitted R
and S calls having been made against different breakpoints. The test is to
re-evaluate the gaps on the MIC-annotated isolates under one standard. This
stage does that. Design: decision 0020.

## 17.1 What the chosen standard turned out to be

The standard chosen was the one FDA recognises. Reading the FDA pages showed
that FDA publishes no table of numbers: it recognises CLSI M100 in full and
lists, per drug, only its exceptions and additions. The numbers therefore come
from CLSI M100-Ed36 Table 2A-1, read through the free read-only portal, with
the FDA departures applied on top.

Reading the per-drug FDA pages of all 24 benchmark drugs gave four facts.

- For 23 of the 24 the FDA pages change nothing for Enterobacterales.
- Cefoxitin is the exception. FDA sets its own Enterobacterales criteria of 4,
  8 and 16 mg/L, two-fold tighter than the CLSI 8, 16 and 32.
- Cefazolin has two CLSI breakpoints, a systemic one at 2 and 8 and one for
  uncomplicated urinary tract infection at 16 and 32, eight-fold apart. FDA
  does not recognise the urinary one, so only the systemic criteria are used.
- Streptomycin has no Enterobacterales MIC criteria in M100, only disk
  diffusion, and ceftiofur is a veterinary agent that is not in the human
  table. Neither can be re-adjudicated.

Nalidixic acid and sulfisoxazole are not in the FDA list at all, and their CLSI
criteria are urine-only. They are re-adjudicated under those criteria and the
limitation is stated rather than hidden by dropping two primary drugs.

The submitted labels are heterogeneous, but less so than the concern
implies: of the 162,701 AST observations, 139,423 (85.7%)
declare CLSI, 17,572 (10.8%) EUCAST, 2,751 NARMS, 415 SFM and 2,540 none.
160,442 (98.6%) carry a MIC in mg/L, of which 56,561 are exact and the rest
censored.

## 17.2 How a censored value is read, and why the first rule was replaced

The first rule written was the literal one: a value reported as above x gives
the interval from x upwards with no bound, and is adjudicated only when that
whole interval lies inside one category. It was replaced before any fit, on
evidence from the adjudication itself.

Dilution panels step by two, and the breakpoints sit on the same series, so a
value reported as above x can only force a resistant call where x is exactly
one dilution below the resistant breakpoint. In that case the reading is not an
assumption about the plate so much as arithmetic: a value greater than one
dilution below R is at least R.

Counting both readings over the whole panel settled it. They disagree on no
endpoint anywhere: every difference is an endpoint the literal reading leaves
unresolved and the series reading calls resistant, 3,402 of them. The cost
falls on whole drugs. The literal reading resolves 2,612 of sulfisoxazole's
4,069 endpoints and none of them resistant, because every resistant sulfonamide
result in this cohort is reported as above 256 while the resistant breakpoint
is 512, the next dilution; sulfisoxazole then leaves the study altogether for
want of resistant endpoints. It also leaves ampicillin at 86.8% resolved
instead of 98.5%, tetracycline at 92.1% instead of 99.1% and
trimethoprim-sulfamethoxazole at 92.9% instead of 98.9%.

It changes nothing for the drugs at issue. Ciprofloxacin,
levofloxacin, the cephalosporins and the carbapenems resolve identically under
both readings, because what limits them is values reported at or below a
concentration inside the intermediate band, which no reading of the series can
settle. The literal category of every endpoint is kept in the label table and
counted in the concordance table, so the sensitivity stays on record.

## 17.3 A correction to the reconnaissance

The reconnaissance that decided this stage was worth running compared the
re-adjudicated calls against the labels in the AST census table. Those are the
labels as submitted, before correction PC0001. The stage compares against the
study's own labels, which carry the correction. The difference is not small:
the reconnaissance reported 137 disagreements for ampicillin, 141 for
ceftriaxone, 139 for gentamicin, 137 for trimethoprim-sulfamethoxazole and 113
for amoxicillin-clavulanic acid, and the true figures against the study labels
are 0, 4, 2, 1 and 1. Every one of those apparent disagreements was an endpoint
of the inverted-label project, counted twice over: once by the correction and
once by the re-adjudication agreeing with it.

## 17.4 How much of the panel can be answered

Of the 109,865 endpoints of the 24 study drugs, 97,343 resolve to a single
category, 5,773 do not, 5,458 belong to the two drugs without criteria, 1,286
carry no MIC in mg/L and 5 have observations that contradict each other.

Thirteen of the 15 adjudicable primary drugs resolve above 94%: sulfisoxazole
99.9%, ceftriaxone 99.7%, cefoxitin 99.2%, tetracycline 99.1%, chloramphenicol
99.0%, trimethoprim-sulfamethoxazole 98.9%, cefepime 98.7%, ceftazidime 98.6%,
ampicillin 98.5%, amoxicillin-clavulanic acid 98.0%, gentamicin 97.8%,
nalidixic acid 96.8% and cefazolin 94.4%.

Two cannot be answered properly. Ciprofloxacin resolves 75.8% and levofloxacin
37.3%, both limited the same way: 55% of the levofloxacin values are reported
as at or below 1 mg/L, and the susceptible breakpoint is 0.5 with the
intermediate band at 1, so that interval straddles the boundary under any
standard. Streptomycin resolves none, having no MIC criteria at all.

## 17.5 Agreement with the submitted labels

Against the study's own labels, agreement is close to complete for most of the
panel. Only two primary drugs disagree on more than 60 endpoints: ceftazidime
on 208 of 3,340 resolved and ciprofloxacin on 229 of 5,845. Cefepime disagrees
on 57. Every other primary drug disagrees on 13 or fewer: nalidixic acid 13,
levofloxacin 9, cefoxitin 4, ceftriaxone 4, cefazolin 3, gentamicin 2, and 0 or
1 for ampicillin, amoxicillin-clavulanic acid, chloramphenicol, sulfisoxazole,
tetracycline and trimethoprim-sulfamethoxazole.

Ceftazidime is also the primary drug with the lowest declared CLSI share, 81%,
against 97.7% for ceftriaxone and 100% for cefazolin, so the drug with the most
label drift is also the one whose submitters least often said they were using
the standard this stage adjudicates with.

Cefoxitin is the opposite case. It disagrees on only 4 endpoints but moves 652
of 5,192 to the intermediate category. That is not drift among submitters: it
is the FDA criteria being two-fold tighter than the CLSI ones that most
submitters used.

## 17.6 The labels the MICs give the inverted-label project

Correction PC0001 swapped R and S for every binary endpoint of PRJNA1322038,
on MIC evidence set out in decision 0004. Re-adjudicating from the MIC values
under a fixed standard is an independent test of that correction, because the
MIC values themselves were never touched. Of the project's 1,765 resolved
endpoints, 1,763 take the corrected label and 2 take the original one. The
correction stands on its own evidence and now also on this one.

## 17.7 What leaves the study, and why cefazolin falls to secondary

Streptomycin and ceftiofur leave both arms, having no criteria. Cefazolin and
levofloxacin fall from primary to secondary; tobramycin rises from secondary to
primary in the intermediate-as-resistant arm only.

Cefazolin is worth following, because it is the drug with the largest country
holdout gap in the manuscript and the first one at issue. It falls
because only one submitting project is left holding both phenotypes, against
the three the tier rule of decision 0001 requires. Of its 75 unresolved
endpoints, every one is a susceptible call reported as below 8 (58), at or
below 4 (14) or at or below 8 (3). Under the systemic criteria FDA recognises,
with the susceptible breakpoint at 2, none of those can be called susceptible.
Under the urinary criteria, with the susceptible breakpoint at 16, all of them
could. Those 75 endpoints are concentrated in the projects that carried both
phenotypes: one project loses all 61 of its susceptible cefazolin endpoints and
another all 5, which is what takes the count of projects with both down to one.

So the heterogeneity at issue is real and it is present in
exactly the drug named, but it is not of the kind supposed. The submitted
cefazolin calls do not disagree with the standard about which isolates are
resistant: they disagree about which concentration counts as susceptible, and
the two candidate answers are eight-fold apart in the same standard.

## 17.8 Cost

Each arm fits against the published matrix at the published density. The
estimate written in decision 0020 before the stage ran was 50 to 60 core-hours
for the two arms together, scaled from the published L1 family of stage 16,
which fitted 532 tasks in about 20 core-hours. The two arms here carry 967
tasks between them.

## 17.9 The fits

Both arms fitted every task and none failed: 477 tasks for the harmonised arm
and 490 for the intermediate-as-resistant one. Each arm took about three
quarters of an hour of walltime on 28 cores, 42 core-hours and 48 service units
for the two together, against the 50 to 60 core-hours estimated in decision
0020. Peak memory was 130 and 140 GiB of the 256 GiB requested. The estimate
was close this time, unlike the stage 16 gradient-boosting estimate, because
both arms fit the same family on the same matrix as the stage 16 L1 family and
only the number of tasks differs.

## 17.10 Why the first report could not be read, and what was added

The first report set each arm's gap beside the published one and gave the
difference. That difference cannot be attributed. An arm's gap is measured on
the endpoints its own labels resolve, which is not the set the published gap
was measured on: ceftazidime under the temporal holdout keeps 673 of 783
endpoints but only 307 of 552 resistant ones, and under the geography holdout
578 of 733 with 240 of 596 resistant. A gap computed on a different test set
with different labels and a refitted model has moved for three reasons at once,
and the question is which of them.

The report now scores the published model itself twice more, on the arm's
endpoints and folds: once with the submitted labels back in place, and once
with the arm's labels. That splits the move into what re-adjudication dropped,
what it renamed and what the refit did, and the three sum to the whole. The
comparator AUROC is kept for each, because a gap can close either by the
holdout improving or by the comparator failing, and the two mean opposite
things. This was decided after the first report rather than before it, which is
recorded in decision 0020.

## 17.11 Re-deriving the labels leaves the study's findings in place

Over the 73 pairs the harmonised arm shares with the published run, the median
gap moved by -0.0007, and over the 77 pairs of the intermediate-as-resistant
arm by -0.0002. Both correlations survive: the gap still tracks the share of
resistant test isolates whose determinant was rare or absent in training (0.60
and 0.62 against the published 0.66) and still does not track the shift in
lineage composition (-0.15 and -0.11 against -0.18). Re-deriving every label
under one standard does not change what the study concludes.

Those figures put an arm's correlation over its own pairs beside the published
one over all 84, which is not like for like. The table also carries the
published correlation restricted to the shared pairs, and that is the
comparison the manuscript uses: on the 73 shared pairs the published value is
0.618 against 0.602 for the harmonised arm and 0.670 for the other, and -0.204
against -0.150 and -0.173. The conclusion is the same either way, and the
restricted comparison is the honest one.

Dropping the endpoints that cannot be adjudicated costs almost nothing: the
scope effect has a median of -0.00001 and reaches 0.046 at its largest over all
72 pairs. The gaps that do move, move because endpoints are called differently,
not because they are missing.

## 17.12 Three drugs, and only three

Ten of the 72 pairs have a label effect of 0.02 AUROC or more, and every one of
them belongs to cefepime (4 pairs), ceftazidime (3) or ciprofloxacin (3). The
other 62 pairs are untouched by the choice of standard. These three are the
drugs with the lowest declared CLSI share and the highest disagreement counts,
so the heterogeneity at issue is real, is measurable, and is
confined.

**Cefepime is largely a labelling artefact.** With the model held fixed, its
holdout AUROC rises from 0.779 to 0.874 under the country holdout, from 0.751
to 0.852 under temporal and from 0.842 to 0.925 under geography, while the
comparator barely moves (0.966 to 0.961 under country). The gaps fall from
0.187 to 0.087, from 0.185 to 0.068 and from 0.112 to -0.009, and refitting
then changes them by less than 0.01 for country, temporal and project. The
manuscript's statement that cefepime "remained largely unresolved" no longer
holds: most of its gap was the submitted labels disagreeing with the standard,
not the model failing.

**Ceftazidime is not resolved, and the number that looks like a resolution is
the comparator failing.** Under the geography holdout, relabelling takes the
gap from 0.166 to -0.135, but the holdout AUROC hardly moves (0.804 to 0.785):
what collapses is the comparator, from 0.970 to 0.650. The published model
cannot score its own random folds under harmonised labels, which is what a
model trained on labels that disagree with the standard for 208 of 3,341
endpoints would be expected to do. Refitting restores the comparator (0.962)
and the gap returns to 0.174. Under the temporal holdout the same pattern ends
better: the comparator returns to 0.889, the holdout AUROC rises from 0.678 to
0.764 and the gap falls from 0.222 to 0.125. So harmonisation helps ceftazidime
under one holdout and not under another, and the drug stays on the list of
losses the study cannot explain.

The training sets rule out the obvious alternative. Ceftazidime keeps 2,507 of
2,512 training isolates under the geography holdout and 2,412 of 2,462 under
temporal, so the refit effect is not a training-size effect. What changed is
the test set: 596 resistant endpoints under geography become 240.

**Ciprofloxacin moves about half of a small gap.** The country gap falls from
0.067 to -0.031 on relabelling and returns to 0.022 after refitting, geography
from 0.079 to 0.013 to 0.028. The drug resolves only 75.8% of its endpoints, so
these are the least secure numbers of the three.

**The quinolone and piperacillin-tazobactam gaps are not a labelling effect.**
Nalidixic acid's label effects are between +0.007 and +0.012 across all five
holdouts, every one of them in the direction of a larger gap, and
piperacillin-tazobactam's lineage gap has a label effect of 0.000. Their gaps
survive harmonisation intact, which is what the representation account of the
quinolones predicts and the breakpoint account does not.

## 17.13 The same conclusions with the intermediate endpoints kept

Counting the intermediate endpoints as resistant rather than dropping them
reproduces every statement above. The median gap moves by -0.0002, the
correlations are 0.62 and -0.11, and the 13 pairs with a label effect of 0.02
or more are the same three drugs plus one pair each of cefoxitin, ertapenem and
meropenem. Cefepime's gaps fall by relabelling (country 0.187 to 0.097,
temporal 0.185 to 0.068) and ceftazidime's fall and then return on refitting
(geography 0.166 to -0.114 to 0.166). The findings therefore do not depend on
what is done with the middle category.

Cefoxitin is worth one line, since it is the drug where FDA and CLSI differ and
652 of its endpoints become intermediate. Its label effects are at most 0.021
in either arm. The two-fold difference between the standards moves many
endpoints into the middle category but does not move its gaps.
