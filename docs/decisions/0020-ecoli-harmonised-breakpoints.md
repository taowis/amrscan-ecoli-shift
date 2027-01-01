# 0020. Re-adjudicating the labels from MIC values under one breakpoint standard (harmonised_breakpoints_v1)

- Status: accepted
- Date: 2027-01-01
- Applies to: `benchmark/cohorts/ecoli_research_v1/harmonised_breakpoints_v1.json`
  (config 1.0.0), read by `bin/harmonised_breakpoints.py` 1.0.0
- Written before: any fit of this design. What was read first: the FDA
  susceptibility test interpretive criteria pages and the per-drug exception
  pages of all 24 benchmark drugs, CLSI M100-Ed36 Table 2A-1, the AST census
  tables of `ast_census_20261012`, decision 0001 on the drug tiers, decision
  0004 on the PRJNA1322038 correction, decision 0017, and the round 1 review.

## Context

The beta-lactam and fluoroquinolone gaps may be confounded by the submitted R
and S calls having been made against different breakpoints:
historical fluoroquinolone revisions, CLSI against EUCAST, and lower baseline
specificity for these drugs. The question is whether the gaps shrink when the
labels are re-derived from the MIC values under a single standard.

The submitted labels are heterogeneous. Of the 162,701 AST observations,
139,423 (85.7%) declare CLSI, 17,572 (10.8%) EUCAST, 2,751 NARMS, 415 SFM and
2,540 none. The MIC values are nearly complete: 160,442 observations (98.6%)
carry a MIC in mg/L. They are mostly censored: 56,561 (34.8%) are exact,
76,862 (47.2%) are reported as at or below a value, 20,559 (12.6%) as above
one, 4,543 as at or above one and 1,917 as below one.

Censoring does not block re-adjudication as often as it first appears, because
most censored values sit at the ends of the dilution plate, far from any
breakpoint. What blocks it is censoring that straddles a breakpoint. That is
concentrated in particular drugs, and the per-drug resolvable share is
therefore part of the answer rather than a precondition for it.

### Which standard, and what it turns out to be

The standard used here is the one FDA recognises. FDA does not publish a table
of numbers: it recognises CLSI M100 in full and publishes, per drug, a list of
exceptions and additions. Reading those pages for all 24 benchmark drugs gives
four facts that matter.

- For 23 of the 24 drugs the FDA pages change nothing for Enterobacterales,
  so the criteria are the CLSI M100-Ed36 Table 2A-1 values.
- Cefoxitin is the exception. FDA sets its own Enterobacterales criteria,
  S at or below 4, I 8, R at or above 16 mg/L, two-fold tighter than CLSI's
  8, 16 and 32.
- Cefazolin has two CLSI breakpoints, a systemic one (S at or below 2, I 4, R
  at or above 8) and one for uncomplicated urinary tract infection (S at or
  below 16, R at or above 32), eight-fold apart. FDA does not recognise the
  urinary one, so only the systemic criteria are used here.
- Streptomycin has no Enterobacterales MIC criteria in M100 at all, only disk
  diffusion. Ceftiofur is a veterinary agent and is not in the human table.
  Neither can be re-adjudicated from a MIC.

Nalidixic acid and sulfisoxazole are not in the FDA list at all, and their CLSI
criteria are urine-only. They are re-adjudicated under those criteria and the
limitation is stated, because dropping two primary drugs to avoid saying so
would be worse.

### What the reconnaissance shows

Adjudicating each endpoint's censored MIC interval against these criteria, over
the genome-verified binary endpoints, resolves the following shares:
sulfisoxazole 99.9%, ceftriaxone 99.7%, cefoxitin 99.2%, tetracycline 99.1%,
chloramphenicol 99.0%, trimethoprim-sulfamethoxazole 98.9%, cefepime 98.7%,
ceftazidime 98.6%, ampicillin 98.5%, amoxicillin-clavulanic acid 98.0%,
gentamicin 97.8%, nalidixic acid 96.8%, cefazolin 94.4%, ciprofloxacin 75.8%
and levofloxacin 37.3%. Streptomycin resolves none.

Levofloxacin is unanswerable rather than merely reduced: 55% of its values are
reported as at or below 1 mg/L, and the susceptible breakpoint is 0.5 with the
intermediate band at 1, so that interval straddles the boundary under any
standard. Ciprofloxacin is limited the same way.

## Question

Do the measured gaps change when every label is re-derived from the MIC values
under one standard, and for which drugs can the question be answered at all?

## Hypotheses

1. Fifteen of the 16 primary drugs can be re-adjudicated, at the shares listed
   above; streptomycin leaves the study in both arms, as does ceftiofur. Only
   ciprofloxacin and levofloxacin fall below 94%, and both are limited by
   values reported at or below the intermediate band rather than by the choice
   of standard.
2. Over the drug and strategy pairs an arm shares with the published run, the
   gap moves by less than 0.02 at the median. The submitted labels are
   predominantly CLSI, so most of them already sit on this standard.
3. Cefazolin's gap survives. Its submitted labels agree with the re-adjudicated
   ones for all but 3 of 2,470 resolved endpoints, and all of its observations
   declare CLSI, so breakpoint heterogeneity cannot be what the country holdout
   gap of 0.260 is measuring.
4. Ceftazidime and ciprofloxacin move most. They carry the largest
   disagreement counts of the panel, 208 of 3,340 and 229 of 5,845 resolved
   endpoints, and ceftazidime has the lowest CLSI share of any primary drug at
   81%. Every other primary drug disagrees on fewer than 60 endpoints.
5. Cefoxitin loses the largest share of endpoints to the intermediate category,
   652 of 5,192, and that loss is a disagreement between FDA and CLSI rather
   than drift among submitters.
6. Both published correlations survive: the gap still tracks mechanism novelty
   above a Spearman of 0.5 and lineage shift stays near zero.
7. The PRJNA1322038 endpoints re-adjudicate to the corrected labels and not to
   the original ones, which is an independent check on decision 0004.

## Decisions

1. **The criteria are the FDA-recognised Enterobacterales criteria**, that is
   CLSI M100-Ed36 Table 2A-1 with the FDA exceptions applied, and they are
   written into the config as explicit numbers with the source of each row
   named. No value is taken from memory or from a secondary compilation.
2. **An endpoint is adjudicated from the intersection of its observations'
   MIC intervals.** Each observation gives an interval: an exact value is a
   point, at or below x is (0, x], below x is (0, x), at or above x is
   [x, infinity), above x is (x, infinity). The intervals are intersected and
   the result is adjudicated only when it lies wholly inside one category. An
   empty intersection means the observations contradict each other and the
   endpoint is recorded as conflicting, not resolved.
3. **A value reported as above x is read as at least 2x, and one reported as
   below x as at most x/2**, because broth and agar dilution panels step by
   two. The breakpoints sit on the same series, so this can only force a
   resistant call where x is exactly one dilution below the resistant
   breakpoint, which is the tightest case there is: a value greater than one
   dilution below R is at least R.

   The literal reading, which leaves those two operators unbounded on the open
   side, was written first and was replaced on the evidence. It resolves 3,402
   fewer endpoints, and every one of them is a resistant call that it refuses
   rather than a call it decides differently: the two readings disagree on no
   endpoint anywhere in the panel. Its cost falls on whole drugs. It would
   remove sulfisoxazole from the study altogether, resolving 2,612 of its 4,069
   endpoints and none of them resistant, because every resistant sulfonamide
   result in this cohort is reported as above 256 and the resistant breakpoint
   is 512, the next dilution. It would also leave ampicillin at 86.8% instead
   of 98.5%, tetracycline at 92.1% instead of 99.1% and
   trimethoprim-sulfamethoxazole at 92.9% instead of 98.9%.

   It changes nothing for the drugs at issue: ciprofloxacin,
   levofloxacin, the cephalosporins and the carbapenems resolve identically
   under both, because what limits them is values reported at or below a
   concentration inside the intermediate band, which no reading of the series
   can settle. The literal category of every endpoint is kept in the label
   table and counted in the concordance table, so the sensitivity is on
   record.
4. **Two arms.** `harmonised` keeps the endpoints that resolve to S or R and
   drops those that resolve to intermediate, that do not resolve, and that
   carry no MIC. This follows the original study, which excluded non-binary
   endpoints. `intermediate_resistant` is the same except that an endpoint
   resolving to intermediate takes R.
5. **Each arm re-derives the drug plan, the cohort and the splits** with the
   published config, seed and rules, and validates every task with the same
   leakage checks and cross-validation reconciliation. The frozen splits are
   not reused: both arms have a different cohort from the published one.
6. **The feature matrix and the per-task filter are unchanged**, so that the
   labels and the cohort are the only things that move.
7. **Scope is the common cohort over all seven split strategies.** Comparisons
   are limited to the drug and strategy pairs an arm shares with the published
   run, and the drugs that enter or leave are named rather than quietly
   dropped.
8. **A concordance table is a deliverable in its own right**: per drug, the
   endpoints, those carrying a MIC, those resolved, agreement and disagreement
   with the submitted label, those moved to intermediate, those conflicting,
   and the declared breakpoint standards. It answers the question
   about label drift whether or not the refits move anything.
9. **Every published value this stage recomputes must match the committed
   tables to six decimals before any comparison is made**, as in stages 10, 12,
   13, 14 and 16: the pooled holdout AUROC against `generalisation_drop.tsv`
   and the two correlations against their published values of 0.656653 and
   -0.181352.
10. **Nothing is selected on the outcome.** Both arms are reported whatever
    they show, and the drugs that cannot be answered are named with the reason.
11. **The move in each gap is split three ways**, between the published gap and
    the arm's: what re-adjudication drops, what it renames, and what the refit
    does. The published model's own predictions are scored twice on the arm's
    endpoints and folds, once under the submitted labels and once under the
    arm's, giving a scope effect, a label effect and a refit effect that sum to
    the move.

    This decision was added after the first report, on evidence. An arm's gap
    is measured on the endpoints its own labels resolve, which is not the set
    the published gap was measured on: ceftazidime under the temporal holdout
    keeps 673 of 783 endpoints but 307 of 552 resistant ones. Setting the two
    gaps side by side without the decomposition says only that the number
    moved, not what moved it, and the question is which of the two
    it was. The comparator AUROC is reported for each of the three, because a
    gap can close either by the holdout improving or by the comparator failing,
    and those mean opposite things.

## Consequences

The published run stays the primary analysis; neither arm replaces it. The
manuscript gains a paragraph on label harmonisation, a supplementary table of
the concordance, and the refitted gaps beside the published ones.

Streptomycin leaves the study in both arms. It is a primary drug in the
published run, so its absence is a visible consequence and is stated as one:
the question cannot be asked of a drug whose standard sets no MIC criteria.

Levofloxacin stays but on about a third of its endpoints, which is too few to
carry a conclusion. The manuscript says so rather than reporting a gap from it
as though it were comparable.

Both arms fit against the published matrix at the density the published run
used. The published L1 family fitted its 532 common-cohort tasks in about 20
core-hours in stage 16, and each arm here derives its own splits, so the two
arms together are expected to cost roughly 50 to 60 core-hours, about 60 to 70
service units. The 2027.q1 allocation stands at 1,000 service units, which is
enough. If the estimate is wrong, the measured cost is written into the
consequences, as the stage 14 estimate was corrected.

Measured: 44 and 46 minutes of walltime on 28 cores, about 42 core-hours for
the two arms together and 48 service units, against the 50 to 60 core-hours
estimated above. Peak memory was 130 and 140 GiB of the 256 GiB requested.

## Alternatives considered

- **EUCAST breakpoints**: rejected. EUCAST defines no criteria for cefazolin,
  nalidixic acid, sulfisoxazole, streptomycin or kanamycin. Cefazolin is the
  drug with the largest country holdout gap and the first one at issue, so a standard that cannot adjudicate it cannot answer the question.
- **The breakpoint tables distributed inside an analysis package**: rejected as
  the primary source. The values must come from the standard itself, and they
  were read from it. Such a table remains usable as a cross-check and is not
  needed once the table has been read.
- **Read the strict inequalities literally**, leaving them unbounded on the
  open side: written into this decision first, then replaced; see decision 3
  for the evidence and for how the literal reading is still reported.
- **Use only the exact MIC values**: rejected. It would discard 65% of the
  observations and keep an unrepresentative middle of the plate.
- **Re-adjudicate and rescore the published predictions without refitting**:
  rejected as the only answer, for the reason given in decision 0017. What is
  asked for is the gaps re-evaluated, and the labels that would change are
  in the training sets of almost every task.
- **Treat intermediate as susceptible**: rejected. No standard reads it that
  way, and the susceptible arm would then absorb the FDA cefoxitin change
  silently.
- **Drop the drugs that cannot be fully re-adjudicated**: rejected. The share
  that can be resolved is part of the answer, and naming it is more use to a
  reader than a panel quietly trimmed to the drugs that behaved.
