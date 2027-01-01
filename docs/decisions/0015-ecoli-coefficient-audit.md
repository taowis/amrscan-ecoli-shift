# 0015. What the fitted L1 models put their weight on (coefficient_audit_v1)

- Status: accepted
- Date: 2026-12-20
- Applies to: `benchmark/cohorts/ecoli_research_v1/coefficient_audit_v1.json`
  (config 1.0.0), read by `bin/coefficient_audit.py` 1.0.0
- Written before: any coefficient of this design was extracted. What was read
  first: the frozen task records of generalisation_v1 (which store C, the
  retained column count, the vocabulary hash and the non-zero count but not the
  coefficients), the column lists of
  `error_decomposition_v1/determinant_capture.tsv.gz`, the mechanism catalogue
  `ecoli_amr_mechanisms_v1`, the per-endpoint determinant and lineage columns of
  `genotype_baseline_20261024/genotype_phenotype_endpoints.tsv`, the matrix
  manifest, and the round 1 review.

## Context

L1 coefficients are directly inspectable, so the fitted models can be asked
what share of the non-zero weight maps to known resistance determinants against
chromosomal background, with the acquired-gene drugs compared against the
mutation-driven fluoroquinolones where the causal variants were never captured.
The paper also owes an analysis of feature importance. Both are answered by the
same audit.

Two facts from the frozen stages set its shape.

The coefficients were never stored. Each task record keeps C, the retained
column count, the vocabulary hash and the number of non-zero coefficients, but
not the weights. The fits are deterministic, so they can be repeated and
checked against those records, which is what this stage does rather than taking
the earlier numbers on trust.

Direct positional attribution is almost empty by construction. Across all
80,486 called determinant instances the sampled k-mers fall inside only 251 of
the matrix's 271,797 columns. A model with 37 to a few hundred non-zero
coefficients will therefore put almost none of its weight on a column that lies
inside a called determinant, whatever it has learned. Reporting that share
alone would answer the question in a way that says more about the
sketch than about the model.

So the audit asks a second question that the sparse representation can answer:
of the columns the model does use, which ones track carriage of a determinant
for that antimicrobial, and which ones track lineage instead. A k-mer need not
lie inside a resistance gene to mark it; what matters is whether its presence
pattern follows the gene or follows the clone.

## Question

Do the fitted models put their weight on features that track resistance
determinants, or on features that track genetic background, and does the answer
differ between acquired-gene drugs and the fluoroquinolones?

## Hypotheses

1. The positional share is near zero for every drug, because only 251 columns
   are positionally attributable at all.
2. For the acquired-gene drugs most of the positive weight sits on columns that
   track carriage of a drug-relevant determinant, because those genes are
   mobile and their flanking k-mers travel with them.
3. For the fluoroquinolones the determinant-tracking share is markedly lower
   and the lineage-tracking share higher, because the causal mutations are
   chromosomal point changes the features never represent, so the only signal
   available is the background the mutations sit in.

## Decisions

1. **Which fits are audited.** The 120 random folds of the common cohort, five
   for each of the 24 antimicrobials, and the 49 country holdout folds. The
   random folds are the models the paper's headline figures come from; the
   country holdout folds are the ones whose losses the review is about. No
   other design is audited in this round, and the choice is made here rather
   than after seeing any coefficient.

2. **The fits are repeated, not reconstructed.** Each task is refitted from the
   frozen split with the frozen config, and the refit must reproduce the task
   record's C, retained column count, vocabulary hash and non-zero count
   exactly. A fit that does not is reported as a mismatch and contributes
   nothing. Only the coefficients are new.

3. **Positional attribution.** A column is positionally attributable if any
   k-mer sampled from inside a called determinant falls in it, as the
   `columns` field of `determinant_capture.tsv.gz` records. It is attributable
   to an antimicrobial if any such determinant maps to that antimicrobial in
   `ecoli_amr_mechanisms_v1`. Because the matrix merges k-mers with identical
   presence patterns, attribution is to a presence pattern and not to a k-mer: a
   background k-mer that shares a pattern with a determinant k-mer cannot be
   told apart. This is stated with the result.

4. **Associative attribution.** For each non-zero column of a fit, two
   quantities are computed over that fit's training isolates only, so nothing
   from the test set enters:
   - the largest absolute phi coefficient between the column and carriage of
     any single determinant that maps to the fit's antimicrobial;
   - the largest absolute phi coefficient between the column and membership of
     any single sequence type with at least 20 training isolates.
   A column is called determinant-tracking when the first is at least 0.5,
   lineage-tracking when the second is at least 0.5, both when both are, and
   neither when neither is. The 0.5 cut is fixed here, and the full
   distribution of both quantities is reported so the cut can be seen rather
   than trusted.

5. **What is reported per fit.** The number of non-zero coefficients, the sum
   of absolute weight, and the share of that sum in each of the four classes,
   separately for positive weights (toward resistance) and negative. The
   positional shares are reported beside them. Weight shares, not coefficient
   counts, are the primary quantity, because an L1 fit spreads very unequal
   weights.

6. **What is reported per drug.** The fit quantities averaged over the drug's
   folds, with the drugs grouped as the decomposition groups them, and the
   acquired-gene against fluoroquinolone contrast of hypothesis 3 stated on
   that grouping.

7. **Feature table for the feature-importance question.** The 20 largest absolute weights
   of each audited drug and design, with the column's positional attribution,
   its two phi values and its class. This is a description of the fitted models,
   not a ranking proposed for use.

8. **Nothing is selected.** No feature, threshold or drug is chosen here for the
   manuscript, and no model is refitted on an audited subset of features. The
   representation stage already tested adding explicit mutation features; this
   stage only describes what the published models weighted.

9. **Reading the result.** Hypothesis 3 is supported if the determinant-tracking
   share of positive weight is clearly lower for ciprofloxacin, levofloxacin and
   nalidixic acid than for the acquired-gene drugs, with the lineage-tracking
   share higher. It is contradicted if the fluoroquinolone models track
   determinants as well as the others, which would mean the quinolone failures
   are not explained by what the features represent and the representation
   reading would have to be revisited.

10. **Stop rule.** The stage ends with the three tables. If a refit mismatch
    appears, the stage reports it and stops rather than auditing a model that
    is not the published one.

## Consequences

169 refits. The frozen task records put the whole 1,069-fit benchmark at 15.6
core-hours, so this is about 2.5 core-hours, a workstation job of about an hour
on three workers with no allocation used.

The positional share will be small for every drug and should not be quoted on
its own. The associative classes carry the answer, and they depend on the 0.5
cut and on phi being computed against single determinants and single sequence
types rather than against any combination of them. Both limits are reported.

A column that is both determinant-tracking and lineage-tracking cannot be
assigned to one of them, and for a determinant that is confined to one clone no
amount of data would separate the two. The `both` class is reported rather than
split.

## Alternatives considered

**Report only the positional share, which is the literal question.** Rejected
as misleading: it is near zero by construction of the sketch, and quoting it
would read as a finding about the model when it is a finding about the
features, which the paper already reports.

**Permutation importance or a refit without the determinant-tracking columns.**
Rejected for this round. Both change what is fitted, and the question
is about the fitted models as published. A drop-column refit is a reasonable
later experiment and is recorded here as such.

**Use the catalogue's mechanism class rather than carriage to define the
contrast.** Rejected: carriage is what the features could have tracked in these
isolates, and the class is a property of the determinant rather than of the
cohort.
