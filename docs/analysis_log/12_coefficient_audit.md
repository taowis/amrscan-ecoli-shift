# Stage 12. What the fitted L1 models put their weight on

## 12.1 Why this stage exists

L1 coefficients are directly inspectable, so the fitted models can be asked
what fraction of the non-zero weight maps to known resistance determinants and
what fraction to chromosomal background, with the acquired-gene drugs set
against the mutation-driven fluoroquinolones. The manuscript gives no account
of feature importance either. One audit answers both.

Two properties of the pipeline shape what the audit can be. The coefficients
were never stored with the frozen task records, which keep only the chosen C,
the retained column count, the vocabulary hash and the number of non-zero
coefficients, so every audited model has to be fitted again. That is safer than
quoting stored numbers: a refit that fails to reproduce those four fields stops
the stage, and all 169 reproduced them.

The second property is more restrictive. Of the 271,797 matrix columns, only
251 carry a sampled k-mer that lies inside a detected determinant, over 214
determinants. A question phrased purely as "which weights sit inside a known
gene" therefore has an answer near zero for every drug, and that answer is a
statement about FracMinHash sampling, not about the model. Reporting it alone
would mislead. Decision 0015 therefore also asks what the columns the model
does use are correlated with: for every non-zero column, its strongest phi
against carriage of a drug-relevant determinant and its strongest phi against
membership of a sequence type, both computed on that fit's training isolates
alone, with a cut of 0.5 and a minimum of 20 training carriers for a sequence
type to be tested. A k-mer need not lie inside a resistance gene to mark it; a
flanking k-mer that travels with a mobile element marks it just as well.

## 12.2 Scope, checked

169 fits: the 120 random folds of the common cohort, five for each of the 24
antimicrobials, and the 49 country holdout folds. The random folds are the
models the headline figures come from; the country holdouts are the ones whose
losses the review is about. 419,872 kept k-mers in 271,797 columns, 251 of them
positionally attributable over 214 determinants.

## 12.3 A defect in the first pass, and what it cost

The first pass completed all 169 audits and its report looked plausible, with a
determinant-tracking share of 0.3448 for the acquired-gene drugs against 0.2124
for the fluoroquinolones. Reading the table of largest weights showed phi values
of 1.3572 and 1.3602. A phi coefficient cannot exceed 1, so the attribution step
was wrong.

The cause is that both indicator vectors are 0/1 int8, and `np.dot` of two int8
arrays accumulates in int8: a dot product of 300 ones returns 44. Every pair of
features and determinants co-occurring in more than 127 training isolates
wrapped, which is exactly the common determinants and the large sequence types,
the cases the audit is about. The fits themselves were unaffected, since the
coefficients come from the model and not from this step, but every phi, every
class and every share had to be recomputed. The dot product is now taken in
int64, the module version is 1.0.1, and the four boundary cases behave: equal
vectors give 1.0, disjoint vectors of 400 carriers in 1,000 isolates give
-0.6667, half overlap gives 0.1667, and a vector with no variation gives 0.

This is the second time in this revision round that a result was discarded
before it reached the manuscript, after the degenerate control design of
decision 0012. Both were caught by checking a value against what it is
mathematically allowed to be.

## 12.4 What the audit shows

The hypotheses of decision 0015 were frozen before any coefficient was read.

Hypothesis 1 holds. The positional share of weight is small everywhere, from
0 to 0.157, with a median near 0.03, which follows from the 251 attributable
columns and says nothing about the models.

Hypothesis 2 holds. For the acquired-gene drugs most of the positive weight
sits on columns that track carriage of a drug-relevant determinant: median
share 0.6392 over the random folds and 0.6383 over the country holdouts, with
individual drugs from 0.0728 (ertapenem) to 0.9017 (chloramphenicol). The
pattern is visible in single fits. For gentamicin, random fold 1, the two
largest weights are columns whose sampled k-mers lie inside `aac(3)-II`,
`aac(3)-IId` and `aac(3)-IIe` and which correlate 0.771 and 0.7752 with
`aac(3)-IId` carriage; the next three correlate 0.9405, 0.9816 and 0.9901 with
`aac(3)-VIa` or `aac(3)-IVa` without lying inside any gene.

Hypothesis 3 holds in its first half and fails in its second. The
determinant-tracking share is much lower for the fluoroquinolones, 0.1837 over
the random folds and 0.2018 over the country holdouts, with nalidixic acid at
0.0000 in both, ciprofloxacin at 0.1837 and 0.2018, and levofloxacin at 0.4518
and 0.4549. But the lineage-tracking share does not rise to meet it. It sits
between 0.0068 and 0.0136 in all four groups, and the two largest
lineage-tracking shares in the whole audit belong to acquired-gene drugs,
piperacillin-tazobactam at 0.1143 and ertapenem at 0.0968. The fluoroquinolone
models are not clone detectors. Their weight goes almost entirely on columns
that track neither a determinant nor a sequence type: 0.9972 of the positive
weight for nalidixic acid on the random folds and 0.9885 on the country
holdouts.

For nalidixic acid, random fold 1, the largest weight correlates 0.2726 with
`gyrA_D87N` and 0.6314 with ST10, and no column among the 20 largest lies
inside a quinolone determinant; across all nine nalidixic acid fits the
positional drug share is exactly 0, and for ciprofloxacin and levofloxacin it
is 0.0054 and 0.0022. This is the representation failure described in the
paper, now visible in the fitted weights rather than inferred from capture
rates: when the causal point mutation cannot be represented, the model does not
fall back on the lineage the mutation sits in, it spreads weight thinly over
features that correspond to nothing we can name.

## 12.5 Two acquired-gene drugs behave like the quinolones

Ertapenem (determinant-tracking share 0.0728, lineage-tracking 0.0968,
neither 0.8304) and piperacillin-tazobactam (0.1037, 0.1143, 0.7819) sit with
the fluoroquinolones rather than with the other acquired-gene drugs.
Piperacillin-tazobactam is the drug with the largest lineage holdout gap of all
24, 0.112, which the size-matched controls of stage 10 showed is not a training
size effect. These two are the candidates for the same representation problem
in a drug whose resistance is not usually described as mutational, and they
should be named in the revision rather than left for a reader to find in the
table.

## 12.6 Checks

Every refit reproduced the four frozen fields of its record. No phi in the
reported tables exceeds 1. Fitting one task per process, one at a time,
reproduces four fit records including their full per-column attribution exactly
as the three-process pool wrote them, so the attribution does not depend on how
the work was spread. The published directory verifies against its checksums.
