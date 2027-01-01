# Stage 11. Correlation structure of the gap by holdout design

## 11.1 Why this stage exists

There is a specific objection to the published reading of the
benchmark. The two correlations that carry it, 0.656653 with the fraction of
resistant test isolates whose mechanism was absent from training and -0.181352
with lineage shift, are taken over 84 drug and holdout pairs that pool five
structurally different designs. A lineage holdout keeps the full training size
and mixes the other metadata evenly; a country, geography or temporal holdout
shrinks the training set and introduces a breakpoint in submission batch. The
question is whether the trend survives with the lineage holdouts removed.

Two further properties of the table matter. The 24 lineage pairs are the
largest block, so they carry the most weight in a pooled rank correlation. And
the pairs are not independent: ten of the 24 antimicrobials contribute all five
designs and eleven contribute one, so a bootstrap over pairs understates the
uncertainty.

The design was frozen in decision 0014 before any statistic was computed. It
reports all eight shift measures the decomposition associates with the gap, not
only the two published, and eight subsets rather than the single one the
objection names, so that the result cannot be read as the one subset that
happened to work.

## 11.2 Inputs and scope, checked

84 pairs over 24 antimicrobials, by design lineage 24, country 16, project 16,
geography 15, temporal 13. Every pair has a gap and no pair carries a design
outside the frozen list. Nothing upstream moved: the five frozen inputs hash to
the values written into the config.

Eleven drugs contribute a single pair and ten contribute all five. This is why
the primary interval resamples antimicrobials and takes all of a drawn drug's
pairs. In the single-design subsets each drug contributes exactly one pair, so
the two intervals coincide there, which is a check that the two resamplers
agree where they should.

## 11.3 The pooled correlations are not an artifact of pooling

On all 84 pairs the stage reproduces both published values exactly, 0.656653
and -0.181352, so it is reading the same table the paper reports.

Removing the 24 lineage pairs does not weaken the association with mechanism
novelty. It strengthens it.

| Subset | Pairs | Unseen mechanism | 95% by drug | Permutation | Lineage shift | 95% by drug | Permutation |
| --- | --- | --- | --- | --- | --- | --- | --- |
| All | 84 | 0.657 | [0.426, 0.791] | 0 | -0.181 | [-0.436, 0.108] | 0.092 |
| Lineage removed | 60 | 0.768 | [0.574, 0.871] | 0 | 0.042 | [-0.231, 0.334] | 0.75 |
| Shrinking training | 44 | 0.800 | [0.582, 0.905] | 0 | 0.050 | [-0.241, 0.345] | 0.752 |
| Lineage only | 24 | 0.412 | [-0.075, 0.756] | 0.059 | 0.310 | [-0.109, 0.660] | 0.169 |
| Country only | 16 | 0.894 | [0.699, 0.973] | 0 | 0.191 | [-0.493, 0.717] | 0.443 |
| Project only | 16 | 0.700 | [0.229, 0.935] | 0.003 | -0.188 | [-0.769, 0.418] | 0.506 |
| Geography only | 15 | 0.886 | [0.627, 0.971] | 0 | -0.043 | [-0.615, 0.531] | 0.872 |
| Temporal only | 13 | 0.637 | [0.036, 0.943] | 0.020 | 0.000 | [-0.574, 0.503] | 1.000 |

Hypothesis 1 holds: with the lineage holdouts removed the correlation rises
from 0.657 to 0.768, its drug-clustered interval excludes zero, and no shuffle
of the gap in 1,000 reached the observed value. On the 44 pairs of the four
designs that shrink the training set it is 0.800. The association is also
visible inside every single design, with intervals as wide as 13 to 24 pairs
allow: 0.894 for country, 0.886 for geography, 0.700 for project and 0.637 for
temporal, each with a permutation share of 0.02 or less.

The one subset where the interval touches zero is the lineage design on its own
(0.412, [-0.075, 0.756], permutation share 0.059). That is the design with
almost no gap to explain, median 0.005 AUROC, so it has the least room for any
measure to track.

Hypothesis 2 holds as well. Lineage shift stays near zero in every subset, and
removing the lineage holdouts does not rescue it: 0.042 on the 60 remaining
pairs, with three quarters of the shuffles reaching that value. Its only
positive reading is inside the lineage design itself, 0.310, and even there the
interval spans zero.

Among the other six measures on the 60 non-lineage pairs, the fraction of
mutation-associated resistance not captured by the features stands at -0.500
[-0.808, -0.196], permutation share 0, and the rest sit between 0.22 and 0.41
with intervals that include zero. So mechanism novelty and the representation
failure it leads to remain the two measures that track the gap once the lineage
holdouts are out.

## 11.4 What this changes, and what it does not

The pooled correlations understate rather than overstate the association; the
lineage block dilutes it, because the lineage holdout produces almost no gap
and almost no mechanism novelty. The manuscript can report the pooled value as
it stands and add the within-design values beside it.

What the stage cannot do is separate a design's structure from its training
size: a country holdout both moves the population and shrinks the training set.
The size-matched controls of stage 10 address the second, and the two results
are read together. Taken with them, the reading is that the gap follows which
mechanisms the training set had seen, within designs as well as across them,
and that neither pooling nor training-set shrinkage accounts for it.
