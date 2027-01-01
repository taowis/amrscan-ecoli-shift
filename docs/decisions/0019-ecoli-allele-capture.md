# 0019. Allele-level capture in the beta-lactamase families (allele_capture_v1)

- Status: accepted
- Date: 2026-12-24
- Applies to: `benchmark/cohorts/ecoli_research_v1/allele_capture_v1.json`
  (config 1.0.0), read by `bin/allele_capture.py` 1.0.0
- Written before: any capture result of this design. What was read first:
  `gene_capture`, `mutation_capture` and `FeatureSpace` in
  `bin/error_decomposition.py`, the capture audit of
  `bin/representation_sensitivity.py`, the AMRFinderPlus 2026-08-07.1 reference
  CDS file and its family hierarchy, the 99,319 determinant calls of
  error_decomposition_v1, the gap rescue table of stage 07, and the round 1
  review.

## Context

The problem is exact: a single shared k-mer counts as gene capture even if
spectrum-shifting mutations are missed, so a gene-level capture definition can
report a beta-lactamase as captured while the k-mers that tell a
narrow-spectrum allele from an extended-spectrum one are absent. It bears on
blaCTX-M, blaTEM and blaCMY, and raises two questions: whether a denser sketch
recovers allele-discriminating k-mers, and whether that explains the cefazolin
and cefepime rescues.

The capture definition in the repository is what the comment describes.
`gene_capture` takes every 31-mer of the called region and returns `captured`
as soon as one of them falls in a kept column. Nothing in it asks which k-mers
those are.

Reading the calls before designing the check changed the shape of the answer.
The counts below are over the 99,319 determinant calls of
error_decomposition_v1.

| family | calls | naming an allele | naming only the family |
|---|---|---|---|
| blaTEM | 11,431 | 4,416 | 7,015 |
| blaCMY | 3,954 | 1,586 | 2,368 |
| blaCTX-M | 2,895 | 2,597 | 298 |
| blaSHV | 394 | 164 | 230 |

Every allele-level call was made by the exact allele match method. The
family-level calls were not: 5,048 of the 7,015 blaTEM calls and 2,281 of the
2,368 blaCMY calls carry the partial contig end method, meaning the gene runs
off the end of a contig, with the rest divided between partial hits, internal
stops and inexact protein matches.

So for blaTEM and blaCMY the allele is unknown for about 60 per cent of calls
before any question about k-mers arises, and the reason is overwhelmingly that
the assembly broke the gene. That is a property of the assemblies and of the
caller, not of the sketch, and it limits the rule-based baseline as much as the
model. The check has to report it rather than silently restrict to the calls
that happen to name an allele.

## Decision

Measure allele-level discrimination in the feature space directly, on the
reference sequences, and report it alongside the catalogue's own resolution.
Four parts.

### Part 0. Catalogue resolution

For each family in scope, report how many calls name an allele, how many name
only the family, and the method behind each, over the common cohort and over
all calls. This is the table above, frozen, with the per-drug breakdown for the
endpoints that enter the benchmark. It states the ceiling on any allele-level
claim, for the model and for the rule baseline alike.

### Part 1. Pairwise allele discrimination

For an ordered pair of reference alleles A and B of one family, A is
**separable from B** in a feature space if at least one 31-mer that occurs in A
and not in B falls in a kept column of that space. The k-mers come from the
AMRFinderPlus reference CDS sequences, so the measure is a property of the
feature space and the catalogue and does not depend on any one assembly.

Report, for each called allele, the share of the other alleles of its family it
is separable from, and the count of pairs that are not separable. Three
quantities are kept for every pair: how many distinguishing k-mers exist, how
many of them are sampled (hash below the threshold), and how many are kept
(sampled and surviving the cohort-wide prune). The difference between sampled
and kept matters: a k-mer may be sampled yet absent from every column because no
cohort genome carries it.

This measure works for every family, including blaCTX-M, where the database
annotates nearly all alleles with the same spectrum and a spectrum-based
grouping would say nothing.

### Part 2. Spectrum-class discrimination

The AMRFinderPlus product names carry the spectrum: of the 233 blaTEM
references, 93 read extended-spectrum, 46 broad-spectrum and 94 carry no
spectrum word; blaSHV splits 49, 74 and 87 with 6 inhibitor-resistant; blaCMY
has 20 extended-spectrum and 7 inhibitor-resistant among 207. The grouping is
therefore taken from the database rather than curated here, which keeps it a
recorded fact with a file hash behind it and keeps a judgement about which
substitutions shift a spectrum out of this repository.

For the families where the annotation separates alleles, report whether a
called allele is separable from **every** reference allele of a different
spectrum class. This is the quantity at issue: it is the
feature space's ability to tell an extended-spectrum enzyme from a
broad-spectrum one of the same family.

blaCTX-M is reported under part 1 only, with the reason stated: 265 of its 267
references are annotated extended-spectrum, so the database does not supply a
spectrum contrast inside the family.

### Part 3. Density, and the bridge to the rescues

Parts 1 and 2 are computed at scaled 200, the published density, and at scaled
50, the denser run, using the feature spaces already built in
representation_sensitivity_v1. Scaled 100 and scaled 20 are computed as well,
since the spaces exist and a four-point curve costs almost nothing and says
whether any gain is gradual or arrives at one density.

The bridge to the second question is reported but kept separate from
the capture measure, because it is an association and not a test: for the
endpoints that the denser run rescued in cefazolin and cefepime, report the
called beta-lactamase alleles and whether their separability changed between
scaled 200 and scaled 50. If separability does not change for those endpoints,
the denser sketch rescued them by some other route, and the response letter has
to say so instead of accepting the proposed mechanism.

### Families in scope

blaTEM, blaCTX-M and blaCMY, which the comment names, and blaSHV, which is the
fourth extended-spectrum family present in the cohort and the one with the most
even spectrum annotation. blaOXA is left out: 1,487 calls, but the family
symbol covers enzymes from narrow-spectrum penicillinases to carbapenemases
that are not variants of one another, so a within-family pairwise measure would
not mean what it means in the other four.

## Hypotheses, written before the results

1. At scaled 200 a called allele is separable from most other alleles of its
   family, because alleles differ at several positions and each difference
   generates up to 31 distinguishing k-mers, of which one in 200 is sampled.
2. The pairs that fail are the close ones: alleles differing at a single
   position, where at most 31 k-mers distinguish them and the chance that none
   is sampled is high. These are exactly the spectrum-shifting single
   substitutions the comment is about, so part 2 is expected to look worse than
   part 1.
3. Separability rises with density and the gain is largest between scaled 200
   and scaled 50, since the sampled count scales with the density.
4. For blaTEM and blaCMY the binding limit is part 0, not part 1: the allele is
   unknown for about 60 per cent of calls whatever the density.
5. The cefazolin and cefepime rescues are not explained by allele separability
   changing between the two densities. Cefazolin resistance in this cohort runs
   largely through blaCMY and chromosomal ampC promoter changes rather than
   through a choice between two blaTEM alleles. This hypothesis is the one most
   likely to be wrong, and part 3 is written to let it fail visibly.

## Alternatives considered

**Curating the spectrum-shifting positions from the literature.** Rejected. It
would put a judgement with no recorded provenance at the centre of the measure,
and the database already carries the annotation.

**Measuring capture on the isolates' own sequences rather than on the
references.** Rejected as the primary measure. The question is whether the
feature space can represent the difference between two alleles, which is a
property of the space and the references. The isolate sequences enter part 0,
where the question is which allele was called at all.

**Redefining `gene_capture` in `bin/error_decomposition.py`.** Rejected. The
published capture tables are pinned by hash into three later stages. The
allele-level measure is a new table beside them, and the manuscript says what
each one measures.

**Extending the measure to the aminoglycoside and quinolone determinant
families.** Rejected for this stage. The comment is about the beta-lactams, the
quinolone representation problem is already answered by the point-mutation
analysis, and widening the scope would delay the answer the comment asks for.

## Consequences

- A new table reports, per family and per density, catalogue resolution,
  pairwise separability and spectrum separability, and the manuscript gains a
  short Results paragraph with a supplementary table.
- The capture definition used in the published tables stays as it is, with its
  limitation now measured and stated rather than argued.
- If part 0 holds, the response letter has to say plainly that for blaTEM and
  blaCMY the allele is unknown for most calls because of assembly breaks, which
  is a limitation of the data and bounds what either the model or the rules can
  do with allele-level information.
