# 15. Allele-level capture in the beta-lactamase families

A single shared k-mer counts a gene as captured even when the k-mers that
separate a narrow-spectrum allele from an extended-spectrum one are missing.
That matters most for blaCTX-M, blaTEM and blaCMY, and it raises two
questions: whether a denser sketch recovers those k-mers, and whether that
explains the cefazolin and cefepime rescues. The capture definition in the
repository is exactly the one just described, so the objection holds and the
question is how much it costs.

## 15.0 What the calls showed before the design was fixed

Reading the 99,319 determinant calls first changed the shape of the answer, so
it is recorded before the measurements.

A large share of the beta-lactamase calls do not name an allele at all. Over
all calls: blaTEM 4,416 allele-level against 7,015 family-level, blaCMY 1,586
against 2,368, blaCTX-M 2,597 against 298, blaSHV 164 against 230. Over the
7,850 isolates of the common cohort the allele-level share is 37.6 per cent for
blaTEM (2,875 of 7,653 calls), 35.3 per cent for blaCMY (1,203 of 3,407), 95.3
per cent for blaCTX-M and 70.4 per cent for blaSHV.

Every allele-level call was made by the exact allele match method. The
family-level calls were not, and the reason is overwhelmingly the same: 3,400 of
the 4,778 family-level blaTEM calls and 2,129 of the 2,204 blaCMY calls carry
the partial contig end method, meaning the gene runs off the end of a contig.
The rest divide between partial hits, internal stops and inexact protein
matches.

So for blaTEM and blaCMY the allele is unknown for about two thirds of calls
before any question about k-mers arises, and the cause is assembly
fragmentation. That is a property of the public assemblies and of the caller,
and it limits the curated rule baseline exactly as much as it limits the model.

This also settles what the spectrum grouping should come from. The
AMRFinderPlus product names carry the spectrum, so the grouping is a database
fact with a file hash behind it rather than a literature curation made here: 93
of the 233 blaTEM references read extended-spectrum and 46 broad-spectrum, and
blaSHV splits 49 to 74 with 87 unqualified. blaCTX-M carries no usable contrast,
265 of its 267 references being annotated extended-spectrum, so it is reported
under the pairwise measure only.

## 15.1 to 15.2 Design and inputs

The measure is defined on the reference sequences, not on the assemblies,
because the question is whether the feature space can represent the difference
between two alleles. Allele A is separable from allele B at a density when at
least one 31-mer occurring in A and not in B carries a column of that density's
feature space. Both directions are measured. Three quantities are kept per
pair: how many distinguishing k-mers exist, how many of them are sampled, and
how many are kept, because a k-mer can be sampled and still have no column when
no cohort genome carries it.

The four feature spaces built in stage 07 are used as they stand, at scaled
200, 100, 50 and 20. The reference CDS file is lower case and carries IUPAC
ambiguity codes, so sequences are upper cased and k-mers holding a character
other than ACGT are dropped where the hashes are taken, which is how the
published capture code treats them.

## 15.3 Separability

At the published density a called allele can be told apart from only about half
the other alleles of its family. Median separable fraction at scaled 200:
blaTEM 0.513, blaCMY 0.476, blaSHV 0.507, blaCTX-M 0.767. The tenth percentile
is far lower, 0.022 for blaTEM and 0.131 for blaCMY.

The strict form of the measure is nearly degenerate and is reported only as a
bound: at scaled 200, 1 of 233 blaTEM alleles, 2 of 267 blaCTX-M, 0 of 207
blaCMY and 0 of 216 blaSHV are separable from every other member of the family.
A family holds more than two hundred alleles and a single failed pair sets the
column, so the fraction is the quantity that describes the blind spot and the
strict column is not. The same applies to the spectrum measure, where the
fraction of different-class alleles was added after the first run showed the
strict column reading no for 232 of 233 blaTEM alleles.

Density helps, and the gain is steep between scaled 200 and scaled 50. Median
separable fraction: blaTEM 0.513, 0.629, 0.918, 0.983 across scaled 200, 100,
50 and 20; blaSHV 0.507, 0.728, 0.921, 0.981; blaCTX-M 0.767, 0.797, 0.880,
0.974. blaCMY is the exception at 0.476, 0.553, 0.718, 0.811.

The reason blaCMY behaves differently is visible in the failure reasons, and it
is not the one the comment proposes. For blaTEM, blaSHV and blaCTX-M the
dominant failure at scaled 200 is that no distinguishing k-mer was sampled, and
that failure almost disappears with density: 24,924 blaTEM pairs fail that way
at scaled 200 against 299 at scaled 20. For blaCMY the dominant failure is that
distinguishing k-mers were sampled but carry no column, 16,706 pairs at scaled
200, and it barely moves with density, 12,223 at scaled 20. Those k-mers belong
to blaCMY alleles that no isolate in this cohort carries, so densifying the
sketch cannot recover them. For blaCMY the limit is the cohort, not the sketch.

No pair in any family has identical k-mer sets, so every allele pair is in
principle distinguishable and the failures are all sampling or coverage.

## 15.4 The named contrast, and the bridge to the rescues

The quantity the comment is actually about is the extended-spectrum against
broad-spectrum contrast within blaTEM. Of the 8,556 ordered pairs between the
93 extended-spectrum and the 46 broad-spectrum blaTEM references, the share
that the feature space can separate is 31.8 per cent at scaled 200, 66.7 per
cent at scaled 100, 89.3 per cent at scaled 50 and 98.6 per cent at scaled 20.
At the published density the representation is therefore blind to the
extended-spectrum against narrow-spectrum distinction within blaTEM in roughly
two thirds of pairs, which confirms the objection and
quantifies it.

The bridge to the cefazolin and cefepime rescues is an association and is
reported as one: the rescue is measured per drug and holdout, not per endpoint,
so the table says which families carry each drug's resistance among its
resistant common-cohort isolates and whether their alleles gained separability.

For the 870 cefazolin-resistant isolates, blaCTX-M is carried by 555, blaTEM by
346, blaCMY by 89 and blaSHV by 6. The mean separable fraction of the alleles
called in those isolates rises from 0.781 to 0.894 for blaCTX-M and from 0.519
to 0.829 for blaTEM between scaled 200 and scaled 50. For the 656
cefepime-resistant isolates the pattern is the same, with blaCTX-M in 569 and
blaTEM in 276, and blaTEM contributing 990 family-level calls against 286
allele-level ones.

Two hypotheses written before the results were wrong and are corrected here.
The design expected a called allele to be separable from most other alleles of
its family at scaled 200; it is separable from about half. The design also
expected cefazolin resistance in this cohort to run largely through blaCMY and
chromosomal ampC changes rather than through a choice between blaTEM alleles; in
fact blaCTX-M is carried by 555 of the 870 resistant isolates and blaCMY by 89.
The prediction that the rescues would not be explained by a change in allele
separability is half wrong: the mean separable fraction does rise substantially
for the families that carry these two drugs' resistance, although few alleles
become separable from every other one, 8 of 887 blaCTX-M allele calls for
cefazolin and 14 of 721 for cefepime.

## Conclusion

The comment is correct and the cost is large. At the published density the
feature space separates a beta-lactamase allele from about half the other
alleles of its family, and separates an extended-spectrum blaTEM allele from a
broad-spectrum one in under a third of pairs. A denser sketch largely fixes
this for blaTEM, blaSHV and blaCTX-M and does not fix it for blaCMY, where the
distinguishing k-mers are sampled but absent from the cohort.

Above that limit sits a larger one that no density can move: for blaTEM and
blaCMY the caller names no allele for about two thirds of calls in the study
cohort, almost always because the gene runs off the end of a contig. Any
allele-level claim about these two families, by the model or by the rules, is
bounded by that first.

The published capture tables are left as they are. The manuscript states what
the gene-level definition measures and reports this table beside it.

## 15.6 A guard found by the unit tests

Writing the unit tests for this stage exposed a guard in `kept_mask` that
cannot do its job. The function looks a sorted kept-hash array up for each
query hash, and it was written to return all False when the space holds no
hashes at all. The comparison that was meant to apply that guard ran after the
array was indexed, so an empty space raised an IndexError instead. The guard is
now checked before the lookup.

For every space this stage has ever been run on the two versions give the same
answer element for element: the arrays are the four published feature spaces,
each holding tens of millions of hashes, and the only path that differed is the
empty one. No result table changes and nothing is rerun. The test fixture keeps
a density whose space holds nothing, which is what found this.
