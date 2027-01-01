# 03 Database, controls and determinant mappings

## 3.1 Database

AMRFinderPlus database 2026-08-07.1 from NCBI FTP; all 162 files pass their
recorded SHA-256 list. Every call records the database fingerprint
`sha256:748425a0...ac2c978b`, and a call made against any other database
content is not reused.

## 3.2 Software control

NCBI's installation test at tag `amrfinder_v4.2.7` ran with exit 0 and 25 of
26 expected rows matched. The one difference is the closest reference for
`blaEC` (expected `WP_063610930.1`, EC-15; observed `WP_498365732.1`, EC-28),
same symbol and class. A database-content difference is plausible but was not
confirmed, so this is recorded as a partial control result, not an
exact-output pass.

## 3.3 Isolate control

Isolate PDT000041778.1, called in the AMRScan validation run, was called
again in the cohort run and its raw report is identical byte for byte. The
AMRFinderPlus environment had been recreated from the explicit package list
after the earlier copy was partly removed by the system; this control shows
the recreated environment gives the same output.

## 3.4 Mapping v1

The mapping reads only external tables: the AMRFinderPlus symbol catalogue,
the ResFinder gene phenotypes and the PointFinder E. coli mutations at tag
`resfinder-4.7.2`, plus the study antimicrobials of decision 0001. No caller
output and no phenotype was read, and the mapping was frozen before any
genotype was compared with AST. 46,701 rules; catalogue coverage 2,372
exact, 3,363 family, 2,149 none.

## 3.5 Mapping v2

Reviewing the gentamicin R endpoints without a mapped determinant showed 22
that carry `rmtE1`, a 16S rRNA methyltransferase. ResFinder names the gene
`rmtE` without an allele, and AMRFinderPlus reports `rmtE1` under the node
`rmtE`; the v1 generator looked only at alleles below a node, never at the
node itself, so `rmtE1` got no rule. Mapping v2 fixes only this (decision
0003). Because it was informed by this cohort it is exploratory and never
replaces v1 as the comparison baseline.

## 3.4 and 3.5 Replay check

Both mappings were regenerated with the code of this repository. The
`.tsv` and `.json` files of v1 and v2 are identical byte for byte to the
committed ones.
