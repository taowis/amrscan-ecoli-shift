# 02 Population structure

## 2.1 Cohort input

The population builder checks the cohort files against their `SHA256SUMS` and
the expected `cohort_manifest.json` hash
(`21348c7d...b327d3caf`), and refuses duplicate isolates or an assembly
shared by two isolates. Cohort endpoints are read and never changed.

## 2.2 Genomes

Each assembly was downloaded as an NCBI Datasets v2 package and accepted only
if it held exactly the requested versioned GCA, its BioSample matched the
isolate and the organism was E. coli. A 20-genome trial and its rerun from the
cache came first; the full run downloaded 10,501 and reused 20, with no
failures.

## 2.3 to 2.5 QC, MLST, phylogroup and holdout groups

- Genome QC: 10,500 pass, 21 warning (19 above 500 contigs, 2 of them also
  below 20 kb N50), 0 fail.
- MLST (mlst 2.33.0, Achtman scheme): 10,398 assigned, 95 novel or partial,
  14 multiple alleles, 2 missing alleles. Lineage is the ST and nothing else;
  123 isolates (103 of the 8,202 population-eligible) are `UNKNOWN` and are
  not lineage-holdout eligible. 42 phylogroup calls are unresolved and 1
  failed its control.
- Redundancy is large and kept on purpose: ST131 is 10.1% of the cohort, the
  top 20 STs hold 49%, and 2,969 isolates share an NCBI SNP cluster with
  another cohort isolate. No isolate is dropped per ST or cluster, so later
  splits can group on any of these and measure the effect.
- Largest STs: ST131 1,060, ST10 489, ST73 439, ST69 339, ST95 317. The B2
  extraintestinal lineages come mostly from clinical projects; ST10, ST58,
  ST117 and ST101 mostly from food and animal surveillance.
- Eligibility: population 8,202, lineage 8,099, country 8,073, temporal 7,998,
  source 4,031. The other 2,319 isolates have no binary R/S endpoint.

The holdout feasibility screen marks every row `HUMAN_REVIEW_REQUIRED`; which
holdouts are used was decided in decision 0001, not by the screen. The
earlier 1.0.0 build `population_20261012` is superseded by
`population_20261015` (builder and config 1.1.0).

## 2.5 Replay check

`population_20261015` was rebuilt with the code of this repository from the
original cohort, genome cache and annotations. All 17 files are the same; in
the manifest only `code_commit` and `builder_sha256` differ, because the
builder gained one import line when the study left amrscan-dev.
