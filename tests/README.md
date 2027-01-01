# Tests

Run from the repository root after `git submodule update --init` (the study
code imports AMRScan v2.1.0 modules from `vendor/amrscan`). The benchmark,
error decomposition and representation tests need the packages in
`environment/generalisation-benchmark.txt`.

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```

CI also measures branch coverage of `bin/` with coverage.py 7.10.6:

```bash
python3 -m pip install coverage==7.10.6
python3 -m coverage run --branch --source=bin -m unittest discover -s tests -p 'test_*.py' -v
python3 -m coverage report --show-missing
```

`fixtures/tiny.fna` is a short synthetic sequence for path and no-hit plumbing
tests, not a positive AMR control. The tests for AMRScan itself (caller
wrapper, AST dataset builder, workflow) are in the AMRScan repository.

## E. coli research cohort builder

`test_ecoli_cohort.py` uses invented, offline AST/metadata archives. It covers
identity consensus, repeated and conflicting observations, nonbinary/unknown
phenotypes, analysis-specific missingness, deterministic output, source
candidate deduplication, provenance, and malformed archives. It does not claim
to reproduce a population census. The real census (10,521 PDT isolates,
162,701 AST observations) is built outside this suite from archived NCBI
exports by the scripts in `scripts/ecoli_research_v1/`, which are not unit
tested. See
[`docs/ecoli-research-cohort.md`](../docs/ecoli-research-cohort.md).

## E. coli population structure

`test_population_structure.py` uses a five-isolate synthetic PR #5 cohort,
tiny synthetic genomes, mocked NCBI packages and recorded-format `mlst` JSON and
EzClermont output. It covers FASTA statistics and QC flags, malformed/empty
FASTA, MLST statuses (assigned, novel/partial, missing, multiple, novel profile),
phylogroup statuses, SNP-cluster versions and missingness, resumable and
identity-checked genome fetching with retries, annotation provenance and reuse,
cohort hash checks, lineage and cross-tab summaries, holdout feasibility rules,
review flags, deterministic rebuilds and count reconciliation. No test needs
network access or installed MLST databases.

## E. coli genotype–phenotype baseline

`test_genotype_baseline.py` uses a six-isolate synthetic PR #5 cohort and PR #6
population build, a fixture database directory, a stand-in caller that writes
AMRFinderPlus-format reports, and the real PR #4 harmonizer. It covers mapping
validation (version, checksum, organism, study drug, duplicate and conflicting
rules, malformed rows), exact, allele- and mutation-specific rules, required
co-mutations, combination rules, partial hits, AMR versus STRESS elements,
genotype states (positive, negative, uncertain, and each unavailable reason),
caller and provenance failures that must not become negatives, resumable and
quarantining calls, the exact PR #5/#6 join and its hash checks, metrics with
hand-counted confusion tables and Wilson intervals, undefined metrics,
stratification with unknown strata and the support rule, the mapping audit,
denominator reconciliation and deterministic rebuilds. The generated mapping v1
file is also loaded and spot-checked, and mapping v2 is checked to differ from
v1 only for the ten determinants listed in decision 0003. The project-level
R/S swap of decision 0004 is tested on the build (conflicts and other projects
untouched, counts in the summary and manifest) and on the correction table
checks, and the QC label check is tested on a small inverted project. No test runs
AMRFinderPlus.

## E. coli generalisation benchmark

`test_generalisation_benchmark.py` needs the packages in
`environment/generalisation-benchmark.txt` (numpy, scipy, scikit-learn,
sourmash), which CI installs. It uses invented endpoints and a 150-isolate
synthetic study with tiny random genomes. It covers deterministic, seeded and
stratified fold assignment; isolate-level, cluster-grouped and lineage CV;
country, project, geography and temporal holdouts; missing lineage, country and
year; NOT_FEASIBLE tasks for too few R or S; tier and plan gating; fold
reconciliation; leakage detection for every strategy (isolate, assembly, split
unit, component, ST, SNP cluster, country, project, years); the SNP-cluster
overlap audit and novelty flags; genome manifest schema, duplicate isolate,
assembly and genome checks; genome verification classes (missing, hash
mismatch, wrong version, unreadable) and sketch reuse; matrix pruning and
column merging; per-task feature filtering on training rows only; model
fitting, determinism, single-class failure, inner-CV choice of C, and that
test labels do not change predictions; hand-counted AUROC, AUPRC, confusion
metrics, MCC, F1 and Brier score, undefined metrics, unit-level bootstrap
reproducibility and paired drops; common and maximal cohorts; upstream hash
checks; and every command run end to end, including checkpoint reuse, the
frozen-split check and failed or stale tasks.

## E. coli error decomposition

`test_error_decomposition.py` needs the same packages. It covers the mechanism
catalogue (classes, missing locus, unknown mechanism, conflicting and duplicate
rules, wrong organism or antimicrobial, ordering, version and checksum);
representation capture on synthetic genes and codons (mutation encoded, not
encoded, sampled but pruned, wild-type only, site on either strand, promoter
mutation, ambiguous bases, site not found, acquired gene present and absent,
canonical hashing, determinism, genome hash and version checks); training
exposure, seen and unseen determinants, mutations and combinations per fold
without test information; every error category, uncertain mapping, multiple
mechanisms and phenotype flags; drug groups, upstream hashes, prediction
reconciliation, duplicate and stray predictions; AMRFinderPlus provenance
checks; mutation indicators from calls only, column alignment, the permuted
control, eligibility, gap rescue and a deterministic refit on a frozen split.
An end-to-end test runs every command on the 150-isolate synthetic study of
the generalisation benchmark tests, with a small AMRFinderPlus database,
calls, AST provenance and a mutation that only the augmented model can see,
and checks reconciliation, frozen splits, checkpoint reuse, the report tables
and that a changed config or input stops the analysis.

## Revision stages

The seven stage modules added for the revision round (decisions 0013 to 0019)
share one helper, `synthetic_study.py`, which rebuilds the 150-isolate study of
the benchmark and error decomposition tests and hands the later stages its
outputs: the frozen tasks and fits, the feature matrix, the predictions, the
fold and drop tables and the capture tables. A study is built with its own
copies of the study modules registered under their plain names, because worker
processes pickle functions by module name; the caller's registrations are put
back afterwards. The end-to-end classes then run every command of their stage
against those outputs, so each stage is exercised on real upstream tables and
not on invented summaries.

### Size-matched controls

`test_size_matched_controls.py` covers the deficit rule (deficient, no deficit,
and a class balance a fold cannot supply, with its shortfall), target sharing
between tasks that ask for the same counts, control naming, seed derivation
from every part of a target, draws that are reproducible, sorted, without
replacement and never reach into the fold's test isolates, draws a fold cannot
supply, the matched and residual gap, the size share and its published-interval
condition, every status the design lists, the memory-capped runner and its
packing rate, and a control counted as not run rather than assumed. The
end-to-end class runs freeze, check, plan, run and report; the frozen design
asks for 20 draws of each control and the study is run with 2, which is the
smallest number that still gives a median and an interval.

### Gap correlation structure

`test_gap_correlation_structure.py` works on synthetic pair tables. It covers
the design and subset filters, upstream hashing and change detection, scope
errors, the rank correlation, usable pairs, the bootstrap at both units, the
permutation share and the interval, and every stage and command line.

### Coefficient audit

`test_coefficient_audit.py` covers the phi coefficient against hand-computed
values, including a pair co-occurring in more than 127 isolates, which an int8
dot product would wrap; the strongest indicator by name; the four feature
classes; the weight shares and their positive-only variants, including a fit
with no weight and one with only negative weight; the positional attribution
read from the capture table; carriage and sequence types read from the
endpoints. The end-to-end class runs freeze, check, run and report over the
study, with sequence types added to its endpoints, and checks that each refit
reproduced the frozen record's C, feature count, vocabulary hash and non-zero
count, that a doctored record stops the audit, that a second run reuses the
fits, and that the process pool gives the same coefficients as the serial run.

### Transductive filter check

`test_transductive_filter_check.py` covers the design that removes both
cohort-wide feature steps and the configs that keep one, the pilot's choice of
tasks across training sizes, the gap between the random and holdout AUROC under
each matrix, and the quantiles. The end-to-end class runs freeze (twice, to
reach the "already exists and differs" branch), check, matrix, pilot, run and
report, and checks that the rebuilt matrix keeps every observed feature
unmerged, that a matrix which pruned or merged is refused, that the pilot
repeats a fit whose checkpoint carries no memory figure, and that a refit on
another split or a published AUROC that does not reproduce stops the report.

### Label and project sensitivity

`test_label_sensitivity.py` covers both arms (the project dropped, and its
uncorrected labels restored), the fold and pooled tables, the comparator
assembly and its missing-fold and unfitted-holdout cases, the fold-level total
variation distance at full precision, every config failure mode, and the packed
runner's memory cap and rate. The end-to-end class runs freeze, check, tasks,
run for both arms and report, with the study's project standing in for
PRJNA1322038 and the published correlations pinned to the study's own.

### Second and third model family

`test_model_family.py` covers the family blocks, the pilot, the paired contrast
and its resampled interval, and the reproduction gate that makes the refitted
L1 family reproduce the published gaps before another family is read. LightGBM
is not installed in the test environment and is not installed by CI, so that
family's fits are stood in for by perturbed L1 predictions; the stand-in is
named as such in the module docstring and nothing in the suite claims to test
that library.

### Allele capture

`test_allele_capture.py` builds a small synthetic reference database: four
families of three alleles each, with a pair that share every 31-mer, a pair that
differ at one base, one sequence carrying an ambiguity code, and feature spaces
built so that a density keeps all, half or none of the sampled hashes. It
covers the spectrum class read from a product name, the reference index and a
family with no allele, the kept-hash lookup, separability in both directions
with each reason a pair can fail for, the spectrum contrast, the caller's own
allele resolution, the call summary and the rescue bridge. The end-to-end class
runs freeze, check, run and report, with the study supplying the common cohort
the calls are scoped to, and checks that an unsorted feature space is refused.

### Harmonised breakpoints

`test_harmonised_breakpoints.py` covers the interval machinery that turns a
reported MIC into a set of possible values: both readings of the strict
inequalities, the intersection of several observations and the cases where it
is empty, and the adjudication of an interval against a drug's breakpoints,
including the drugs whose standard defines no middle category. It covers the
endpoint label table over every status the stage can record, the concordance
counts and standard shares, the independent check of correction PC0001 against
both label versions, the census readers, every config failure mode and the two
arm definitions. The end-to-end class runs freeze, check, adjudicate, tasks,
run for both arms and report against a census built to reproduce the synthetic
study's own labels, with a fixed handful of endpoints placed in each exceptional
status so the counts are known. The study's two drugs stand in for the panel,
and the census also holds endpoints of drugs outside it so the readers' filter
is exercised. The three-way decomposition of each gap is covered twice over: by
unit tests of the helper that puts the submitted labels back on an arm's own
endpoints, and end to end by checking that the scope, label and refit effects
add up to the move in the gap, and that a run with no published predictions
leaves every one of them blank while the arm's own gaps still compute.
