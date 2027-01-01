# Stage 17. Harmonised breakpoints

Every endpoint's label re-derived from its MIC values under the
Enterobacterales criteria FDA recognises, and the analysis refitted on the
result, once with the intermediate endpoints dropped and once with them called
resistant. Both arms re-derive the drug tiers, the cohort and the splits; the
feature matrix and the per-task filter are unchanged.
Decision: [0020](../decisions/0020-ecoli-harmonised-breakpoints.md).

Status: complete.

Code: `bin/harmonised_breakpoints.py` 1.0.0, on top of
`bin/label_sensitivity.py` 1.0.0 and `bin/generalisation_benchmark.py` 1.1.0.
Env: `.venv` on the workstation for the freeze, the checks, the adjudication,
the task derivation and the report; `.venv-gadi` at the national facility for
the fits.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/harmonised_breakpoints_v1
CFG=benchmark/cohorts/ecoli_research_v1/harmonised_breakpoints_v1.json
COMMON="--benchmark $DS/generalisation_v1 --outdir $OUT --config $CFG"
FITS="--population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024"
CENSUS="--census $DS/ast_census_20261012/processed"
```

### 17.1 Read the criteria from the standards

The breakpoints are not downloaded. They are read from the standards and typed
into `bin/harmonised_breakpoints.py` as the `BREAKPOINTS` table, which the
freeze step writes into the config.

1. Open <https://www.fda.gov/drugs/development-resources/antibacterial-susceptibility-test-interpretive-criteria>
   in a browser. The page lists every antibacterial drug, whether FDA
   recognises a criteria standard for it, and whether FDA lists exceptions or
   additions. It carries no numbers of its own: FDA recognises CLSI M100 in
   full and publishes only the departures from it.
2. Open the per-drug page of each of the 24 benchmark drugs that the table
   marks as having exceptions or additions, and record every entry that names
   Enterobacterales. The pages are at
   `https://www.fda.gov/drugs/development-resources/<drug>-<route>-products`.
3. Open <https://clsi.org/micro-free>, which redirects to the CLSI Micro Free
   portal. Guest access is free and read-only and asks for an email address, a
   country and a sector. Open `CLSI M100 ED36:2026` and read
   `Table 2A-1. Zone Diameter and MIC Breakpoints for Enterobacterales
   (excluding Salmonella and Shigella spp.)`.
4. Enter each drug's susceptible and resistant MIC breakpoints, the middle
   category where the standard defines one, and the row the value came from.

Output: the `BREAKPOINTS` and `NO_CRITERIA` tables in the module.
Check: the table covers exactly the 24 drugs of the published study. The
adjudication step stops if the two sets differ in either direction.
Notes: the only FDA exception that changes an Enterobacterales MIC criterion
is cefoxitin, where FDA sets 4, 8 and 16 against the CLSI 8, 16 and 32. FDA
does not recognise the CLSI cefazolin criteria for uncomplicated urinary tract
infection, so only the systemic criteria are used. Streptomycin has no
Enterobacterales MIC criteria in M100 and ceftiofur is not in the human table.

### 17.2 Freeze the design

```bash
.venv/bin/python bin/harmonised_breakpoints.py freeze $COMMON $FITS $CENSUS \
  --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1
```

Output: `$CFG`, config 1.0.0, SHA-256
`dfc3d9df4edd803e34ab224db2f1c3406b730db1d80e52311909c89c82455f52`, holding the
breakpoints, the adjudication rule, the two arm definitions, the hashes of the
frozen inputs and the published values the stage must reproduce before it
compares anything.
Check: nothing is computed by this step.

### 17.3 Check the inputs and reproduce the published values

```bash
.venv/bin/python bin/harmonised_breakpoints.py check $COMMON $FITS $CENSUS \
  --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1
```

Output: `$OUT/harmonised_breakpoints_manifest.json` and
`$OUT/published_variables.tsv`, 84 drug and holdout pairs.
Check: 532 published tasks are found (lineage 120, random 120, random_cluster
120, project 95, country 49, geography 15, temporal 13) and every one of the 84
pairs matches the committed tables to six decimals. The two correlations come
back as 0.656653 and -0.181352, the published values exactly. The stage stops
here on any difference.

### 17.4 Re-adjudicate every endpoint from its MIC values

```bash
.venv/bin/python bin/harmonised_breakpoints.py adjudicate $COMMON $FITS $CENSUS
```

Output: `$OUT/endpoint_labels.tsv`, one row per study endpoint, and
`$OUT/label_concordance.tsv`, one row per drug.
Check: 109,865 endpoints are adjudicated. 97,343 resolve, 5,773 do not, 5,458
belong to the two drugs without criteria, 1,286 carry no MIC and 5 have
observations that contradict each other. The harmonised arm keeps 96,071
endpoints and the intermediate-as-resistant arm 97,343. Of the 1,765 resolved
endpoints of the project whose labels correction PC0001 swapped, 1,763 match
the corrected label and 2 match the original.

### 17.5 Derive each arm's plan, cohort and splits

```bash
.venv/bin/python bin/harmonised_breakpoints.py tasks $COMMON $FITS
```

Output: `$OUT/plan_comparison.tsv` and, per arm,
`$OUT/arms/<arm>/task_scope.tsv`.
Check: the harmonised arm has 477 tasks over 22 antimicrobials and 7,926
isolates, the intermediate-as-resistant arm 490 tasks over 22 antimicrobials
and 7,927 isolates. Streptomycin and ceftiofur leave the study in both arms;
cefazolin and levofloxacin move from primary to secondary; tobramycin moves
from secondary to primary in the second arm only.

### 17.6 Build the environment at the national facility

```bash
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/harmonised_breakpoints/sync_to_gadi.sh
ssh gadi.nci.org.au
cd /scratch/qn73/$USER/Projects/amrscan-ecoli-shift
bash scripts/gadi/harmonised_breakpoints/setup_env.sh
```

Output: `.venv-gadi` and
`$OUT/logs/gadi_environment.txt`.
Check: the setup step asserts scikit-learn 1.7.2, the version the published
run used.

### 17.7 Fit both arms

```bash
for ARM in harmonised intermediate_resistant; do
  qsub -P qn73 -l storage=scratch/qn73 -v ARM=$ARM,WORKERS=28,MEM_GB=256 \
    -o datasets/ecoli_research_v1/harmonised_breakpoints_v1/logs/hb-$ARM.log \
    scripts/gadi/harmonised_breakpoints/run.pbs
done
```

Output: per arm, `$OUT/arms/<arm>/fits/tasks/*.json` and `.tsv`, and
`$OUT/arms/<arm>/run_record.json`.
Check: each arm's run record reports every task as a success and no failure.
The run refuses to start unless the splits it rebuilds match the scope hashes
written by 17.5. The job is resumable: a resubmission reuses every fit whose
checkpoint carries the right split hash.

### 17.8 Bring the fits back and report

```bash
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/harmonised_breakpoints/sync_from_gadi.sh
.venv/bin/python bin/harmonised_breakpoints.py report $COMMON $FITS
```

Output: `$OUT/gap_comparison.tsv`, `$OUT/correlations.tsv`,
`$OUT/summary.json` and, per arm, `$OUT/arms/<arm>/fold_variables.tsv`.
Check: the report refuses any fit whose checkpoint carries a split hash other
than the one it rebuilds, so a stale fit cannot enter the comparison. Each row
of `gap_comparison.tsv` carries the published gap, the same model's gap on the
arm's endpoints under the submitted labels, the same model's gap under the
arm's labels and the refitted gap, with the three differences between them, so
the move in a gap can be read as what re-adjudication dropped, what it renamed
and what the refit did. The three differences sum to `delta_of_delta`. A fold
whose test isolates the published run did not all predict has no relabelled
value and no decomposition; one pair of the harmonised arm and four of the
other are in that position, each because the arm gave a project both phenotypes
that the published run did not.

### 17.9 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/harmonised_breakpoints_v1
mkdir -p $B
cp $OUT/gap_comparison.tsv $OUT/correlations.tsv $OUT/label_concordance.tsv \
   $OUT/plan_comparison.tsv $OUT/published_variables.tsv $OUT/endpoint_labels.tsv \
   $OUT/summary.json $OUT/harmonised_breakpoints_manifest.json $B/
for a in harmonised intermediate_resistant; do
  cp $OUT/arms/$a/task_scope.tsv $B/task_scope_$a.tsv
  cp $OUT/arms/$a/fold_variables.tsv $B/fold_variables_$a.tsv
  cp $OUT/arms/$a/run_record.json $B/run_record_$a.json
done
gzip -nf $B/endpoint_labels.tsv $B/task_scope_harmonised.tsv \
  $B/task_scope_intermediate_resistant.tsv $B/fold_variables_harmonised.tsv \
  $B/fold_variables_intermediate_resistant.tsv $B/run_record_harmonised.json \
  $B/run_record_intermediate_resistant.json
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 15 files, 576 KB. The 967 fit records stay out of the repository.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
