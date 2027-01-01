# Stage 11. Correlation structure of the gap by holdout design

What the gap follows, recomputed within and across the five holdout designs,
to answer whether the published correlations are an artifact of pooling.
Decision: [0014](../decisions/0014-ecoli-gap-correlation-structure.md).

Status: frozen, checked and reported.

Code: `bin/gap_correlation_structure.py` 1.0.0. Env: `.venv` on the
workstation. No fit is repeated and no matrix is loaded; the stage reads one
committed table.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/gap_correlation_structure_v1
CFG=benchmark/cohorts/ecoli_research_v1/gap_correlation_structure_v1.json
COMMON="--benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1
        --outdir $OUT --config $CFG"
```

### 11.1 Freeze the design

```bash
.venv/bin/python bin/gap_correlation_structure.py freeze $COMMON
```

Output: `$CFG`, config 1.0.0, SHA-256
`724c1822460c9f4b9d303fdd4d699630653dffee7f7152d7781891ccab783847`, with the
hashes of the five frozen inputs it reads.
Check: nothing is computed by this step; the config names the decision record
and carries the bootstrap block error_decomposition_v1 uses (1,000 replicates,
seed 20261028, 95%).

### 11.2 Check the inputs and the pair scope

```bash
.venv/bin/python bin/gap_correlation_structure.py check $COMMON
```

Output: `$OUT/pair_scope.tsv` and `$OUT/gap_correlation_structure_manifest.json`.
Check: 84 pairs over 24 antimicrobials, by design lineage 24, country 16,
project 16, geography 15, temporal 13; every pair has a gap; no pair carries a
design outside the frozen list. Eleven drugs contribute a single pair and ten
contribute all five, which is why the primary interval resamples drugs.

### 11.3 Report

```bash
.venv/bin/python bin/gap_correlation_structure.py report $COMMON
```

Output: `$OUT/gap_correlations_by_subset.tsv`, 64 rows (eight predictors by
eight subsets), and `$OUT/summary.json`.
Check: on all 84 pairs the two published values come back exactly, 0.656653 for
the unseen-mechanism fraction and -0.181352 for lineage shift, which the stage
refuses to continue without; the subsets hold 84, 60, 44, 24, 16, 16, 15 and 13
pairs. In the single-design subsets each drug contributes one pair, so the two
bootstrap intervals coincide, as they should.
Output: with the lineage holdouts removed the unseen-mechanism correlation is
0.768158 [0.573574, 0.870789] by drug, permutation share 0; lineage shift is
0.042429 [-0.231300, 0.333668], permutation share 0.75.

### 11.4 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/gap_correlation_structure_v1
mkdir -p $B
cp $OUT/gap_correlations_by_subset.tsv $OUT/pair_scope.tsv $OUT/summary.json \
  $OUT/gap_correlation_structure_manifest.json $B/
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 5 files.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
