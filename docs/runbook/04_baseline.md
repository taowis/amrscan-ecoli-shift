# 04 AMRFinderPlus calls and the determinant baseline

AMRFinderPlus calls for every genome, the curated determinant rules of
mapping v1 read against the phenotypes, the label check that found one
project with R and S reversed, and the corrected baseline that every later
stage uses. Guide:
[docs/ecoli-genotype-phenotype-baseline.md](../ecoli-genotype-phenotype-baseline.md).
Decision: [0004](../decisions/0004-ecoli-phenotype-label-correction.md).

Envs: `$REPO/.conda/amrfinder` (AMRFinderPlus 4.2.7) on `PATH`; `.venv`.

```bash
cd "$REPO"
export PATH="$REPO/.conda/amrfinder/bin:$PATH"
DS=datasets/ecoli_research_v1
CALLS=$DS/amrfinder_calls_4.2.7_db2026-08-07.1
DB=datasets/amrfinderplus-db/2026-08-07.1
```

### 4.1 Call every genome

Code: amrscan-dev `6b126fc15f38` (here `5826ccc27cff`). Reconstructed from
`benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261018/call_run.json`.

```bash
.venv/bin/python bin/genotype_baseline.py call \
  --population $DS/population_20261015 --cache $DS/genome_cache \
  --calls $CALLS --database $DB --workers 8
```

Each isolate is called through the AMRScan wrapper
(`vendor/amrscan/bin/amrscan.py call`, then `harmonize`) with
`--organism Escherichia --ident_min -1 --coverage_min 0.5
--translation_table 11 --report_all_equal --print_node`, nucleotide input,
one thread per call. The original run used 4 workers at first and then 8 on
an Apple M4 with 16 GB, with genomes and calls on an external drive; it was
stopped and resumed several times. A call is reused only if its provenance
matches the genome hash, database fingerprint, caller version and options,
and re-harmonising the raw report gives the stored file byte for byte;
anything else is moved to `$CALLS/.quarantine/` and called again.

Output: `$CALLS/<isolate>/` (raw report, harmonised report, AMRFinderPlus
log, provenance) and `$CALLS/call_log.jsonl`.
Check: 10,521 isolates, all `success`; 0 failed, 0 provenance mismatch,
0 harmonisation failed. 22 partial outputs from interrupted sessions were
quarantined and redone. The last session reused 4,362 calls and made 6,159.
Then run the isolate control from 3.3.

### 4.2 First baseline build (labels as submitted)

```bash
.venv/bin/python bin/genotype_baseline.py build \
  --processed $DS/ast_census_20261012/processed --population $DS/population_20261015 \
  --calls $CALLS --database $DB --outdir $DS/genotype_baseline_20261018 --workers 8
```

Output: `$DS/genotype_baseline_20261018/`; the small tables are committed in
`benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261018/`.
This build was made with builder 1.0.0 (amrscan-dev `6b126fc15f38`), before
the label correction existed. The builder in this repository is 1.1.0: it
adds two columns to the endpoint table and reads the corrections from
`baseline_config.json`, so it cannot rebuild 20261018 exactly. The build is
kept as the record of the uncorrected labels; no later stage reads it.

### 4.3 Label check on the first build

```bash
.venv/bin/python scripts/ecoli_research_v1/baseline_qc.py \
  --baseline $DS/genotype_baseline_20261018 \
  --processed $DS/ast_census_20261012/processed \
  --outdir benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261018/qc
```

For each project and antimicrobial with at least 3 R and 3 S MIC
observations, compares the median MIC of R and S records; uses the submitted
MICs and labels only. Output: `qc/phenotype_label_check.tsv`,
`qc/discordance_concentration.tsv`, `qc/metrics_without_flagged_projects.tsv`,
`qc/qc_summary.json`.
Check: PRJNA1322038 has the R median below the S median for 26 of 26
antimicrobials; the other 21 projects that report MICs have 0.

### 4.4 Correction table

Manual step, recorded in decision 0004. The table
`benchmark/cohorts/ecoli_research_v1/phenotype_corrections_v1.tsv` has one
row, `PC0001`: swap R and S for all binary endpoints of PRJNA1322038. Its
SHA-256 is written into `phenotype_corrections` of `baseline_config.json` and
`baseline_config_mapping_v2.json`, and the builder stops if the table changes.

```bash
shasum -a 256 benchmark/cohorts/ecoli_research_v1/phenotype_corrections_v1.tsv
# a8a92d9cb1a603aa50601ae558d7cc9176674fe146cf9f96222d5ccaedd2eb71
```

### 4.5 Corrected baseline (used by every later stage)

Code: amrscan-dev `9f1b742c5c98` (here `bcc79951797b`), builder 1.1.0.

```bash
.venv/bin/python bin/genotype_baseline.py build \
  --processed $DS/ast_census_20261012/processed --population $DS/population_20261015 \
  --calls $CALLS --database $DB --outdir $DS/genotype_baseline_20261024 --workers 8
```

Output: `$DS/genotype_baseline_20261024/`; 3,281 endpoints corrected, 2,041
of them metric-eligible. To rebuild, give a new `--outdir` and compare:

```bash
.venv/bin/python scripts/runbook/compare_outputs.py \
  benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261024 <new outdir>
```

Check: rebuilt with the code of this repository from the original calls, all
14 files listed in `SHA256SUMS` are the same.

### 4.6 Label check on the corrected build

```bash
.venv/bin/python scripts/ecoli_research_v1/baseline_qc.py \
  --baseline $DS/genotype_baseline_20261024 \
  --processed $DS/ast_census_20261012/processed \
  --outdir benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261024/qc \
  --corrections benchmark/cohorts/ecoli_research_v1/phenotype_corrections_v1.tsv
```

Check: no antimicrobial of PRJNA1322038 is inverted after the swap; 3 of its
3,281 R/S MIC observations remain on the wrong side of the other group's
median (`qc/corrected_mic_out_of_order.tsv`).

### 4.7 Mapping v2 baselines (exploratory)

```bash
.venv/bin/python bin/genotype_baseline.py build \
  --processed $DS/ast_census_20261012/processed --population $DS/population_20261015 \
  --calls $CALLS --database $DB \
  --config benchmark/cohorts/ecoli_research_v1/baseline_config_mapping_v2.json \
  --outdir $DS/genotype_baseline_20261024_mapping_v2 --workers 8
```

Output: committed summary in
`benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261024/mapping_v2/`.
The 20261018 build has a mapping v2 counterpart in the same way
(`genotype_baseline_20261018/mapping_v2/`), made with builder 1.0.0.
Mapping v2 was informed by this cohort and is never used as the comparison
baseline.

### 4.8 Alternative: the same calls on NCI Gadi

The calls used in the study were made on the workstation (4.1). The scripts
in `scripts/gadi/` run the same calls on one Gadi `normal` node and are
described step by step in [scripts/gadi/README.md](../../scripts/gadi/README.md).
In short, with `qn73` standing for your project:

```bash
# workstation
scripts/gadi/pack_inputs.sh
rsync -av datasets/gadi_inputs_*.tar* $USER@gadi-dm.nci.org.au:/scratch/qn73/$USER/amrscan/
# Gadi login node
cd /scratch/qn73/$USER/amrscan && sha256sum -c gadi_inputs_*.tar.sha256
git clone --recurse-submodules https://github.com/taowis/amrscan-ecoli-shift.git
cd amrscan-ecoli-shift && tar -xf ../gadi_inputs_*.tar
export PROJECT=qn73 && scripts/gadi/setup_login.sh
qsub -P qn73 -l storage=scratch/qn73+gdata/qn73 scripts/gadi/fetch_genomes.pbs
qsub -P qn73 -l storage=scratch/qn73+gdata/qn73 scripts/gadi/amrfinder_calls.pbs
qsub -P qn73 -l storage=scratch/qn73+gdata/qn73 -v BASELINE_TAG=gadi scripts/gadi/build_baseline.pbs
```

`amrfinder_calls.pbs` first calls the control isolate and stops (exit code 3)
if its raw report differs from the PR #4 report. The input bundle of the
original preparation is `datasets/gadi_inputs_20261017.tar` with its
`.sha256`.
