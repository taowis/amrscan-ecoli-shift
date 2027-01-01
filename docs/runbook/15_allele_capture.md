# 15. Allele-level capture in the beta-lactamase families

Whether the FracMinHash feature spaces retain the 31-mers that separate one
beta-lactamase allele from another, at four densities, with the caller's own
allele resolution reported alongside.
Decision: [0019](../decisions/0019-ecoli-allele-capture.md).
Findings: [analysis log 15](../analysis_log/15_allele_capture.md).

Code: `bin/allele_capture.py` 1.0.0. Env: `.venv` on the workstation. Nothing
here refits a model and nothing here rewrites a published table. The feature
spaces of stage 07 and the determinant calls of stage 06 are read as they stand
and their hashes are pinned in the config.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/allele_capture_v1
CFG=benchmark/cohorts/ecoli_research_v1/allele_capture_v1.json
DB=datasets/amrfinderplus-db/latest
IN="--decomposition $DS/error_decomposition_v1 --representation $DS/representation_sensitivity_v1
    --database $DB"
```

### 15.1 Freeze the design

```bash
.venv/bin/python bin/allele_capture.py freeze --config $CFG $IN
```

Output: `$CFG`, config 1.0.0, SHA-256
`369568c23ad89bae3bcf9a7c9f743fd32ff579ac6109b0a772ca23008efac151`, holding the
hashes of the thirteen frozen inputs: the three upstream configs, the reference
CDS file and the family hierarchy of the AMRFinderPlus 2026-08-07.1 database,
the determinant calls, the published capture summary, the stage 07 gap rescue
table, and the kept-hash and pattern arrays of the four feature spaces.
Check: nothing is computed by this step.

### 15.2 Check the inputs and the reference index

```bash
.venv/bin/python bin/allele_capture.py check --config $CFG --outdir $OUT $IN
```

Output: `$OUT/allele_capture_manifest.json`.
Check: 233 blaTEM, 267 blaCTX-M, 207 blaCMY and 216 blaSHV reference alleles.
Spectrum classes read from the product names: blaTEM 93 extended-spectrum, 46
broad-spectrum, 94 unqualified; blaSHV 49, 74, 87 and 6 inhibitor-resistant;
blaCMY 20 extended-spectrum, 7 inhibitor-resistant, 180 unqualified; blaCTX-M
265 extended-spectrum and 2 inhibitor-resistant.

### 15.3 Separability per allele and density

```bash
.venv/bin/python bin/allele_capture.py run --config $CFG --outdir $OUT $IN
```

Output: `$OUT/allele_index.tsv`, `allele_separability.tsv`,
`unseparated_pairs.tsv`, `spectrum_separability.tsv`.
Check: 923 alleles, 3,692 separability rows (4 families by 4 densities),
2,624 spectrum rows (3 families by 4 densities), 229,018 unseparated ordered
pairs over all densities. The step reports, per family and density, how many
alleles are separable from every other member of the family: at scaled 200 that
is 1 of 233 blaTEM, 2 of 267 blaCTX-M, 0 of 207 blaCMY and 0 of 216 blaSHV.
Runtime is about half a minute; the step is not parallel.

### 15.4 Join to the calls and bridge to the rescues

```bash
.venv/bin/python bin/allele_capture.py report --config $CFG --outdir $OUT $IN \
    --benchmark $DS/generalisation_v1 \
    --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
```

Output: `$OUT/catalogue_resolution.tsv`, `called_allele_summary.tsv`,
`rescue_bridge.tsv`, `summary.json`.
Check: 7,850 study isolates, which is the common cohort of the published
benchmark; 870 cefazolin-resistant and 656 cefepime-resistant isolates; 9 gap
rescue rows read for the two drugs at scaled 50. Every allele symbol called is
present in the reference index, so `alleles_not_in_reference` is NA in every row.

### 15.5 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/allele_capture_v1
mkdir -p $B
cp $OUT/allele_index.tsv $OUT/catalogue_resolution.tsv $OUT/allele_separability.tsv \
   $OUT/unseparated_pairs.tsv $OUT/spectrum_separability.tsv $OUT/called_allele_summary.tsv \
   $OUT/rescue_bridge.tsv $OUT/summary.json $OUT/allele_capture_manifest.json $B/
gzip -nf $B/unseparated_pairs.tsv $B/allele_separability.tsv $B/spectrum_separability.tsv
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 10 files, 1.4 MB.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
