# 02 Population structure

Genomes, assembly QC, MLST, Clermont phylogroup, SNP clusters and the
lineage, country, project and time groups for the holdouts. Guide:
[docs/ecoli-population-structure.md](../ecoli-population-structure.md).

Code: amrscan-dev `397329bf8244` (here `e56ef2a10dea`), builder and config
1.1.0. Envs: `.venv`; `$REPO/.conda/population` (mlst 2.33.0 with the
ecoli_achtman_4 scheme of database 2025-12-29 and blastn 2.17.0+;
ezclermont 1.0.0), from `environment/locks/population-structure-osx-arm64.explicit.txt`.

Reconstructed from the population guide and `population_manifest.json`.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
PR5=$DS/ast_census_20261012/processed
PR5_MANIFEST=21348c7da115dc0306db07d32839bd91263328a2409c4a1fb65cce8b327d3caf
ENV_BIN="$REPO/.conda/population/bin"
```

### 2.1 Check the cohort input

```bash
(cd "$PR5" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 "$PR5/cohort_manifest.json"     # must print $PR5_MANIFEST
```

### 2.2 Download the genomes

Output: `$DS/genome_cache/<GCA>/` with `genome.fna` and `provenance.json`
per assembly. The fetch record
`benchmark/cohorts/ecoli_research_v1/genome_fetch_log.jsonl` has three runs: a
20-genome trial, its rerun from the cache, then the full set (10,501
downloaded and 20 cached, no failures).

```bash
.venv/bin/python bin/population_structure.py fetch-genomes \
    --cohort "$PR5" --cache $DS/genome_cache --workers 3
```

Each assembly comes from the NCBI Datasets v2 API
(`/genome/accession/<GCA>/download`) and is checked for the exact versioned
accession, the BioSample of the isolate and the organism. At most three
requests at a time. Resumable: a rerun skips genomes already in the cache.
Check: `benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv` lists the
SHA-256 of every genome; stage 04 stops if any cached genome differs from it.

### 2.3 MLST

```bash
.venv/bin/python bin/population_structure.py annotate --tool mlst \
    --cohort "$PR5" --cache $DS/genome_cache --env-bin "$ENV_BIN" --workers 6
```

### 2.4 Clermont phylogroup

```bash
.venv/bin/python bin/population_structure.py annotate --tool phylogroup \
    --cohort "$PR5" --cache $DS/genome_cache --env-bin "$ENV_BIN" --workers 3
```

Steps 2.3 and 2.4 write one result per genome into the cache and skip genomes
whose result still matches.

### 2.5 Build the population tables

```bash
.venv/bin/python bin/population_structure.py build \
    --cohort "$PR5" --cache $DS/genome_cache --outdir $DS/population_20261015 \
    --expected-cohort-manifest-sha256 $PR5_MANIFEST --workers 6
```

Output: `$DS/population_20261015/`, 17 files in its `SHA256SUMS`, 10,521
isolates (genome QC 10,500 pass and 21 warning). The earlier 1.0.0 build
`population_20261012` is superseded and is not used by any later stage.
To rebuild, give a new `--outdir` and compare with the original:

```bash
.venv/bin/python scripts/runbook/compare_outputs.py $DS/population_20261015 <new outdir>
```

Check: rebuilt with the code of this repository from the original cohort,
genome cache and annotations, all 17 files are the same as the original
(the manifest compared without `generated_at`, `code_commit` and
`builder_sha256`).
