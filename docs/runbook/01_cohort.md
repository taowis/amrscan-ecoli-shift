# 01 Cohort

From the NCBI Pathogen Detection index to the cohort tables: 10,521 isolates
and 162,629 isolate and antimicrobial endpoints. Guide:
[docs/ecoli-research-cohort.md](../ecoli-research-cohort.md).

Code: amrscan-dev `a39b39ec8f35` (here `9bbfc4014404`). Env: `.venv` (stdlib
and the packages in `environment/generalisation-benchmark.txt`).

### 1.1 Export the candidate list

Reconstructed from `datasets/ncbi_ast_manual/ecoli_ast_assembly_candidate_list_20261011/request.tsv`
and its README. The response headers of the export are kept in `headers/`
next to the file.

The export is the isolates collection of the Pathogen Detection Isolates
Browser (https://www.ncbi.nlm.nih.gov/pathogens/isolates/) for the query
`scientific_name:"Escherichia coli" AND AST_phenotypes:* AND asm_acc:GCA_*`,
with the columns target_acc, biosample_acc, asm_acc, scientific_name, strain,
erd_group and bioproject_acc. The URL below is the one recorded in
`request.tsv` for the original export:

```bash
cd "$REPO"
out=datasets/ncbi_ast_manual/ecoli_ast_assembly_candidate_list_<new date>
mkdir -p "$out/headers"
curl -fsS -D "$out/headers/isolates.headers" -o "$out/isolates_candidates.tsv" \
  'https://www.ncbi.nlm.nih.gov/pathogens/pathogens-srv/?action=solr2txt&q=%5Bdisplay%28%29%5D.from%28isolates%29.usingschema%28%2Fschema%2Fpathogen%29.matching%28q%3D%3D%22scientific_name%253A%2522Escherichia%2520coli%2522%2520AND%2520AST_phenotypes%253A%252A%2520AND%2520asm_acc%253AGCA_%252A%22%29&fields=target_acc%7Ctarget_acc%2Cbiosample_acc%7Cbiosample_acc%2Casm_acc%7Casm_acc%2Cscientific_name%7Cscientific_name%2Cstrain%7Cstrain%2Cerd_group%7Cerd_group%2Cbioproject_acc%7Cbioproject_acc&filename=isolates.tsv&type=tsv&nolimit=on'
shasum -a 256 "$out/isolates_candidates.tsv"
```

Output of the original export (`ecoli_ast_assembly_candidate_list_20261011`):
21,042 rows (two pipeline rows per PDT), 10,521 distinct PDT accessions,
SHA-256 `66eee1964b4777086cc32e5d0aeb914cbfa5bcf9f8f324593deae5d28ae3f9e1`.
A new export reflects the index on the day it is made. For an exact replay,
skip this step and use the archived file.

### 1.2 Fetch AST and isolate metadata in batches

Reconstructed from the cohort guide.

```bash
cd "$REPO"
census=datasets/ecoli_research_v1/ast_census_20261012
.venv/bin/python scripts/ecoli_research_v1/fetch_ast_batches.py \
  --candidates datasets/ncbi_ast_manual/ecoli_ast_assembly_candidate_list_20261011/isolates_candidates.tsv \
  --outdir "$census" > "$census/fetch.log"
```

Output: `$census/batches/` (106 batches of up to 100 PDTs by exact
`target_acc`, with response headers), `$census/batches.json` (membership,
URLs, row counts, SHA-256). The script prints one line per batch (batch,
AST rows, isolate rows, PDTs in the batch without AST rows); in the original
run every batch had 0 PDTs without AST rows, and batch 106 held the last 21
PDTs (81 AST rows, 42 isolate rows). Every batch returned HTTP 200 on the
first attempt in the original run. For an exact replay use the archived
batches and go to 1.3; a new fetch will not reproduce the counts.

### 1.3 Assemble the snapshot

```bash
.venv/bin/python scripts/ecoli_research_v1/assemble_snapshot.py "$census"
```

Stops if any batch hash, count or recount disagrees, or if batches overlap or
miss a PDT. Output: `$census/snapshot/`.

### 1.4 Audit identities

```bash
.venv/bin/python scripts/ecoli_research_v1/audit_identity.py "$census" \
  datasets/ncbi_ast_manual/ecoli_ast_assembly_candidate_list_20261011/isolates_candidates.tsv
```

Output: `$census/identity_audit.json` (kept from the original run).

### 1.5 Validate the snapshot

```bash
.venv/bin/python vendor/amrscan/bin/ast_dataset.py validate --snapshot "$census/snapshot" \
  > "$census/ast_validate.json"
```

Output: `$census/ast_validate.json`, 107 source files listed.

### 1.6 Build the cohort

```bash
.venv/bin/python bin/ecoli_cohort.py build \
  --snapshot "$census/snapshot" \
  --config benchmark/cohorts/ecoli_research_v1/cohort_config.json \
  --outdir "$census/processed"
```

Output directories are immutable: to rebuild, use a new `--outdir`, for
example `"$(mktemp -d)/processed"`, and compare:

```bash
.venv/bin/python scripts/runbook/compare_outputs.py "$census/processed" <new outdir>
```

Check: the original `processed/` has 13 files in `SHA256SUMS`; 10,521
candidate isolates. Rebuilt with the code of this repository, all 13 files
are the same as the original, except that `cohort_manifest.json` records the
commit it was built from (`code_commit`). The next stage checks the manifest's
SHA-256 (`21348c7da115dc0306db07d32839bd91263328a2409c4a1fb65cce8b327d3caf`),
so for an exact replay keep the original `processed/` as the input of stage
02; a rebuilt one needs its own manifest hash passed to stage 02.

`bin/ecoli_cohort.py` changed twice after the original build: country lists
in `antimicrobial_summary.tsv` skip missing values, and the candidate
inventory reads `taxid` when present. The rebuild above shows that neither
changes any table of this cohort.
