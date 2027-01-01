# 01 Cohort

## 1.1 Candidate list

The candidate population is the isolates export of NCBI Pathogen Detection
for `scientific_name:"Escherichia coli" AND AST_phenotypes:* AND asm_acc:GCA_*`.
It has 21,042 rows but only 10,521 distinct versioned PDT accessions: every
isolate appears twice, once per pipeline row, so 21,042 is not an isolate
count. The archived file has SHA-256 `66eee196...ae3f9e1` and is the fixed
starting point of every later stage.

## 1.2 AST batches

`asm_acc` exists only in the isolates collection, so the same query returns no
rows from the AST collection. AST and isolate metadata were therefore exported
by exact `target_acc`, in 106 batches of up to 100 PDTs in numeric PDT order.
Every batch returned on the first attempt, matched its count request and an
unchanged recount, held no PDT outside the batch and left no PDT without AST
rows. Together: 162,701 AST rows and 21,042 isolate rows. `ast_dataset.py
download` with the candidate-list query is not usable here: it returns a
header-only AST table.

## 1.3 to 1.5 Snapshot, identities and validation

The batches were concatenated byte for byte into the single AST table the
snapshot format allows, with a per-batch record. The snapshot validated with
107 source files and 10,521 assembly-linked isolates.

## 1.6 Cohort

162,629 isolate and antimicrobial endpoints over 10,521 isolates. Source
category: human 4,096, animal 1,515, food 528, unknown 4,382. "Unknown" is a
category value, so 42% of isolates have no usable source even though the
missingness table reports the field as complete. Host is missing for 32% and
SNP cluster for 61%. All 92 antimicrobial rows stay `HUMAN_REVIEW_REQUIRED`;
no drug panel or threshold is set at this stage and no genotype is read. The
cohort is a census of submitted phenotypes, dominated by US and Canadian
surveillance, not a sample of E. coli in general.

## 1.6 Replay check

The cohort was rebuilt from the archived snapshot with the code of this
repository. All 13 files are the same as the original build; the only field
that differs is `code_commit` in `cohort_manifest.json`, because the
original build ran in amrscan-dev. Two later edits to `bin/ecoli_cohort.py`
(country lists skip missing values; the inventory reads `taxid`) change no
table of this cohort.

Consequence for replay: stage 02 checks the SHA-256 of
`cohort_manifest.json`, so a rebuilt manifest does not pass it. An exact
replay keeps the original `processed/` directory as the input of stage 02.
