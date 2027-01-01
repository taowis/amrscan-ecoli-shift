# Data

Nothing under `datasets/` is committed. The committed run records under
`benchmark/cohorts/ecoli_research_v1/` hold the hashes, counts and manifests
each stage checks, so a rebuilt directory can be compared with the one used
for the manuscript. All inputs are public.

| Local directory | Contents | Source | Version / access date | How to obtain |
| --- | --- | --- | --- | --- |
| `datasets/ncbi_ast_manual/ecoli_ast_assembly_candidate_list_20261011/` | Isolate metadata export, query `scientific_name:"Escherichia coli" AND AST_phenotypes:* AND asm_acc:GCA_*` (21,042 rows, 10,521 PDT accessions) | NCBI Pathogen Detection Isolates Browser, https://www.ncbi.nlm.nih.gov/pathogens/isolates/ | 2026-10-11, SHA-256 `66eee196…ae3f9e1` | [docs/ecoli-research-cohort.md](../docs/ecoli-research-cohort.md), section Source |
| `datasets/ecoli_research_v1/ast_census_20261012/` | AST and isolate metadata exported in 106 batches by `target_acc`, and the cohort build | NCBI Pathogen Detection | 2026-10-11 | `scripts/ecoli_research_v1/fetch_ast_batches.py`, `assemble_snapshot.py`, then `bin/ecoli_cohort.py`; [cohort guide](../docs/ecoli-research-cohort.md) |
| `datasets/ecoli_research_v1/genome_cache/` | 10,521 GenBank assemblies with per-genome `provenance.json` | NCBI Datasets v2 API, `/genome/accession/<GCA>/download` | listed per genome in `benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv` and `genome_fetch_log.jsonl` | `bin/population_structure.py fetch-genomes`; [population guide](../docs/ecoli-population-structure.md), section Assembly retrieval |
| `datasets/ecoli_research_v1/population_20261015/` | QC, MLST, phylogroup, SNP clusters and holdout groups | derived | 2026-10-15 | `bin/population_structure.py build` |
| `datasets/amrfinderplus-db/2026-08-07.1/` | AMRFinderPlus database | NCBI FTP, https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/ | 2026-08-07.1 | `vendor/amrscan/scripts/fetch_amrfinder_db.sh 2026-08-07.1 datasets/amrfinderplus-db` |
| `datasets/ecoli_research_v1/amrfinder_calls_4.2.7_db2026-08-07.1/` | AMRFinderPlus 4.2.7 calls for every genome (439 MB, 42,107 files) | derived, workstation run | see `benchmark/cohorts/ecoli_research_v1/genotype_baseline_20261018/call_run.json` | `bin/genotype_baseline.py call` (command in `call_run.json`); [scripts/gadi/README.md](../scripts/gadi/README.md) runs the same calls on Gadi |
| `datasets/ecoli_validation/` | Control isolate PDT000041778.1 report used to check the Gadi environment | AMRScan validation run | — | [AMRScan docs/amrfinder-validation.md](https://github.com/taowis/amrscan/blob/v2.1.0/docs/amrfinder-validation.md) |
| `datasets/mapping_sources/resfinder_db-4.7.2/`, `pointfinder_db-4.7.2/` | ResFinder and PointFinder phenotype tables for the determinant mapping | https://bitbucket.org/genomicepidemiology/resfinder_db, https://bitbucket.org/genomicepidemiology/pointfinder_db | tag `resfinder-4.7.2`, commits `852f367c` and `694919f5` | `git clone` at those commits; [decision 0002](../docs/decisions/0002-ecoli-determinant-mapping-v1.md) |
| `datasets/ecoli_research_v1/genotype_baseline_*`, `generalisation_v1/`, `error_decomposition_v1/`, `representation_sensitivity_v1/` | Baseline builds, frozen splits, predictions, k-mer sketches and refits | derived | see each stage's run record | commands in each stage guide |
| `datasets/gadi_inputs_20261017.tar` | Bundle copied to Gadi for the calls | derived | 2026-10-17 | `scripts/gadi/pack_inputs.sh` |
