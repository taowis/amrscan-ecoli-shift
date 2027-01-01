# Analysis log

What was found, what went wrong and what was decided at each step of the
study, numbered like the runbook steps in [docs/runbook/](../runbook/) so the
two can be read side by side. The entries were reconstructed from the stage
guides in `docs/`, the decision records in `docs/decisions/` and the run
records under `benchmark/cohorts/ecoli_research_v1/`. Entries headed "Replay
check" record reruns made while the runbook was written, against the code of
this repository.

| File | Stage |
| --- | --- |
| [01_cohort.md](01_cohort.md) | cohort |
| [02_population.md](02_population.md) | population structure |
| [03_mapping.md](03_mapping.md) | database, controls, determinant mappings |
| [04_baseline.md](04_baseline.md) | calls and determinant baseline |
| [05_generalisation.md](05_generalisation.md) | generalisation benchmark |
| [06_error_decomposition.md](06_error_decomposition.md) | error decomposition |
| [07_representation.md](07_representation.md) | representation sensitivity |
| [08_manuscript.md](08_manuscript.md) | manuscript |
| [09_split.md](09_split.md) | move out of the AMRScan repository |
| [10_size_matched_controls.md](10_size_matched_controls.md) | size-matched random training controls |
| [11_gap_correlation_structure.md](11_gap_correlation_structure.md) | correlation structure of the gap by holdout design |
| [12_coefficient_audit.md](12_coefficient_audit.md) | what the fitted L1 models put their weight on |
| [13_transductive_filter_check.md](13_transductive_filter_check.md) | refitting without the cohort-wide feature steps |
| [14_label_sensitivity.md](14_label_sensitivity.md) | label and project sensitivity, two refitted arms |
| [15_allele_capture.md](15_allele_capture.md) | allele-level capture in the beta-lactamase families |
| [16_model_family.md](16_model_family.md) | a second and a third model family |
| [17_harmonised_breakpoints.md](17_harmonised_breakpoints.md) | labels re-derived from the MIC values under one standard |
