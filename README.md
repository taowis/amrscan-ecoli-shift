<p align="center">
  <img src="docs/images/amrscan-ecoli-shift-hero.svg" alt="AMRScan E. coli domain-shift study. Five scenes: a scan of an E. coli chromosome calls blaCTX-M-15, gyrA S83L and tet(A) as resistant to ceftriaxone, nalidixic acid and tetracycline and records the tool, database and input hashes; a holdout keeps a whole population out of training; sampled k-mers cover gyrA S83L in 0 of 2,298 calls; adding known mutations raises nalidixic acid holdout AUROC by 0.155 to 0.232; and the gap over the 84 drug and holdout pairs tracks the share of resistant test isolates whose mechanism was absent from training (Spearman 0.66) and not lineage turnover (-0.18)." width="100%">
</p>

# AMRScan E. coli domain-shift study

Genomic AMR predictors are usually scored on a random train/test split of
isolates from the same collections. *E. coli* is clonal, and public collections
are dominated by a few countries and submitting projects, so a random split
puts close relatives of most test isolates in training. This study measures how
much that matters, drug by drug, and what explains the drops. Every stage had
its design frozen in a decision record before its results were computed, pins
the hashes of the stage before it and stops on any difference, and can be
rebuilt from public accessions.

The determinant calls were made with [AMRScan](https://github.com/taowis/amrscan),
which is included here as a Git submodule (`vendor/amrscan`) pinned to release
v2.1.0. The study code imports the AMRScan caller wrapper, AST dataset builder
and genome retrieval modules from there, so later AMRScan releases do not
change these results. Until 3 November 2026 this study lived inside the AMRScan
repository; release v2.1.0 of AMRScan, archived at
[doi.org/10.5281/zenodo.23825954](https://doi.org/10.5281/zenodo.23825954), is
the version cited in the submitted manuscript and holds the same files.

## Stages

| Stage | What it adds | Guide |
| --- | --- | --- |
| Cohort | 10,521 NCBI Pathogen Detection isolates and 162,629 isolate–drug endpoints, each traced to an archived export | [cohort](docs/ecoli-research-cohort.md) |
| Population structure | Assembly QC, MLST, Clermont phylogroup, SNP clusters; lineage, country, project and time groups | [population](docs/ecoli-population-structure.md) |
| Determinant baseline | AMRFinderPlus calls for every genome, read through a versioned determinant-to-drug mapping, against 110,317 R/S endpoints | [baseline](docs/ecoli-genotype-phenotype-baseline.md) |
| Generalisation benchmark | k-mer models for 24 drugs under random, lineage, country, project, USA-to-other and temporal splits: 1,069 frozen tasks, 1,030,746 test predictions | [benchmark](docs/ecoli-generalisation-benchmark.md) |
| Error decomposition | Each error placed against its determinant, whether the features encode it and whether training contained it; a mutation-aware refit on the frozen splits | [decomposition](docs/ecoli-domain-shift-error-decomposition.md) |
| Representation sensitivity | The frozen tasks refitted with k-mers four times denser, alone and with the known-mutation indicators | [representation](docs/ecoli-representation-sensitivity.md) |

Eight further analyses were added for the first revision round. Each has its
own decision record, runbook stage, analysis log entry and frozen result tables:

| Analysis | What it settles | Runbook |
| --- | --- | --- |
| Size-matched training controls | How much of each gap is the smaller training set rather than the shift: 192 of 292 holdout tasks have no size deficit at all, and over the 100 that do the median matched gap is 0.000 | [10](docs/runbook/10_size_matched_controls.md) |
| Correlation structure by design | Whether pooling five designs creates the mechanism-novelty association: without the 24 lineage pairs it rises from 0.66 to 0.77, and to 0.80 over the four designs that shrink training | [11](docs/runbook/11_gap_correlation_structure.md) |
| Coefficient audit | What the fitted weights track: a median 0.64 of positive weight on determinant-tracking columns for the acquired-gene drugs, 0.18 for the fluoroquinolones, and 0.007 to 0.014 on lineage-tracking columns throughout | [12](docs/runbook/12_coefficient_audit.md) |
| Transductive filter check | Whether the cohort-wide feature steps, which read presence patterns but never a label, produced the results: refitting without them gives 1.40 times the features and a median AUROC change of 0.000 | [13](docs/runbook/13_transductive_filter_check.md) |
| Label sensitivity | The relabelled project, excluded and with the correction undone: the 84 gaps move by a median of 0.000 when it is dropped | [14](docs/runbook/14_label_sensitivity.md) |
| Allele capture | Whether the features separate one beta-lactamase allele from another: a median separable fraction of 0.513 for blaTEM at scaled 200, 0.983 at scaled 20 | [15](docs/runbook/15_allele_capture.md) |
| Second and third model family | Gradient-boosted trees and an L2 penalty on the same frozen tasks: the trees match the published gaps (median difference −0.0012), the L2 penalty widens them (+0.0263 in 74 of 84 pairs) | [16](docs/runbook/16_model_family.md) |
| Harmonised breakpoints | Every label re-derived from the MIC values under one standard: the gaps move by a median of −0.0007, and the three drugs with a label effect above 0.02 are cefepime, ceftazidime and ciprofloxacin | [17](docs/runbook/17_harmonised_breakpoints.md) |

Design decisions are in [`docs/decisions/`](docs/decisions/). The first of them
keep the numbers they had in the AMRScan repository (0001–0004, 0007, 0008,
0011); the missing numbers are AMRScan software decisions and stay there. The
revision round added 0012 to 0020.

## Findings

A random split is only mildly optimistic for most drugs, and lineage leakage
explains little of it. The larger drops are confined to seven drugs and follow
the resistance mechanism. Across 84 drug–holdout pairs the drop tracks the
share of resistant test isolates whose mechanism was absent from training
(Spearman ρ = 0.66), not lineage shift (ρ = −0.18). The quinolone failures are
a representation problem: the sampled k-mers never capture gyrA S83L (0 of
2,298 carriers), and adding known point mutations as features lifts nalidixic
acid holdout AUROC from 0.69–0.78 to 0.91–0.97, where a permuted control gives
nothing. Curated determinant rules tie or beat the model under every holdout.
Refitting with k-mers four times denser (scaled 50) captures gyrA S83L in
2,295 of 2,298 carriers and rescues the nalidixic acid holdouts about as well
as the explicit mutations; for ciprofloxacin the explicit mutations do better.
Mechanism novelty stays the stronger correlate of the drop (ρ = 0.48 against
−0.14 for lineage shift).

Three findings were added in the first revision round. The gaps are not a
property of the sparse linear model: gradient-boosted trees fitted on the same
frozen tasks lose no more under shift (median difference −0.0012, signed-rank
p = 0.56), while a dense L2 penalty loses more (+0.0263 in 74 of 84 pairs).
Where the causal mutation cannot be represented the model does not fall back on
the lineages that carry it: 0.997 of the positive weight for nalidixic acid
sits on columns tracking neither a determinant nor a sequence type. And most of
the cefepime gap was the labels rather than the model: re-deriving every label
from the MIC values under one standard lifts its country holdout AUROC from
0.779 to 0.874, while the quinolone gaps are untouched by the choice of
standard.

What this means for anyone evaluating genomic resistance prediction:

- Test a model on held-out lineages, countries, projects and years, not only
  on random splits, and report the results drug by drug.
- Check whether the features can represent the known resistance variants,
  point mutations in particular, before reading a loss as a lineage effect.
- Known mutations given as explicit features are a cheap fix. For the
  quinolones they did at least as well as denser k-mer sampling, which needed
  about four times the compute.
- Keep a curated determinant baseline beside any model. In this cohort it was
  the more reliable of the two outside the training population.

One submitting project turned out to have its resistant and susceptible
labels reversed; it was corrected by a rule that used only MICs, fixed before
any model was fitted ([details](docs/ecoli-genotype-phenotype-baseline.md#phenotype-labels-in-project-prjna1322038)).

## Layout

```
bin/                      study code, one module per stage (cohort, population, baseline, benchmark,
                          decomposition, representation, and the eight revision-round analyses)
benchmark/cohorts/        configs, frozen manifests, run records and result tables
benchmark/mappings/       determinant-to-antimicrobial mapping v1 and v2
docs/                     one guide per stage, decision records
schemas/                  table contracts for the cohort, population and baseline builds
environment/              pinned Python and conda environments
scripts/ecoli_research_v1 data retrieval, QC and manuscript audit
scripts/gadi/             NCI Gadi runs (AMRFinderPlus calls, baseline build, representation fits)
tests/                    unit and end-to-end tests on synthetic data
vendor/amrscan            AMRScan v2.1.0 (submodule)
datasets/                 local data, not committed; see data/README.md
```

## Setup

```bash
git clone --recurse-submodules https://github.com/taowis/amrscan-ecoli-shift.git
cd amrscan-ecoli-shift
python3.12 -m venv .venv
.venv/bin/pip install -r environment/generalisation-benchmark.txt
.venv/bin/python -m unittest discover -s tests -p 'test_*.py'
```

Clone with `--recurse-submodules`. A source archive of a tagged release, on
GitHub or on Zenodo, does not carry submodule contents, so `vendor/amrscan` is
an empty directory in a downloaded archive. Take AMRScan v2.1.0 from its own
archive at [doi.org/10.5281/zenodo.23825954](https://doi.org/10.5281/zenodo.23825954)
or from [github.com/taowis/amrscan](https://github.com/taowis/amrscan) at tag
v2.1.0, and put it at `vendor/amrscan`.

AMRFinderPlus 4.2.7 and its database 2026-08-07.1 are set up with the AMRScan
files under `vendor/amrscan` (`environment/amrfinderplus.yml` and
`scripts/fetch_amrfinder_db.sh`). The commands for each stage are in its guide.
Raw data are not in the repository; [`data/README.md`](data/README.md) lists
what each stage downloads and where it comes from.

To redo the analysis by hand, follow the runbook in
[`docs/runbook/`](docs/runbook/): every command from the NCBI export to the
manuscript PDF, in order, with the expected output of each step. What was
found and decided at each step is in [`docs/analysis_log/`](docs/analysis_log/).
The manuscript sources and the figure build are kept outside this repository
while the paper is under review, so runbook stage 08 cannot be run here; every
number it reports comes from the result tables under `benchmark/`, which are.

## Citation

The manuscript is under review. Until it is published, please cite this
repository, release v1.0.0
([doi.org/10.5281/zenodo.25888108](https://doi.org/10.5281/zenodo.25888108);
[doi.org/10.5281/zenodo.25888107](https://doi.org/10.5281/zenodo.25888107)
resolves to the latest version), together with the caller it uses, AMRScan
v2.1.0
([doi.org/10.5281/zenodo.23825954](https://doi.org/10.5281/zenodo.23825954)),
and the AMRScan preprint:

Lai, K. (2026). *AMRScan 2: provenance-recorded detection of antimicrobial
resistance determinants in bacterial assemblies, with archived susceptibility
data from NCBI Pathogen Detection.* arXiv:2507.08062v2.
[doi.org/10.48550/arXiv.2507.08062](https://doi.org/10.48550/arXiv.2507.08062)

Code is under the MIT licence ([LICENSE](LICENSE)).
