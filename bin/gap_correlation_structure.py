#!/usr/bin/env python3
"""Correlation structure of the E. coli generalisation gap by holdout design.

The published reading of the benchmark rests on two rank correlations taken
over the 84 drug and holdout pairs: the gap follows the fraction of resistant
test isolates whose mechanism was absent from training, and not lineage shift.
Pooling five structurally different holdout designs into one correlation may
itself produce the trend: the lineage design keeps the full training size and
mixes the other metadata evenly, while the other four shrink the training set
and introduce a break in submission batch. The question is whether the trend
survives with the lineage holdouts removed. This stage recomputes the same correlations within
subsets of the same table, with a bootstrap interval that resamples
antimicrobials rather than pairs, and a permutation control. Design: decision
0014.

Commands, run in this order:
  freeze  write the analysis config with the upstream hashes read from the
          frozen stages; nothing is computed
  check   verify the frozen inputs and the pair scope, and write the manifest
  report  Spearman rho, both intervals and the permutation share for every
          subset and predictor

No fit is repeated and nothing here changes a generalisation_v1 or
error_decomposition_v1 output.
"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import error_decomposition as ed  # noqa: E402
import generalisation_benchmark as gb  # noqa: E402
import population_structure as pop  # noqa: E402

VERSION = "1.0.0"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "gap_correlation_structure_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/gap_correlation_structure_v1.json"
COHORT = "common"
ROUNDING = 5e-7

write_tsv, now = gb.write_tsv, gb.now

# decision 0014, decision 2: the eight the decomposition already associates with the gap
PREDICTORS = ("lineage_shift", "lineage_unseen_fraction", "mechanism_shift", "mutation_shift",
              "phenotype_prevalence_shift", "unseen_mechanism_fraction",
              "mutation_not_captured_fraction", "representation_failure_fraction")
RESPONSE = "delta_AUROC"
DESIGNS = ("lineage", "country", "project", "geography", "temporal")
SHRINKING = ("country", "geography", "temporal")
# decision 0014, decision 3
SUBSETS = (("all", None),
           ("lineage_removed", lambda r: r["holdout_strategy"] != "lineage"),
           ("shrinking_training", lambda r: r["holdout_strategy"] in SHRINKING),
           *((f"design_{d}", (lambda d: lambda r: r["holdout_strategy"] == d)(d)) for d in DESIGNS))
# the two values the all-84 subset has to reproduce, from decision 0008
PUBLISHED = {"unseen_mechanism_fraction": 0.656653, "lineage_shift": -0.181352}

REPORT_FIELDS = ("subset", "predictor", "n_pairs", "n_drugs", "rho",
                 "rho_ci_lower_by_drug", "rho_ci_upper_by_drug",
                 "rho_ci_lower_by_pair", "rho_ci_upper_by_pair",
                 "permutation_share", "published_rho", "status")


class UpstreamError(ValueError):
    pass


class ScopeError(ValueError):
    pass


# ---------------------------------------------------------------- paths
def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "gap_correlation_structure_manifest.json",
            "pairs": o / "pair_scope.tsv", "report": o / "gap_correlations_by_subset.tsv",
            "summary": o / "summary.json"}


# ---------------------------------------------------------------- upstream
def upstream_block(benchmark_dir: Path, decomposition_dir: Path) -> dict:
    b, d = Path(benchmark_dir), Path(decomposition_dir)
    files = {"benchmark_manifest": b / "benchmark_manifest.json",
             "generalisation_drop": b / "generalisation_drop.tsv",
             "fold_metrics": b / "fold_metrics.tsv",
             "error_decomposition_manifest": d / "error_decomposition_manifest.json",
             "explain_generalisation_drop": d / "explain_generalisation_drop.tsv"}
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {missing}")
    out = {}
    for name, path in sorted(files.items()):
        out[name] = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        out[f"{name}_sha256"] = pop.sha256(path)
    return out


def check_upstream(config: dict, benchmark_dir: Path, decomposition_dir: Path) -> dict:
    fresh = upstream_block(benchmark_dir, decomposition_dir)
    frozen = config["upstream"]
    moved = sorted(k for k in frozen if k.endswith("_sha256") and frozen[k] != fresh.get(k))
    if moved:
        raise UpstreamError(f"frozen input changed since the config was written: {moved}")
    return fresh


# ---------------------------------------------------------------- design
def design(config_version: str) -> dict:
    """The whole frozen design, written into the config by freeze."""
    boot = {"replicates": 1000, "seed": 20261028, "level": 0.95}
    return {"analysis_version": ANALYSIS_VERSION, "config_version": config_version,
            "description": "Spearman correlation of the generalisation gap with the decomposition's "
                           "shift measures, within and across holdout designs.",
            "decision_record": "docs/decisions/0014-ecoli-gap-correlation-structure.md",
            "cohort": COHORT, "response": RESPONSE, "predictors": list(PREDICTORS),
            "designs": list(DESIGNS), "shrinking_training_designs": list(SHRINKING),
            "subsets": [name for name, _ in SUBSETS],
            "bootstrap": {**boot, "primary_unit": "antimicrobial", "secondary_unit": "pair"},
            "permutation": {"replicates": boot["replicates"], "seed": boot["seed"],
                            "shuffled": RESPONSE},
            "published": dict(PUBLISHED), "minimum_pairs": 5}


# ---------------------------------------------------------------- scope
def load_pairs(decomposition_dir: Path) -> list[dict]:
    rows = list(ed.read_tsv(Path(decomposition_dir) / "explain_generalisation_drop.tsv"))
    for r in rows:
        for k in (RESPONSE, *PREDICTORS):
            if k not in r:
                raise ScopeError(f"explain_generalisation_drop.tsv has no column {k}")
    return rows


def value(row: dict, key: str):
    v = row.get(key)
    if v in (None, "", NA):
        return None
    return float(v)


def check_scope(config: dict, pairs: list[dict]) -> dict:
    by_design = Counter(r["holdout_strategy"] for r in pairs)
    unknown = sorted(set(by_design) - set(config["designs"]))
    if unknown:
        raise ScopeError(f"holdout designs not in the frozen list: {unknown}")
    drugs = sorted({r["antimicrobial"] for r in pairs})
    missing_response = [f"{r['antimicrobial']}/{r['holdout_strategy']}" for r in pairs
                        if value(r, RESPONSE) is None]
    if missing_response:
        raise ScopeError(f"pairs without a gap: {missing_response}")
    return {"pairs": len(pairs), "antimicrobials": len(drugs),
            "pairs_by_design": dict(sorted(by_design.items())),
            "pairs_per_drug": {d: sum(1 for r in pairs if r["antimicrobial"] == d) for d in drugs}}


# ---------------------------------------------------------------- statistics
def rho_of(rows: list[dict], predictor: str):
    """Spearman rho by the same helper the decomposition used."""
    out = ed._spearman([r.get(predictor) for r in rows], [r.get(RESPONSE) for r in rows])
    return out["n"], out["rho"]


def usable(rows: list[dict], predictor: str) -> list[dict]:
    return [r for r in rows if value(r, predictor) is not None and value(r, RESPONSE) is not None]


def bootstrap_rho(rows: list[dict], predictor: str, unit: str, replicates: int, seed: int) -> list[float]:
    """Percentile bootstrap. unit 'antimicrobial' draws whole drugs, 'pair' draws rows."""
    rng = np.random.default_rng(seed)
    if unit == "antimicrobial":
        groups = defaultdict(list)
        for r in rows:
            groups[r["antimicrobial"]].append(r)
        keys = sorted(groups)
        draws = []
        for _ in range(replicates):
            pick = rng.integers(0, len(keys), len(keys))
            sample = [r for i in pick for r in groups[keys[i]]]
            _, rho = rho_of(sample, predictor)
            if rho is not None:
                draws.append(rho)
        return draws
    draws = []
    for _ in range(replicates):
        pick = rng.integers(0, len(rows), len(rows))
        _, rho = rho_of([rows[i] for i in pick], predictor)
        if rho is not None:
            draws.append(rho)
    return draws


def permutation_share(rows: list[dict], predictor: str, observed: float,
                      replicates: int, seed: int) -> float:
    """Share of shuffles of the gap whose absolute rho reaches the observed one."""
    rng = np.random.default_rng(seed)
    gaps = [r[RESPONSE] for r in rows]
    hit = 0
    for _ in range(replicates):
        order = rng.permutation(len(rows))
        shuffled = [{**rows[i], RESPONSE: gaps[j]} for j, i in enumerate(order)]
        _, rho = rho_of(shuffled, predictor)
        if rho is not None and abs(rho) >= abs(observed) - ROUNDING:
            hit += 1
    return hit / replicates


def interval(draws: list[float], level: float) -> tuple:
    if len(draws) < 2:
        return None, None
    lo = float(np.percentile(draws, 100 * (1 - level) / 2))
    hi = float(np.percentile(draws, 100 * (1 + level) / 2))
    return lo, hi


# ---------------------------------------------------------------- stages
def stage_freeze(config_path: Path, benchmark_dir: Path, decomposition_dir: Path) -> dict:
    config = design(CONFIG_VERSION)
    config["upstream"] = upstream_block(benchmark_dir, decomposition_dir)
    pop.write_json_atomic(Path(config_path), config)
    return {"config": str(config_path), "config_sha256": pop.sha256(Path(config_path))}


def stage_check(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                decomposition_dir: Path) -> dict:
    check_upstream(config, benchmark_dir, decomposition_dir)
    pairs = load_pairs(decomposition_dir)
    scope = check_scope(config, pairs)
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    write_tsv(p["pairs"], ("antimicrobial", "holdout_strategy", "test_N", "test_R", RESPONSE,
                           *PREDICTORS),
              [{k: r.get(k, NA) for k in ("antimicrobial", "holdout_strategy", "test_N", "test_R",
                                          RESPONSE, *PREDICTORS)} for r in pairs])
    manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                "config_sha256": pop.sha256(Path(config_path)),
                "pair_scope_sha256": pop.sha256(p["pairs"]), **scope, "written_at": now()}
    gb.write_json(p["manifest"], manifest)
    return scope


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                 decomposition_dir: Path) -> dict:
    check_upstream(config, benchmark_dir, decomposition_dir)
    pairs = load_pairs(decomposition_dir)
    boot, perm = config["bootstrap"], config["permutation"]
    rows, checked = [], {}
    for name, keep in SUBSETS:
        subset = [r for r in pairs if keep is None or keep(r)]
        drugs = {r["antimicrobial"] for r in subset}
        for predictor in config["predictors"]:
            use = usable(subset, predictor)
            n, rho = rho_of(subset, predictor)
            row = {"subset": name, "predictor": predictor, "n_pairs": n,
                   "n_drugs": len({r["antimicrobial"] for r in use}) if use else len(drugs),
                   "rho": NA, "rho_ci_lower_by_drug": NA, "rho_ci_upper_by_drug": NA,
                   "rho_ci_lower_by_pair": NA, "rho_ci_upper_by_pair": NA,
                   "permutation_share": NA,
                   "published_rho": PUBLISHED.get(predictor, NA) if name == "all" else NA,
                   "status": "too_few_pairs" if rho is None else "complete"}
            if rho is not None:
                by_drug = interval(bootstrap_rho(use, predictor, "antimicrobial",
                                                 boot["replicates"], boot["seed"]), boot["level"])
                by_pair = interval(bootstrap_rho(use, predictor, "pair",
                                                 boot["replicates"], boot["seed"]), boot["level"])
                row.update({"rho": round(rho, 6),
                            "rho_ci_lower_by_drug": NA if by_drug[0] is None else round(by_drug[0], 6),
                            "rho_ci_upper_by_drug": NA if by_drug[1] is None else round(by_drug[1], 6),
                            "rho_ci_lower_by_pair": NA if by_pair[0] is None else round(by_pair[0], 6),
                            "rho_ci_upper_by_pair": NA if by_pair[1] is None else round(by_pair[1], 6),
                            "permutation_share": round(permutation_share(
                                use, predictor, rho, perm["replicates"], perm["seed"]), 4)})
                if name == "all" and predictor in PUBLISHED:
                    want = PUBLISHED[predictor]
                    if abs(round(rho, 6) - want) > ROUNDING:
                        raise ScopeError(f"recomputed {predictor} rho {rho} differs from the "
                                         f"published {want}")
                    checked[predictor] = want
            rows.append(row)
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    write_tsv(p["report"], REPORT_FIELDS, rows)
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(Path(config_path)),
               "subsets": len(SUBSETS), "rows": len(rows),
               "published_values_reproduced": checked,
               "pairs_by_subset": {name: sum(1 for r in pairs if keep is None or keep(r))
                                   for name, keep in SUBSETS},
               "written_at": now()}
    gb.write_json(p["summary"], summary)
    return {k: summary[k] for k in ("rows", "published_values_reproduced", "pairs_by_subset")}


# ---------------------------------------------------------------- cli
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "check", "report"))
    parser.add_argument("--benchmark", type=Path, required=True)
    parser.add_argument("--decomposition", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    args = parser.parse_args(argv)

    if args.stage == "freeze":
        out = stage_freeze(args.config, args.benchmark, args.decomposition)
    else:
        config = json.loads(Path(args.config).read_text(encoding="utf-8"))
        if config.get("config_version") != CONFIG_VERSION:
            raise ScopeError(f"config version {config.get('config_version')} is not {CONFIG_VERSION}")
        if args.stage == "check":
            out = stage_check(config, args.config, args.outdir, args.benchmark, args.decomposition)
        else:
            out = stage_report(config, args.config, args.outdir, args.benchmark, args.decomposition)
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
