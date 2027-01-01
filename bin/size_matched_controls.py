#!/usr/bin/env python3
"""Size-matched random training controls for the E. coli generalisation benchmark.

A holdout task trains on everything that is not its test set, so its training
set cannot be redrawn; what makes it small is a deficit against the random
five-fold comparator, which trains on about 80% of a drug's eligible isolates.
This stage cuts that comparator's training set to each deficient holdout's size,
leaves the random folds' test isolates alone, and reports how much of the
published holdout gap a random split of the same size reproduces on the
holdout's own test isolates. Design: decision 0013, which supersedes 0012.

Commands, run in this order:
  freeze  write the analysis config, with the upstream hashes read from the
          frozen stages; nothing is drawn or fitted
  check   verify every frozen input and the task scope, and write the manifest
  plan    classify every holdout task by its training-size deficit and list the
          control targets; no model is fitted and no test phenotype is read
  run     fit every target, fold and draw, and predict that fold's test
          isolates (resumable; one checkpoint per fit)
  report  matched gap, residual gap and size share per task and per drug and
          strategy, and the decision 0008 correlations recomputed on the
          residual gap

Nothing here changes a generalisation_v1, error_decomposition_v1 or
representation_sensitivity_v1 output.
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
import representation_sensitivity as rs  # noqa: E402

VERSION = "2.0.0"
CONFIG_VERSION = "2.0.0"
ANALYSIS_VERSION = "size_matched_controls_v2"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/size_matched_controls_v2.json"
COHORT = "common"
HOLDOUTS = ("lineage", "country", "project", "geography", "temporal")
VARIANTS = ("size_only", "size_and_balance")
ROUNDING = 5e-7

write_tsv, now, sha256_bytes = gb.write_tsv, gb.now, gb.sha256_bytes


class UpstreamError(ValueError):
    pass


class ScopeError(ValueError):
    pass


def resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


# ---------------------------------------------------------------- config

def design(base_seed: int) -> dict:
    """The frozen design of decision 0013. Written by freeze, read by every later stage."""
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "description": ("Training-size controls for the common-cohort holdout tasks of generalisation_v1: the "
                        "random five-fold comparator refitted with its training set cut to each deficient "
                        "holdout's size, scored on the holdout's own test isolates, so that the loss from a "
                        "smaller training set can be separated from the loss from a shifted population."),
        "decision_record": "docs/decisions/0013-ecoli-size-matched-controls-v2.md",
        "supersedes": "docs/decisions/0012-ecoli-size-matched-controls.md",
        "scope": {
            "cohort": COHORT,
            "strategies": list(HOLDOUTS),
            "comparator": "random",
            "deficit": ("the task's training size subtracted from the smallest training size among the five random "
                        "folds of its drug; a task with a deficit of zero or less is recorded as no_size_deficit, "
                        "is not fitted, and carries a matched gap of zero"),
            "note": ("the random and random_cluster strategies are the comparator and are not redrawn; the maximal "
                     "cohort is out of scope"),
        },
        "control": {
            "variants": {
                "size_only": ("n isolates drawn at random from the random fold's own training set, which keeps the "
                              "fold's class balance; applies to every deficient task"),
                "size_and_balance": ("the same with exactly the holdout's resistant and susceptible training "
                                     "counts; recorded as balance_not_available with the shortfall where a fold "
                                     "cannot supply them"),
            },
            "pool": "the random fold's own training isolates",
            "replacement": "without replacement",
            "test_isolates": ("untouched: each fold predicts its own test isolates, so pooling the five folds gives "
                              "one out-of-fold prediction for every eligible isolate of the drug"),
            "other_constraints": ("none: the draw may cross lineages, countries, projects and years, which is what "
                                  "makes it the random-split comparison"),
            "identity": ("a control is identified by its drug, variant and target counts, not by the task it came "
                         "from, so tasks with the same target share their fits"),
        },
        "draws": {
            "count": 20,
            "base_seed": base_seed,
            "seed_derivation": ("SHA-256 of the base seed with the variant, antimicrobial, random fold, target "
                                "training size, target resistant count and draw index, first eight bytes as an "
                                "unsigned integer, used as the numpy PCG64 seed; the drawn isolates are taken from "
                                "a permutation of the fold's training isolates sorted by identifier, so a draw "
                                "depends on neither the run order nor the machine"),
        },
        "features": {
            "representation": "R0",
            "scaled": 200,
            "source": "the generalisation_v1 feature matrix, read as it is and not rebuilt",
            "per_task_filter": ("recomputed on each drawn training set, because the filter is part of the model and "
                                "is defined on training isolates only"),
        },
        "model": ("the generalisation_v1 model, C grid, inner cross-validation, balanced class weights, seeds and "
                  "fixed 0.5 threshold, unchanged"),
        "reported": {
            "evaluated_on": ("the holdout task's own test isolates, each isolate's prediction taken from the random "
                             "fold that held it out, as the published random comparator does"),
            "matched_control_AUROC": "median and 5th to 95th percentile over the draws",
            "matched_gap": "the published random-split AUROC on those isolates minus the matched-control AUROC",
            "residual_gap": "the published holdout gap minus the matched gap",
            "size_share": ("the matched gap divided by the holdout gap, reported only where the holdout gap's "
                           "published interval lies above zero"),
            "pooling": "per drug and strategy, predictions pooled over folds or holdouts as in decision 0008",
            "published_check": ("the recomputed random and holdout AUROC of every task and pair must equal "
                                "generalisation_drop.tsv to the six decimals it is written to, or the stage stops"),
        },
        "correlations": {
            "pairs": 84,
            "source": "error_decomposition_v1 explain_generalisation_drop.tsv",
            "recomputed_on": "residual_gap in place of delta_AUROC",
            "variant": "size_only",
            "against": ["unseen_mechanism_fraction", "lineage_shift"],
            "reported_next_to": "the published values on delta_AUROC",
        },
        "bootstrap": {"replicates": 1000, "seed": base_seed, "level": 0.95, "unit": "split_unit"},
        "support": {"min_R": 10, "min_S": 10},
        "budget_su": 600,
        "statuses": ["complete", "incomplete", "no_size_deficit", "balance_not_available", "failed",
                     "resource_failed"],
        "stop_rule": ("no draw is repeated or replaced after its metrics are read, no task is dropped, and the "
                      "number of draws, the matching rule, the deficit rule and the reported quantities are not "
                      "revised once the first fit has run; a draw that fails on resources is recorded as "
                      "resource_failed and rerun unchanged, and a draw whose training set holds one phenotype is "
                      "recorded as failed and not redrawn"),
    }


REQUIRED_KEYS = ("analysis_version", "config_version", "upstream", "scope", "control", "draws", "features",
                 "model", "reported", "correlations", "bootstrap", "support", "decision_record")


def load_config(path: Path) -> dict:
    config = json.loads(Path(path).read_text(encoding="utf-8"))
    for key in REQUIRED_KEYS:
        if key not in config:
            raise ValueError(f"analysis config lacks {key}")
    if config["analysis_version"] != ANALYSIS_VERSION or config["config_version"] != CONFIG_VERSION:
        raise ValueError(f"this builder reads {ANALYSIS_VERSION} config {CONFIG_VERSION} only")
    if config["scope"]["cohort"] != COHORT or tuple(config["scope"]["strategies"]) != HOLDOUTS:
        raise ValueError("the config's scope is not the frozen one")
    if tuple(sorted(config["control"]["variants"])) != tuple(sorted(VARIANTS)):
        raise ValueError("the config's control variants are not the frozen ones")
    if config["draws"]["count"] < 1 or not isinstance(config["draws"]["base_seed"], int):
        raise ValueError("the draw count and the base seed must be a positive count and a fixed integer")
    if config["features"]["scaled"] != 200:
        raise ValueError("this analysis runs at the R0 density only")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "size_matched_controls_manifest.json", "scope": o / "task_scope.tsv",
            "targets": o / "targets.tsv", "fits": o / "fits", "run_record": o / "run_record.json",
            "matched_gap": o / "matched_gap.tsv", "correlations": o / "residual_correlations.tsv",
            "summary": o / "summary.json"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = {
    "generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
    "genome_manifest": "benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv",
    "error_decomposition_config": "benchmark/cohorts/ecoli_research_v1/error_decomposition_v1.json",
    "representation_config": "benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1.json",
}


def upstream_block(benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path) -> dict:
    """The hashes every later stage is checked against."""
    b, d = Path(benchmark_dir), Path(decomposition_dir)
    files = {name: resolve(path) for name, path in UPSTREAM_FILES.items()}
    files["benchmark_manifest"] = b / "benchmark_manifest.json"
    files["predictions"] = b / "predictions.tsv.gz"
    files["feature_manifest"] = b / "matrix" / "feature_manifest.json"
    files["generalisation_drop"] = b / "generalisation_drop.tsv"
    files["fold_metrics"] = b / "fold_metrics.tsv"
    files["explain_generalisation_drop"] = d / "explain_generalisation_drop.tsv"
    files["fit_pilot"] = Path(representation_dir) / "pilot" / "fit_pilot_scaled_200.json"
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {missing}")
    out = {}
    for name, path in sorted(files.items()):
        if name in UPSTREAM_FILES or name == "fit_pilot":
            out[name] = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        out[f"{name}_sha256"] = pop.sha256(path)
    out["genome_manifest_rows"] = sum(1 for _ in files["genome_manifest"].open(encoding="utf-8")) - 1
    return out


def check_upstream(config: dict, benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path) -> dict:
    got = upstream_block(benchmark_dir, decomposition_dir, representation_dir)
    want = config["upstream"]
    differ = sorted(k for k in want if k.endswith("_sha256") and got.get(k) != want[k])
    if differ:
        raise UpstreamError(f"frozen input differs from the config: {differ}")
    return got


def read_manifest(p: dict, config_path: Path) -> dict:
    manifest = json.loads(p["manifest"].read_text(encoding="utf-8"))
    if manifest["config_sha256"] != pop.sha256(config_path):
        raise ValueError("analysis config changed after check; start a new analysis version")
    return manifest


# ---------------------------------------------------------------- scope

def load_benchmark(config: dict, benchmark_dir: Path, population: Path, baseline: Path):
    """Rebuild the generalisation_v1 tasks from the frozen inputs; stops unless every split hash matches."""
    gpath = resolve(config["upstream"]["generalisation_config"])
    inputs = gb.load_inputs(gpath, population, baseline, Path(benchmark_dir) / "genome_verification.tsv")
    manifest = json.loads((Path(benchmark_dir) / "benchmark_manifest.json").read_text(encoding="utf-8"))
    tasks, _ = gb.build_tasks(inputs["endpoints"], inputs["plan"], inputs["config"])
    gb.check_frozen(tasks, manifest, gpath)
    return inputs, tasks, manifest


def holdout_tasks(tasks: list[dict]) -> list[dict]:
    return sorted([t for t in tasks if t["cohort"] == COHORT and t["strategy"] in HOLDOUTS],
                  key=lambda t: t["task_id"])


def random_folds(tasks: list[dict]) -> dict:
    """The comparator: the common-cohort random folds of each drug, by fold identifier."""
    out = defaultdict(dict)
    for t in tasks:
        if t["cohort"] == COHORT and t["strategy"] == "random":
            out[t["antimicrobial"]][t["fold"]] = t
    return {drug: dict(sorted(folds.items())) for drug, folds in out.items()}


def counts(endpoints: list[dict]) -> tuple[int, int]:
    n_r = sum(e["phenotype"] == "R" for e in endpoints)
    return len(endpoints), n_r


def classify(task: dict, folds: dict) -> dict:
    """A holdout task's training-size deficit against its drug's random folds, and the variants it supports."""
    n, r = counts(task["train"])
    sizes = [len(f["train"]) for f in folds.values()]
    deficit = min(sizes) - n
    row = {"task_id": task["task_id"], "cohort": task["cohort"], "antimicrobial": task["antimicrobial"],
           "split_strategy": task["strategy"], "fold_or_holdout_id": task["fold"], "n_train": n, "train_R": r,
           "train_S": n - r, "n_test": len(task["test"]),
           "test_R": sum(e["phenotype"] == "R" for e in task["test"]),
           "comparator_n_train_min": min(sizes), "comparator_n_train_max": max(sizes), "size_deficit": deficit}
    if deficit <= 0:
        return {**row, "status": "no_size_deficit", "size_only": "no", "size_and_balance": "no",
                "balance_shortfall_R": 0, "balance_shortfall_S": 0}
    short_r = max((r - sum(e["phenotype"] == "R" for e in f["train"]) for f in folds.values()), default=0)
    short_s = max(((n - r) - sum(e["phenotype"] == "S" for e in f["train"]) for f in folds.values()), default=0)
    balanced = short_r <= 0 and short_s <= 0
    return {**row, "status": "deficient", "size_only": "yes", "size_and_balance": "yes" if balanced else "no",
            "balance_shortfall_R": max(short_r, 0), "balance_shortfall_S": max(short_s, 0)}


SCOPE_FIELDS = ("task_id cohort antimicrobial split_strategy fold_or_holdout_id n_train train_R train_S n_test "
                "test_R comparator_n_train_min comparator_n_train_max size_deficit status size_only "
                "size_and_balance balance_shortfall_R balance_shortfall_S").split()
TARGET_FIELDS = "variant antimicrobial n_train train_R folds draws fits tasks".split()


def targets_of(scope: list[dict]) -> dict:
    """Control targets, each shared by every task that asks for the same counts."""
    out = {}
    for row in scope:
        if row["status"] != "deficient":
            continue
        for variant in VARIANTS:
            if row[variant] != "yes":
                continue
            key = (variant, row["antimicrobial"], row["n_train"], row["train_R"] if variant == VARIANTS[1] else None)
            out.setdefault(key, []).append(row["task_id"])
    return out


def stage_plan(config: dict, outdir: Path, benchmark_dir: Path, population: Path, baseline: Path) -> dict:
    p = paths(outdir)
    _, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    folds = random_folds(tasks)
    scope = []
    for task in holdout_tasks(tasks):
        if task["antimicrobial"] not in folds:
            raise ScopeError(f"{task['task_id']}: the drug has no random comparator folds")
        scope.append(classify(task, folds[task["antimicrobial"]]))
    write_tsv(p["scope"], SCOPE_FIELDS, scope)
    found = targets_of(scope)
    count = config["draws"]["count"]
    rows = []
    for (variant, drug, n, r), task_ids in sorted(found.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        rows.append({"variant": variant, "antimicrobial": drug, "n_train": n,
                     "train_R": NA if r is None else r, "folds": len(folds[drug]), "draws": count,
                     "fits": len(folds[drug]) * count, "tasks": len(task_ids)})
    write_tsv(p["targets"], TARGET_FIELDS, rows)
    by_status = Counter(row["status"] for row in scope)
    by_variant = Counter(variant for variant, _, _, _ in found)
    return {"tasks": len(scope), "by_status": dict(by_status),
            "deficient": by_status["deficient"],
            "balance_not_available": sum(row["status"] == "deficient" and row["size_and_balance"] == "no"
                                         for row in scope),
            "targets": dict(by_variant), "fits_to_run": sum(row["fits"] for row in rows),
            "task_scope_sha256": pop.sha256(p["scope"]), "targets_sha256": pop.sha256(p["targets"])}


# ---------------------------------------------------------------- draws and control tasks

def control_id(variant: str, drug: str, n: int, r: int | None, fold: str, index: int) -> str:
    return "__".join([variant, drug.replace(" ", "_").replace("/", "_"), f"n{n}",
                      "rany" if r is None else f"r{r}", fold, f"draw{index:02d}"])


def draw_seed(base_seed: int, variant: str, drug: str, fold: str, n: int, r: int | None, index: int) -> int:
    digest = sha256_bytes(":".join([str(base_seed), variant, drug, fold, str(n),
                                    "any" if r is None else str(r), str(index)]).encode())
    return int(digest[:16], 16)


def subsample(pool: list[dict], k: int, seed: int) -> list[dict]:
    order = np.random.default_rng(seed).permutation(len(pool))
    return [pool[i] for i in sorted(order[:k].tolist())]


def draw_training(fold_task: dict, n: int, r: int | None, seed: int) -> list[dict] | None:
    """A control training set of n isolates from the fold's training set, with r resistant when r is given."""
    pool = sorted(fold_task["train"], key=lambda e: e["isolate_id"])
    if r is None:
        if len(pool) < n:
            return None
        drawn = subsample(pool, n, seed)
    else:
        res = [e for e in pool if e["phenotype"] == "R"]
        sus = [e for e in pool if e["phenotype"] == "S"]
        if len(res) < r or len(sus) < n - r:
            return None
        drawn = subsample(res, r, seed) + subsample(sus, n - r, seed ^ 0x5bf0)
    drawn.sort(key=lambda e: e["isolate_id"])
    ids = [e["isolate_id"] for e in drawn]
    if len(set(ids)) != n:
        raise ScopeError(f"{fold_task['task_id']}: the drawn training set repeats an isolate")
    if set(ids) & {e["isolate_id"] for e in fold_task["test"]}:
        raise ScopeError(f"{fold_task['task_id']}: the drawn training set reaches into the fold's test isolates")
    return drawn


def control_tasks(config: dict, outdir: Path, tasks: list[dict]) -> list[dict]:
    """Every control fit the plan asks for, rebuilt from the config and checked against targets.tsv."""
    p = paths(outdir)
    folds = random_folds(tasks)
    planned = {(r["variant"], r["antimicrobial"], int(r["n_train"]),
                None if r["train_R"] == NA else int(r["train_R"])): r for r in pop.read_tsv(p["targets"])}
    base_seed, count = config["draws"]["base_seed"], config["draws"]["count"]
    out = []
    for (variant, drug, n, r), row in sorted(planned.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[0][2])):
        if len(folds[drug]) != int(row["folds"]):
            raise ScopeError(f"{drug}: the comparator has {len(folds[drug])} folds, not {row['folds']}")
        for fold, fold_task in folds[drug].items():
            for index in range(count):
                seed = draw_seed(base_seed, variant, drug, fold, n, r, index)
                drawn = draw_training(fold_task, n, r, seed)
                if drawn is None:
                    raise ScopeError(f"{control_id(variant, drug, n, r, fold, index)}: the fold cannot supply the "
                                     f"target counts, so the plan and the config disagree")
                out.append({"task_id": control_id(variant, drug, n, r, fold, index), "cohort": COHORT,
                            "antimicrobial": drug, "strategy": "random", "fold": fold,
                            "train": drawn, "test": fold_task["test"], "note": variant,
                            "variant": variant, "target_n_train": n,
                            "target_train_R": NA if r is None else r, "draw": index})
    return out


# ---------------------------------------------------------------- run

def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path, baseline: Path,
              workers: int, variant: str | None, only: str | None, limit: int | None,
              memory_gb: float | None) -> dict:
    p = paths(outdir)
    inputs, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    controls = control_tasks(config, outdir, tasks)
    if variant:
        controls = [t for t in controls if t["variant"] == variant]
    if limit:
        controls = controls[:limit]
    matrix_dir = Path(benchmark_dir) / "matrix"
    if memory_gb:
        # a quarter of the job's memory stays free, as the stage 07 selection rule requires of the largest task
        rate = packing_rate(config)
        counts_ = rs.run_tasks_packed(controls, matrix_dir, p["fits"], inputs["config"], workers,
                                      0.75 * memory_gb * 2 ** 30, rate, only)
    else:
        counts_ = gb.run_tasks(controls, matrix_dir, p["fits"], inputs["config"], workers, only)
    record = run_record(config, config_path, outdir, controls, benchmark_dir, variant)
    return {"control_fits": len(controls), "counts": dict(counts_), "completed": record["completed"],
            "failed": record["failed"]}


def packing_rate(config: dict) -> float:
    """Peak bytes per training isolate at scaled 200: the largest ratio in the stage 07 fit pilot, plus 10%."""
    pilot = json.loads(resolve(config["upstream"]["fit_pilot"]).read_text(encoding="utf-8"))
    return 1.1 * max(f["peak_rss_bytes"] / f["n_train"] for f in pilot["fits"])


def run_record(config: dict, config_path: Path, outdir: Path, controls: list[dict], benchmark_dir: Path,
               variant: str | None = None) -> dict:
    # one record per variant, so fitting the variants in separate jobs into one
    # output directory does not leave only the last one's record
    p = paths(outdir)
    target = p["root"] / f"run_record_{variant}.json" if variant else p["run_record"]
    taskdir = p["fits"] / "tasks"
    per_fit, counts_, peak = {}, Counter(), 0
    for t in controls:
        path = taskdir / f"{t['task_id']}.json"
        if not path.exists():
            counts_["not_run"] += 1
            continue
        st = json.loads(path.read_text(encoding="utf-8"))
        counts_[st.get("status", "unknown")] += 1
        peak = max(peak, int(st.get("max_rss_bytes") or 0))
        per_fit[t["task_id"]] = {k: st.get(k) for k in ("status", "C", "features_used", "nonzero_coefficients",
                                                       "n_train", "n_test", "train_R", "split_sha256",
                                                       "max_rss_bytes", "seconds", "reason")}
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
              "config_sha256": pop.sha256(config_path), "targets_sha256": pop.sha256(p["targets"]),
              "task_scope_sha256": pop.sha256(p["scope"]),
              "feature_manifest_sha256": pop.sha256(Path(benchmark_dir) / "matrix" / "feature_manifest.json"),
              "counts": dict(counts_), "completed": counts_["success"],
              "failed": counts_["failed"] + counts_["resource_failed"],
              "variant": variant, "peak_rss_bytes": peak, "per_fit": per_fit, "finished_at": now()}
    gb.write_json(target, record)
    return record


# ---------------------------------------------------------------- report

def auroc_on(rows: list[dict], probs: dict) -> float | None:
    if not all(e["isolate_id"] in probs for e in rows):
        return None
    y = np.array([r["phenotype"] == "R" for r in rows], dtype=bool)
    return gb.auroc(y, np.array([probs[r["isolate_id"]] for r in rows], dtype=float))


def read_fit(taskdir: Path, name: str) -> dict | None:
    path = taskdir / f"{name}.tsv"
    if not path.exists():
        return None
    return {r["isolate_id"]: float(r["predicted_probability"]) for r in pop.read_tsv(path)}


def control_predictions(taskdir: Path, folds: dict, variant: str, drug: str, n: int, r: int | None,
                        count: int) -> list[dict]:
    """One pooled out-of-fold prediction set per draw, or fewer when a fit is missing."""
    out = []
    for index in range(count):
        merged = {}
        complete = True
        for fold in folds[drug]:
            probs = read_fit(taskdir, control_id(variant, drug, n, r, fold, index))
            if probs is None:
                complete = False
                break
            merged.update(probs)
        if complete:
            out.append(merged)
    return out


def quantiles(values: list[float]) -> dict:
    if not values:
        return {"median": None, "p05": None, "p95": None, "n": 0}
    a = np.array(values, dtype=float)
    return {"median": float(np.median(a)), "p05": float(np.quantile(a, 0.05)),
            "p95": float(np.quantile(a, 0.95)), "n": len(values)}


def fnum(v, digits: int = 6):
    if v in (None, NA, ""):
        return NA
    return round(float(v), digits)


GAP_FIELDS = ("level variant cohort antimicrobial split_strategy fold_or_holdout_id N N_R n_train train_R "
              "comparator_n_train_min size_deficit draws AUROC_random AUROC_holdout holdout_gap "
              "holdout_gap_ci_lower holdout_gap_ci_upper matched_AUROC_median matched_AUROC_p05 matched_AUROC_p95 "
              "matched_gap_median matched_gap_p05 matched_gap_p95 residual_gap size_share status").split()


def published(drops: dict, drug: str, strategy: str, fold: str) -> dict:
    return drops.get((drug, strategy, fold), {})


def check_published(label: str, name: str, got: float | None, want) -> None:
    # the published tables are written to six decimals, so agreement is checked at that precision
    if want in (None, NA, "") or got is None:
        return
    if abs(float(want) - got) > ROUNDING:
        raise UpstreamError(f"{label}: recomputed {name} {got} differs from the published {want}")


def gap_row(level: str, variant: str, drug: str, strategy: str, fold: str, test: list[dict], scope: dict,
            a_rand: float | None, a_hold: float | None, matched: list[float], pub: dict, count: int) -> dict:
    gap = None if a_rand is None or a_hold is None else a_rand - a_hold
    gaps = [a_rand - value for value in matched] if a_rand is not None else []
    qa, qg = quantiles(matched), quantiles(gaps)
    lower = pub.get("delta_AUROC_ci_lower")
    share = None
    if gap and qg["median"] is not None and lower not in (None, NA, "") and float(lower) > 0:
        share = qg["median"] / gap
    status = scope.get("status_override") or (
        "complete" if qa["n"] == count else ("incomplete" if qa["n"] else "not_run"))
    return {"level": level, "variant": variant, "cohort": COHORT, "antimicrobial": drug,
            "split_strategy": strategy, "fold_or_holdout_id": fold, "N": len(test),
            "N_R": sum(e["phenotype"] == "R" for e in test), "n_train": scope.get("n_train", NA),
            "train_R": scope.get("train_R", NA), "comparator_n_train_min": scope.get("comparator_n_train_min", NA),
            "size_deficit": scope.get("size_deficit", NA), "draws": qa["n"], "AUROC_random": fnum(a_rand),
            "AUROC_holdout": fnum(a_hold), "holdout_gap": fnum(gap),
            "holdout_gap_ci_lower": fnum(pub.get("delta_AUROC_ci_lower")),
            "holdout_gap_ci_upper": fnum(pub.get("delta_AUROC_ci_upper")),
            "matched_AUROC_median": fnum(qa["median"]), "matched_AUROC_p05": fnum(qa["p05"]),
            "matched_AUROC_p95": fnum(qa["p95"]), "matched_gap_median": fnum(qg["median"]),
            "matched_gap_p05": fnum(qg["p05"]), "matched_gap_p95": fnum(qg["p95"]),
            "residual_gap": fnum(None if gap is None else gap - (qg["median"] or 0.0)),
            "size_share": fnum(share), "status": status}


def gap_rows(config: dict, outdir: Path, tasks: list[dict], preds: dict, drops: dict) -> list[dict]:
    p = paths(outdir)
    taskdir = p["fits"] / "tasks"
    count = config["draws"]["count"]
    folds = random_folds(tasks)
    scope = {r["task_id"]: r for r in pop.read_tsv(p["scope"])}
    cache: dict = {}
    rows = []
    pooled = defaultdict(lambda: defaultdict(lambda: {"rows": [], "random": {}, "holdout": {}, "matched": [],
                                                      "tasks": 0, "covered": 0}))
    pairs: dict = {}
    for task in holdout_tasks(tasks):
        tid, drug, strategy, fold = task["task_id"], task["antimicrobial"], task["strategy"], task["fold"]
        test, row = task["test"], scope[tid]
        rand = preds.get((COHORT, drug, "random"), {})
        hold = preds.get((COHORT, drug, strategy, fold), {})
        if set(hold) != {e["isolate_id"] for e in test}:
            raise UpstreamError(f"{tid}: the frozen predictions do not cover the test isolates")
        rand_p = {e["isolate_id"]: float(rand[e["isolate_id"]]["predicted_probability"]) for e in test}
        hold_p = {i: float(v["predicted_probability"]) for i, v in hold.items()}
        a_rand, a_hold = auroc_on(test, rand_p), auroc_on(test, hold_p)
        pub = published(drops, drug, strategy, fold)
        check_published(tid, "AUROC_comparator", a_rand, pub.get("AUROC_comparator"))
        check_published(tid, "AUROC_holdout", a_hold, pub.get("AUROC_holdout"))
        base = {k: row[k] for k in ("n_train", "train_R", "comparator_n_train_min", "size_deficit")}
        for variant in VARIANTS:
            # a task with no size deficit is not fitted: its control is the comparator itself, so its matched
            # gap is zero and its isolates enter the pooled row with the comparator's own predictions
            no_deficit = row["status"] == "no_size_deficit"
            if not no_deficit and row[variant] != "yes":
                rows.append(gap_row("fold", variant, drug, strategy, fold, test,
                                    {**base, "status_override": "balance_not_available"}, a_rand, a_hold, [],
                                    pub, count))
                continue
            if no_deficit:
                sets = [rand_p] * count
                override = "no_size_deficit"
            else:
                target = (variant, drug, int(row["n_train"]),
                          int(row["train_R"]) if variant == VARIANTS[1] else None)
                if target not in cache:
                    cache[target] = control_predictions(taskdir, folds, *target, count)
                sets = cache[target]
                override = None
            matched = [value for value in (auroc_on(test, probs) for probs in sets) if value is not None]
            rows.append(gap_row("fold", variant, drug, strategy, fold, test,
                                {**base, "status_override": override}, a_rand, a_hold, matched, pub, count))
            if variant == "size_and_balance" and no_deficit:
                continue
            acc = pooled[variant][(drug, strategy)]
            acc["rows"] += test
            acc["random"].update(rand_p)
            acc["holdout"].update(hold_p)
            acc["matched"].append(sets)
            acc["tasks"] += 1
            acc["covered"] += 1
        pairs[(drug, strategy)] = pairs.get((drug, strategy), 0) + 1
    rows += pooled_rows(pooled, drops, count, pairs)
    return rows


def pooled_rows(pooled: dict, drops: dict, count: int, pairs: dict) -> list[dict]:
    """One row per variant, drug and strategy. A row that covers every task of the pair is checked against the
    published pooled figures; a partial row, which size_and_balance gives where a fold cannot supply the
    holdout's class balance, is marked and not checked, because it pools a different set of isolates."""
    out = []
    for variant in VARIANTS:
        for (drug, strategy), acc in sorted(pooled[variant].items()):
            test = acc["rows"]
            a_rand, a_hold = auroc_on(test, acc["random"]), auroc_on(test, acc["holdout"])
            pub = published(drops, drug, strategy, "pooled")
            complete = acc["covered"] == pairs.get((drug, strategy), 0)
            level = "pooled" if complete else "pooled_partial"
            if complete:
                check_published(f"{drug} {strategy} pooled", "AUROC_holdout", a_hold, pub.get("AUROC_holdout"))
                check_published(f"{drug} {strategy} pooled", "AUROC_comparator", a_rand, pub.get("AUROC_comparator"))
            matched = []
            for index in range(count):
                probs = {}
                for sets in acc["matched"]:
                    if index < len(sets):
                        probs.update(sets[index])
                value = auroc_on(test, probs)
                if value is not None:
                    matched.append(value)
            out.append(gap_row(level, variant, drug, strategy, f"{acc['tasks']}_tasks", test,
                               {"n_train": NA, "train_R": NA, "comparator_n_train_min": NA, "size_deficit": NA},
                               a_rand, a_hold, matched, pub, count))
    return out


CORR_FIELDS = "variable variant published_rho published_n residual_rho residual_n".split()


def correlation_rows(config: dict, decomposition_dir: Path, pooled: list[dict]) -> tuple[list[dict], dict]:
    explain = ed.read_tsv(Path(decomposition_dir) / "explain_generalisation_drop.tsv")
    variant = config["correlations"]["variant"]
    residual = {(r["antimicrobial"], r["split_strategy"]): r["residual_gap"] for r in pooled
                if r["variant"] == variant and r["level"] == "pooled"}
    joined = [{**r, "residual_gap": None if residual.get((r["antimicrobial"], r["holdout_strategy"]), NA) == NA
               else float(residual[(r["antimicrobial"], r["holdout_strategy"])])} for r in explain]
    rows = []
    for field in config["correlations"]["against"]:
        pub = ed._spearman([r[field] for r in joined], [r["delta_AUROC"] for r in joined])
        got = ed._spearman([r[field] for r in joined], [r["residual_gap"] for r in joined])
        rows.append({"variable": field, "variant": variant, "published_rho": fnum(pub["rho"]),
                     "published_n": pub["n"], "residual_rho": fnum(got["rho"]), "residual_n": got["n"]})
    return rows, {"pairs": len(joined), "with_residual": sum(r["residual_gap"] is not None for r in joined)}


def read_predictions(path: Path) -> dict:
    """Frozen predictions keyed by (cohort, drug, strategy) for the random split and by task for the holdouts."""
    out = defaultdict(dict)
    for key, rows in ed.load_predictions(path).items():
        cohort, drug, strategy, fold = key
        if cohort != COHORT:
            continue
        if strategy == "random":
            out[(cohort, drug, "random")].update(rows)
        elif strategy in HOLDOUTS:
            out[(cohort, drug, strategy, fold)] = rows
    return out


def stage_report(config: dict, outdir: Path, benchmark_dir: Path, decomposition_dir: Path, population: Path,
                 baseline: Path) -> dict:
    p = paths(outdir)
    _, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    preds = read_predictions(Path(benchmark_dir) / "predictions.tsv.gz")
    drops = {(r["antimicrobial"], r["holdout_strategy"],
              r["fold_or_holdout_id"] if r["level"] == "fold" else "pooled"): r
             for r in pop.read_tsv(Path(benchmark_dir) / "generalisation_drop.tsv")
             if r["cohort"] == COHORT and r["comparator"] == "random"}
    rows = gap_rows(config, outdir, tasks, preds, drops)
    write_tsv(p["matched_gap"], GAP_FIELDS, rows)
    pooled = [r for r in rows if r["level"].startswith("pooled")]
    corr, joined = correlation_rows(config, decomposition_dir, pooled)
    write_tsv(p["correlations"], CORR_FIELDS, corr)
    folds_only = [r for r in rows if r["level"] == "fold" and r["variant"] == "size_only"]
    medians = [float(r["matched_gap_median"]) for r in folds_only if r["matched_gap_median"] != NA]
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "tasks": len(folds_only),
               "pooled_rows": dict(Counter(f"{r['level']}:{r['variant']}" for r in pooled)),
               "by_status": dict(Counter(r["status"] for r in folds_only)),
               "median_matched_gap_size_only": fnum(float(np.median(medians)) if medians else None),
               "correlations": corr, "explain_pairs": joined,
               "targets_sha256": pop.sha256(p["targets"]), "written_at": now()}
    gb.write_json(p["summary"], summary)
    return {k: summary[k] for k in ("tasks", "pooled_rows", "by_status",
                                   "median_matched_gap_size_only")}


# ---------------------------------------------------------------- command line

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("freeze", "check", "plan", "run", "report"))
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--benchmark", type=Path, required=True, help="generalisation_v1 output directory")
    parser.add_argument("--decomposition", type=Path, required=True, help="error_decomposition_v1 output directory")
    parser.add_argument("--representation", type=Path,
                        help="representation_sensitivity_v1 output directory (freeze, check)")
    parser.add_argument("--population", type=Path, help="PR #6 population build directory")
    parser.add_argument("--baseline", type=Path, help="PR #7 baseline build directory")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--variant", choices=VARIANTS, help="fit one control variant (run)")
    parser.add_argument("--only", help="regular expression on control fit IDs (run)")
    parser.add_argument("--limit", type=int, help="fit at most this many control fits (run)")
    parser.add_argument("--base-seed", type=int, default=20261220, help="base seed written by freeze")
    parser.add_argument("--memory-gb", type=float,
                        help="job memory (run): start fits only while their estimated memory fits 75%% of it")
    args = parser.parse_args(argv)
    p = paths(args.outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    representation = args.representation or (Path(args.benchmark).parent / "representation_sensitivity_v1")

    if args.command == "freeze":
        config = {**design(args.base_seed),
                  "upstream": upstream_block(args.benchmark, args.decomposition, representation)}
        if args.config.exists():
            if json.loads(args.config.read_text(encoding="utf-8")) != config:
                raise ValueError(f"{args.config} already exists and differs; start a new config version")
        else:
            gb.write_json(args.config, config)
        print(json.dumps({"config": str(args.config), "config_sha256": pop.sha256(args.config),
                          "config_version": config["config_version"], "draws": config["draws"]["count"]}))
        return 0

    config = load_config(args.config)
    up = check_upstream(config, args.benchmark, args.decomposition, representation)

    if args.command == "check":
        if args.population is None or args.baseline is None:
            parser.error("check needs --population and --baseline")
        _, tasks, _ = load_benchmark(config, args.benchmark, args.population, args.baseline)
        scope, folds = holdout_tasks(tasks), random_folds(tasks)
        sizes = sorted(len(t["train"]) for t in scope)
        manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                    "config_sha256": pop.sha256(args.config), "upstream": up, "tasks": len(scope),
                    "tasks_by_strategy": dict(Counter(t["strategy"] for t in scope)),
                    "antimicrobials": len({t["antimicrobial"] for t in scope}),
                    "comparator_folds": {drug: len(f) for drug, f in sorted(folds.items())},
                    "n_train_min": sizes[0] if sizes else None, "n_train_max": sizes[-1] if sizes else None,
                    "checked_at": now()}
        gb.write_json(p["manifest"], manifest)
        print(json.dumps({k: manifest[k] for k in ("tasks", "tasks_by_strategy", "antimicrobials", "n_train_min",
                                                   "n_train_max")}))
        return 0

    read_manifest(p, args.config)
    if args.population is None or args.baseline is None:
        parser.error(f"{args.command} needs --population and --baseline")

    if args.command == "plan":
        print(json.dumps(stage_plan(config, args.outdir, args.benchmark, args.population, args.baseline)))
        return 0
    if args.command == "run":
        s = stage_run(config, args.config, args.outdir, args.benchmark, args.population, args.baseline,
                      args.workers, args.variant, args.only, args.limit, args.memory_gb)
        print(json.dumps(s))
        return 0 if not s["failed"] else 1
    print(json.dumps(stage_report(config, args.outdir, args.benchmark, args.decomposition, args.population,
                                  args.baseline)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
