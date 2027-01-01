#!/usr/bin/env python3
"""A second and a third model family on the frozen splits (model_family_v1).

The submitted analysis reports one family, L1-penalised logistic regression on
FracMinHash 31-mers. That leaves the gaps resting on one family. L1
sparsity may itself be what keeps the model off the lineage background, so a
family that retains every column and a nonlinear family should be fitted on the
same splits and compared by generalisation gap rather than by peak
performance. This stage fits L2 logistic regression and LightGBM on the frozen
common-cohort tasks with everything outside the model held at the published
values. Design: decision 0018.

Commands, run in this order:
  freeze  write the analysis config with the upstream hashes; nothing is built
  check   rebuild the frozen tasks, verify every split hash, write the manifest
  pilot   fit the largest tasks of each family and record time and peak memory
  run     fit one family's tasks against the published matrix (resumable)
  report  gaps per family, the reproduction gate, and the comparison table

The L1 family is refitted here through this stage's own code path and has to
reproduce the published gaps to six decimals before any comparison is made.
"""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import copy
import json
import os
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import error_decomposition as ed  # noqa: E402
import generalisation_benchmark as gb  # noqa: E402
import label_sensitivity as ls  # noqa: E402
import population_structure as pop  # noqa: E402
import representation_sensitivity as rs  # noqa: E402

VERSION = "1.0.0"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "model_family_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/model_family_v1.json"
COHORT = "common"
STRATEGIES = ls.STRATEGIES
HOLDOUTS = ls.HOLDOUTS
ARMS = ("l1", "l2", "lightgbm")
PUBLISHED_RHO = dict(ls.PUBLISHED_RHO)
ROUNDING = ls.ROUNDING
REQUIRED_KEYS = ("analysis_version", "config_version", "cohort_id", "description", "decision_record",
                 "scope", "families", "selection", "published_correlations", "features", "upstream")

write_tsv, now = gb.write_tsv, gb.now
resolve, fnum = ls.resolve, ls.fnum
UpstreamError, ScopeError = ls.UpstreamError, ls.ScopeError


# ---------------------------------------------------------------- config

def model_blocks(published: dict) -> dict:
    """One model block per family. L1 is the published block, copied, so the gate refits the published model."""
    l1 = copy.deepcopy(published)
    l1["family"] = "logistic regression"
    l2 = copy.deepcopy(l1)
    l2["penalty"] = "l2"
    lgbm = {"family": "gradient boosted trees", "library": "lightgbm 4.7.0",
            "grid": [7, 31, 127], "grid_parameter": "num_leaves", "n_estimators": 300,
            "learning_rate": 0.1, "min_child_samples": 20, "class_weight": "balanced",
            "threshold": published["threshold"], "threshold_policy": published["threshold_policy"],
            "inner_folds": published["inner_folds"], "inner_unit": published["inner_unit"],
            "selection_metric": published["selection_metric"],
            "determinism": "num_threads 1, deterministic true, force_row_wise true; parallelism across tasks"}
    return {"l1": l1, "l2": l2, "lightgbm": lgbm}


def design(published_model: dict) -> dict:
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "cohort_id": "ecoli_research_v1",
        "description": ("L2-penalised logistic regression and LightGBM gradient-boosted trees on the "
                        "frozen common-cohort tasks, with the published L1 family refitted as the "
                        "reproduction gate; generalisation gaps compared, not peak performance."),
        "decision_record": "docs/decisions/0018-ecoli-second-model-family.md",
        "scope": {"cohort": COHORT, "strategies": list(STRATEGIES),
                  "note": ("the frozen splits of generalisation_v1, reused unchanged; only the model "
                           "block differs between families")},
        "families": model_blocks(published_model),
        "selection": {"rule": ("each family selects one hyperparameter from a grid of three by the "
                               "published three-fold grouped inner cross-validation on training "
                               "isolates alone, highest mean inner AUROC, ties to the more constrained "
                               "setting"),
                      "inner_seed": "the published inner_cv seed",
                      "note": "no family is given a wider grid or a different selection rule"},
        "published_correlations": dict(PUBLISHED_RHO),
        "features": {"scaled": 200, "ksize": 31, "hash_seed": 42,
                     "note": ("the published matrix and the published per-task filter, both unchanged; "
                              "LightGBM reads float32, so one task's submatrices are cast on the way in")},
    }


def load_config(path: Path) -> dict:
    config = json.loads(Path(path).read_text(encoding="utf-8"))
    for key in REQUIRED_KEYS:
        if key not in config:
            raise ValueError(f"analysis config lacks {key}")
    if config["analysis_version"] != ANALYSIS_VERSION or config["config_version"] != CONFIG_VERSION:
        raise ValueError(f"this builder reads {ANALYSIS_VERSION} config {CONFIG_VERSION} only")
    if config["scope"]["cohort"] != COHORT or tuple(config["scope"]["strategies"]) != STRATEGIES:
        raise ValueError("the config's scope is not the frozen one")
    if tuple(config["families"]) != ARMS:
        raise ValueError("the config's families are not the frozen ones")
    if config["published_correlations"] != PUBLISHED_RHO:
        raise ValueError("the config does not pin the published correlations")
    if config["features"]["scaled"] != 200:
        raise ValueError("this analysis runs at the published density only")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "model_family_manifest.json", "scope": o / "task_scope.tsv",
            "pilot": o / "fit_pilot.json", "gaps": o / "gap_by_family.tsv",
            "comparison": o / "gap_comparison.tsv", "correlations": o / "correlations.tsv",
            "selection": o / "selected_parameters.tsv", "contrast": o / "family_contrast.tsv",
            "summary": o / "summary.json",
            "families": o / "families"}


def family_paths(outdir: Path, family: str) -> dict:
    a = paths(outdir)["families"] / family
    return {"root": a, "fits": a / "fits", "run_record": a / "run_record.json"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = {
    "generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
    "genome_manifest": "benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv",
}


def upstream_block(benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path,
                   baseline: Path) -> dict:
    b = Path(benchmark_dir)
    files = {name: resolve(path) for name, path in UPSTREAM_FILES.items()}
    files["benchmark_manifest"] = b / "benchmark_manifest.json"
    files["predictions"] = b / "predictions.tsv.gz"
    files["feature_manifest"] = b / "matrix" / "feature_manifest.json"
    files["generalisation_drop"] = b / "generalisation_drop.tsv"
    files["fold_metrics"] = b / "fold_metrics.tsv"
    files["genome_verification"] = b / "genome_verification.tsv"
    files["baseline_endpoints"] = Path(baseline) / "genotype_phenotype_endpoints.tsv"
    files["explain_generalisation_drop"] = Path(decomposition_dir) / "explain_generalisation_drop.tsv"
    files["fit_pilot"] = Path(representation_dir) / "pilot" / "fit_pilot_scaled_200.json"
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {missing}")
    out = {}
    for name, path in sorted(files.items()):
        if name in UPSTREAM_FILES:
            out[name] = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        out[f"{name}_sha256"] = pop.sha256(path)
    return out


def check_upstream(config: dict, benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path,
                   baseline: Path) -> dict:
    got = upstream_block(benchmark_dir, decomposition_dir, representation_dir, baseline)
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


# ---------------------------------------------------------------- tasks and configs

def frozen_tasks(config: dict, benchmark_dir: Path, population: Path, baseline: Path):
    """The published tasks of the common cohort, rebuilt; stops unless every split hash matches."""
    inputs, tasks, _ = ls.load_published(config, benchmark_dir, population, baseline)
    return inputs, [t for t in tasks if t["cohort"] == COHORT]


def family_config(published_config: dict, config: dict, family: str) -> dict:
    out = copy.deepcopy(published_config)
    out["model"] = copy.deepcopy(config["families"][family])
    return out


SCOPE_FIELDS = ("task_id", "antimicrobial", "split_strategy", "fold_or_holdout_id", "n_train", "n_test",
                "train_R", "test_R", "split_sha256")


def scope_rows(tasks: list[dict]) -> list[dict]:
    rows = []
    for t in sorted(tasks, key=lambda x: x["task_id"]):
        rows.append({"task_id": t["task_id"], "antimicrobial": t["antimicrobial"],
                     "split_strategy": t["strategy"], "fold_or_holdout_id": t["fold"],
                     "n_train": len(t["train"]), "n_test": len(t["test"]),
                     "train_R": sum(e["phenotype"] == "R" for e in t["train"]),
                     "test_R": sum(e["phenotype"] == "R" for e in t["test"]),
                     "split_sha256": gb.task_digest(t)})
    return rows


# ---------------------------------------------------------------- stages

def stage_freeze(config_path: Path, benchmark_dir: Path, decomposition_dir: Path,
                 representation_dir: Path, baseline: Path) -> dict:
    published = gb.load_config(resolve(UPSTREAM_FILES["generalisation_config"]))
    config = design(published["model"])
    config["upstream"] = upstream_block(benchmark_dir, decomposition_dir, representation_dir, baseline)
    gb.write_json(Path(config_path), config)
    return {"config": str(config_path), "config_sha256": pop.sha256(Path(config_path)),
            "families": list(ARMS),
            "grids": {f: gb.model_grid(b) for f, b in config["families"].items()}}


def stage_check(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                decomposition_dir: Path, representation_dir: Path, population: Path,
                baseline: Path) -> dict:
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    up = check_upstream(config, benchmark_dir, decomposition_dir, representation_dir, baseline)
    inputs, tasks = frozen_tasks(config, benchmark_dir, population, baseline)
    write_tsv(p["scope"], SCOPE_FIELDS, scope_rows(tasks))
    manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                "config_sha256": pop.sha256(config_path), "upstream": up,
                "tasks": len(tasks),
                "tasks_by_strategy": dict(Counter(t["strategy"] for t in tasks)),
                "antimicrobials": len({t["antimicrobial"] for t in tasks}),
                "n_train_min": min(len(t["train"]) for t in tasks),
                "n_train_max": max(len(t["train"]) for t in tasks), "written_at": now()}
    gb.write_json(p["manifest"], manifest)
    return {k: manifest[k] for k in ("tasks", "tasks_by_strategy", "antimicrobials", "n_train_min",
                                     "n_train_max")}


def stage_pilot(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                baseline: Path, n_largest: int) -> dict:
    """The largest tasks of each family, fitted one at a time, to size the full run."""
    p = paths(outdir)
    read_manifest(p, config_path)
    inputs, tasks = frozen_tasks(config, benchmark_dir, population, baseline)
    picked = rs.fit_pilot_tasks(tasks, n_largest)
    keep = ("isolate_id", "phenotype", "split_unit")
    slim = [{**t, "train": [{k: e[k] for k in keep} for e in t["train"]],
             "test": [{k: e[k] for k in keep} for e in t["test"]]} for t in picked]
    mdir = str(Path(benchmark_dir) / "matrix")
    out = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
           "config_sha256": pop.sha256(config_path), "tasks": [t["task_id"] for t in picked],
           "machine": os.uname().nodename, "cpus": os.cpu_count(), "fits": []}
    for family in ARMS:
        cfg = family_config(inputs["config"], config, family)
        for t in slim:
            # a fresh process per fit, so the peak memory belongs to that fit alone
            with ProcessPoolExecutor(max_workers=1) as pool:
                rec = pool.submit(rs._fit_only, (t, mdir, cfg)).result()
            rec["family"] = family
            out["fits"].append(rec)
            print(f"{now()} {family} {t['task_id']} {rec.get('seconds')}s "
                  f"{round((rec.get('peak_rss_bytes') or 0) / 2 ** 30, 1)} GiB", flush=True)
    out["finished_at"] = now()
    gb.write_json(p["pilot"], out)
    return {"fits": len(out["fits"]),
            "peak_gib_by_family": {f: round(max((r["peak_rss_bytes"] or 0) for r in out["fits"]
                                                if r["family"] == f) / 2 ** 30, 2) for f in ARMS},
            "seconds_by_family": {f: [r.get("seconds") for r in out["fits"] if r["family"] == f]
                                  for f in ARMS}}


def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
              baseline: Path, representation_dir: Path, family: str, workers: int, only: str | None,
              memory_gb: float | None) -> dict:
    p, a = paths(outdir), family_paths(outdir, family)
    read_manifest(p, config_path)
    if family not in ARMS:
        raise ScopeError(f"unknown family {family}")
    inputs, tasks = frozen_tasks(config, benchmark_dir, population, baseline)
    frozen = {r["task_id"]: r["split_sha256"] for r in pop.read_tsv(p["scope"])}
    if {t["task_id"]: gb.task_digest(t) for t in tasks} != frozen:
        raise ScopeError("rebuilt splits differ from the scope written by the check stage")
    a["root"].mkdir(parents=True, exist_ok=True)
    cfg = family_config(inputs["config"], config, family)
    matrix = Path(benchmark_dir) / "matrix"
    if memory_gb:
        counts = rs.run_tasks_packed(tasks, matrix, a["fits"], cfg, workers,
                                     0.75 * memory_gb * 2 ** 30,
                                     ls.packing_rate(config, representation_dir), only)
    else:
        counts = gb.run_tasks(tasks, matrix, a["fits"], cfg, workers, only)
    counts = Counter(counts)
    peak, per_fit = 0, {}
    for t in tasks:
        f = a["fits"] / "tasks" / f"{t['task_id']}.json"
        if not f.exists():
            continue
        st = json.loads(f.read_text(encoding="utf-8"))
        peak = max(peak, int(st.get("max_rss_bytes") or 0))
        per_fit[t["task_id"]] = {k: st.get(k) for k in ("status", "n_train", "features_used", "C",
                                                        "nonzero_coefficients", "max_rss_bytes",
                                                        "seconds", "reason")}
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
              "family": family, "config_sha256": pop.sha256(config_path),
              "task_scope_sha256": pop.sha256(p["scope"]), "counts": dict(counts),
              "completed": counts["success"],
              "failed": counts["failed"] + counts["resource_failed"],
              "peak_rss_bytes": peak or None, "per_fit": per_fit, "finished_at": now()}
    gb.write_json(a["run_record"], record)
    return {k: record[k] for k in ("family", "counts", "completed", "failed", "peak_rss_bytes")}


GAP_FIELDS = ("family", "antimicrobial", "holdout_strategy", "folds", "N", "N_R", "AUROC_comparator",
              "AUROC_holdout", "delta_AUROC", "published_delta_AUROC", "difference_from_published",
              "unseen_mechanism_fraction", "lineage_shift")

COMPARE_FIELDS = ("antimicrobial", "holdout_strategy", "N", "N_R", "l1_delta_AUROC", "l2_delta_AUROC",
                  "lightgbm_delta_AUROC", "l2_minus_l1", "lightgbm_minus_l1", "largest_gap_family",
                  "l1_AUROC_holdout", "l2_AUROC_holdout", "lightgbm_AUROC_holdout",
                  "unseen_mechanism_fraction")

CORR_FIELDS = ("family", "variable", "rho", "n", "published_rho", "published_n")

CONTRAST_FIELDS = ("contrast", "scope", "n", "median_difference", "ci_lower", "ci_upper",
                   "pairs_wider_gap", "pairs_narrower_gap", "wilcoxon_p")

CONTRAST_SEED = 20261226
CONTRAST_RESAMPLES = 10000


def contrast_rows(gaps: dict, seed: int = CONTRAST_SEED) -> list:
    """Paired differences in generalisation gap between each added family and the published one, over the
    drug and holdout pairs both of them fitted. The interval is a percentile bootstrap over those pairs,
    so it answers whether a difference holds across drugs, not how precisely one pair's gap is measured.
    The published per-pair intervals are unchanged and stay the place to read a single pair's precision."""
    from scipy.stats import wilcoxon
    rng = np.random.default_rng(seed)
    rows = []
    strategies = sorted({key[1] for key in gaps["l1"]})
    for family in ("l2", "lightgbm"):
        for scope in ["all"] + strategies:
            d = []
            for key in sorted(gaps["l1"]):
                if scope != "all" and key[1] != scope:
                    continue
                a = gaps["l1"][key]["delta_AUROC"]
                b = gaps[family].get(key, {}).get("delta_AUROC")
                if a is None or b is None:
                    continue
                d.append(b - a)
            if not d:
                continue
            arr = np.asarray(d, dtype=float)
            boot = np.median(rng.choice(arr, size=(CONTRAST_RESAMPLES, arr.size), replace=True), axis=1)
            lo, hi = (float(v) for v in np.percentile(boot, [2.5, 97.5]))
            wide = int((arr > 0).sum())
            narrow = int((arr < 0).sum())
            pval = float(wilcoxon(arr).pvalue) if arr.size > 1 and np.any(arr != 0) else None
            rows.append({"contrast": f"{family}_minus_l1", "scope": scope, "n": arr.size,
                         "median_difference": fnum(float(np.median(arr))),
                         "ci_lower": fnum(lo), "ci_upper": fnum(hi),
                         "pairs_wider_gap": wide, "pairs_narrower_gap": narrow,
                         # three significant figures, not the six decimals the AUROC columns use:
                         # a p of 1e-13 would otherwise be written as zero.
                         "wilcoxon_p": NA if pval is None else f"{pval:.3g}"})
    return rows

SELECT_FIELDS = ("family", "antimicrobial", "split_strategy", "fold_or_holdout_id", "n_train",
                 "features_used", "selected_parameter", "nonzero_coefficients", "seconds")


def published_novelty(decomposition_dir: Path) -> dict:
    out = {}
    for r in pop.read_tsv(Path(decomposition_dir) / "explain_generalisation_drop.tsv"):
        if r.get("cohort", COHORT) != COHORT:
            continue
        out[(r["antimicrobial"], r["holdout_strategy"])] = r
    return out


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                 decomposition_dir: Path, population: Path, baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    inputs, tasks = frozen_tasks(config, benchmark_dir, population, baseline)
    novelty = published_novelty(decomposition_dir)
    # One row of the published table per drug and holdout: the pooled gap against the random
    # comparator on the same test isolates, which is the quantity the paper reports.
    published = {(r["antimicrobial"], r["holdout_strategy"]): r
                 for r in pop.read_tsv(Path(benchmark_dir) / "generalisation_drop.tsv")
                 if r["cohort"] == COHORT and r["comparator"] == "random" and r["level"] == "pooled"}
    gaps, select_rows, missing = {}, [], {}
    for family in ARMS:
        a = family_paths(outdir, family)
        taskdir = a["fits"] / "tasks"
        absent = [t["task_id"] for t in tasks
                  if not (taskdir / f"{t['task_id']}.tsv").exists()]
        missing[family] = len(absent)
        if absent:
            raise ScopeError(f"{family}: {len(absent)} tasks have no predictions, first {absent[:3]}")
        cache = {}

        def probs_of(drug, strategy, fold, _dir=taskdir, _cache=cache):
            key = (drug, strategy, fold)
            if key not in _cache:
                tid = next(t["task_id"] for t in tasks if t["antimicrobial"] == drug
                           and t["strategy"] == strategy and t["fold"] == fold)
                _cache[key] = ls.read_fit_predictions(_dir, tid)
            return _cache[key]

        gaps[family] = ls.gap_table(tasks, probs_of)
        for t in sorted(tasks, key=lambda x: x["task_id"]):
            f = a["fits"] / "tasks" / f"{t['task_id']}.json"
            st = json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}
            select_rows.append({"family": family, "antimicrobial": t["antimicrobial"],
                                "split_strategy": t["strategy"], "fold_or_holdout_id": t["fold"],
                                "n_train": len(t["train"]), "features_used": st.get("features_used", NA),
                                "selected_parameter": st.get("C", NA),
                                "nonzero_coefficients": st.get("nonzero_coefficients") or NA,
                                "seconds": st.get("seconds", NA)})
    gap_rows, worst = [], []
    for family in ARMS:
        for (drug, strategy), g in sorted(gaps[family].items()):
            pub = published.get((drug, strategy), {})
            want = pub.get("delta_AUROC")
            diff = (None if g["delta_AUROC"] is None or want in (None, NA, "")
                    else g["delta_AUROC"] - float(want))
            if family == "l1":
                ls.check_published(f"l1 {drug} {strategy}", "delta_AUROC", g["delta_AUROC"], want)
                ls.check_published(f"l1 {drug} {strategy}", "AUROC_holdout", g["AUROC_holdout"],
                                   pub.get("AUROC_holdout"))
            nv = novelty.get((drug, strategy), {})
            gap_rows.append({"family": family, "antimicrobial": drug, "holdout_strategy": strategy,
                             "folds": g["folds"], "N": g["N"], "N_R": g["N_R"],
                             "AUROC_comparator": fnum(g["AUROC_comparator"]),
                             "AUROC_holdout": fnum(g["AUROC_holdout"]),
                             "delta_AUROC": fnum(g["delta_AUROC"]),
                             "published_delta_AUROC": want if want not in (None, "") else NA,
                             "difference_from_published": fnum(diff),
                             "unseen_mechanism_fraction": nv.get("unseen_mechanism_fraction", NA),
                             "lineage_shift": nv.get("lineage_shift", NA)})
    write_tsv(p["gaps"], GAP_FIELDS, gap_rows)
    write_tsv(p["selection"], SELECT_FIELDS, select_rows)
    compare = []
    for key in sorted(gaps["l1"]):
        drug, strategy = key
        g = {f: gaps[f].get(key, {}) for f in ARMS}
        d = {f: g[f].get("delta_AUROC") for f in ARMS}
        if any(v is None for v in d.values()):
            largest = NA
        else:
            largest = max(ARMS, key=lambda f: d[f])
        nv = novelty.get(key, {})
        compare.append({"antimicrobial": drug, "holdout_strategy": strategy,
                        "N": g["l1"].get("N", NA), "N_R": g["l1"].get("N_R", NA),
                        "l1_delta_AUROC": fnum(d["l1"]), "l2_delta_AUROC": fnum(d["l2"]),
                        "lightgbm_delta_AUROC": fnum(d["lightgbm"]),
                        "l2_minus_l1": fnum(None if d["l2"] is None or d["l1"] is None
                                            else d["l2"] - d["l1"]),
                        "lightgbm_minus_l1": fnum(None if d["lightgbm"] is None or d["l1"] is None
                                                  else d["lightgbm"] - d["l1"]),
                        "largest_gap_family": largest,
                        "l1_AUROC_holdout": fnum(g["l1"].get("AUROC_holdout")),
                        "l2_AUROC_holdout": fnum(g["l2"].get("AUROC_holdout")),
                        "lightgbm_AUROC_holdout": fnum(g["lightgbm"].get("AUROC_holdout")),
                        "unseen_mechanism_fraction": nv.get("unseen_mechanism_fraction", NA)})
    write_tsv(p["comparison"], COMPARE_FIELDS, compare)
    corr_rows = []
    for family in ARMS:
        for variable in ("unseen_mechanism_fraction", "lineage_shift"):
            pairs = []
            for key, g in gaps[family].items():
                v = novelty.get(key, {}).get(variable)
                if g["delta_AUROC"] is None or v in (None, NA, ""):
                    continue
                pairs.append((float(v), g["delta_AUROC"]))
            s = ls.spearman(pairs)
            corr_rows.append({"family": family, "variable": variable, "rho": fnum(s["rho"]),
                              "n": s["n"], "published_rho": PUBLISHED_RHO[variable],
                              "published_n": 84})
            if family == "l1":
                ls.check_published("l1", variable, s["rho"], PUBLISHED_RHO[variable])
    write_tsv(p["correlations"], CORR_FIELDS, corr_rows)
    contrasts = contrast_rows(gaps)
    write_tsv(p["contrast"], CONTRAST_FIELDS, contrasts)
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(config_path), "tasks": len(tasks),
               "pairs": len(compare), "missing_predictions": missing,
               "median_gap": {f: fnum(float(np.median([v["delta_AUROC"] for v in gaps[f].values()
                                                       if v["delta_AUROC"] is not None]))) for f in ARMS},
               "largest_gap_family_counts": dict(Counter(r["largest_gap_family"] for r in compare)),
               "correlations": {r["family"] + "/" + r["variable"]: r["rho"] for r in corr_rows},
               "contrast_all_pairs": {r["contrast"]: {k: r[k] for k in
                                                      ("median_difference", "ci_lower", "ci_upper",
                                                       "wilcoxon_p")}
                                      for r in contrasts if r["scope"] == "all"},
               "finished_at": now()}
    gb.write_json(p["summary"], summary)
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("command", choices=("freeze", "check", "pilot", "run", "report"))
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    ap.add_argument("--outdir", type=Path)
    ap.add_argument("--benchmark", type=Path, required=True)
    ap.add_argument("--decomposition", type=Path, required=True)
    ap.add_argument("--representation", type=Path, required=True)
    ap.add_argument("--population", type=Path, required=True)
    ap.add_argument("--baseline", type=Path, required=True)
    ap.add_argument("--family", choices=ARMS)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--only", default=None, help="fit one task id only")
    ap.add_argument("--memory-gb", type=float, default=None)
    ap.add_argument("--largest", type=int, default=2)
    a = ap.parse_args(argv)
    if a.command == "freeze":
        out = stage_freeze(a.config, a.benchmark, a.decomposition, a.representation, a.baseline)
    else:
        if a.outdir is None:
            ap.error("--outdir is required")
        config = load_config(a.config)
        if a.command == "check":
            out = stage_check(config, a.config, a.outdir, a.benchmark, a.decomposition,
                              a.representation, a.population, a.baseline)
        elif a.command == "pilot":
            out = stage_pilot(config, a.config, a.outdir, a.benchmark, a.population, a.baseline,
                              a.largest)
        elif a.command == "run":
            if a.family is None:
                ap.error("--family is required for run")
            out = stage_run(config, a.config, a.outdir, a.benchmark, a.population, a.baseline,
                            a.representation, a.family, a.workers, a.only, a.memory_gb)
        else:
            out = stage_report(config, a.config, a.outdir, a.benchmark, a.decomposition,
                               a.population, a.baseline)
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
