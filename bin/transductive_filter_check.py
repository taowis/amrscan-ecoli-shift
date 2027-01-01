#!/usr/bin/env python3
"""Refit the E. coli generalisation benchmark without its cohort-wide feature steps.

Two steps before the per-task filter read all 10,521 genomes: a prune of
features carried by fewer than five or absent from fewer than five of them, and
a merge of k-mers whose presence agrees on every row. Neither reads a label, but
both read the test genomes, which is the concern this stage addresses. This stage
rebuilds the matrix with the prune thresholds at one and the merge switched off,
refits every common-cohort task on the frozen splits, and reports what moved.
Design: decision 0016.

Commands, run in this order:
  freeze  write the analysis config with the upstream hashes; nothing is built
  check   verify every frozen input and the task scope, and write the manifest
  matrix  build the alternative presence matrix from the frozen sketches
  pilot   fit four tasks spanning the training size range and record their peak
          memory, so the full job can be sized for the wider matrix
  run     refit every task in scope against the alternative matrix (resumable)
  report  per-task and pooled AUROC under both matrices, and the published gaps
          recomputed

Nothing here changes a generalisation_v1 output; the frozen splits are reused
unchanged and a task whose split hash has moved stops the stage.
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

VERSION = "1.0.1"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "transductive_filter_check_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/transductive_filter_check_v1.json"
COHORT = "common"
STRATEGIES = ("random", "random_cluster", "lineage", "project", "country", "geography", "temporal")
HOLDOUTS = ("lineage", "project", "country", "geography", "temporal")
ROUNDING = 5e-7
REQUIRED_KEYS = ("analysis_version", "config_version", "cohort_id", "description", "decision_record",
                 "scope", "matrix", "features", "upstream")

write_tsv, now, sha256_bytes = gb.write_tsv, gb.now, gb.sha256_bytes


class UpstreamError(ValueError):
    pass


class ScopeError(ValueError):
    pass


def resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


# ---------------------------------------------------------------- config

def design() -> dict:
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "cohort_id": "ecoli_research_v1",
        "description": ("Refit of every common-cohort task on a presence matrix built without the "
                        "cohort-wide prune and without the merge of identical presence patterns."),
        "decision_record": "docs/decisions/0016-ecoli-transductive-filter-check.md",
        "scope": {"cohort": COHORT, "strategies": list(STRATEGIES),
                  "note": "every frozen fold of the common cohort, so the answer rests on no chosen subset"},
        "matrix": {"min_present": 0, "min_absent": 0, "deduplicate_identical_columns": False,
                   "note": ("both cohort-wide steps are removed together; the per-task filter, which counts "
                            "training isolates only, is left exactly as published")},
        "features": {"scaled": 200, "ksize": 31, "hash_seed": 42,
                     "note": "the same sketches as the published run, read again with different matrix rules"},
        "pilot": {"fits": 4, "note": "tasks at the minimum, two inner quantiles and the maximum training size"},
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
    m = config["matrix"]
    if m["min_present"] != 0 or m["min_absent"] != 0 or m["deduplicate_identical_columns"]:
        raise ValueError("the config does not remove both cohort-wide feature steps")
    if config["features"]["scaled"] != 200:
        raise ValueError("this analysis runs at the published density only")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "transductive_filter_check_manifest.json", "scope": o / "task_scope.tsv",
            "matrix": o / "matrix", "pilot": o / "pilot", "fits": o / "fits",
            "run_record": o / "run_record.json", "comparison": o / "auroc_comparison.tsv",
            "summary": o / "summary.json"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = {
    "generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
    "genome_manifest": "benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv",
}


def upstream_block(benchmark_dir: Path, representation_dir: Path) -> dict:
    b = Path(benchmark_dir)
    files = {name: resolve(path) for name, path in UPSTREAM_FILES.items()}
    files["benchmark_manifest"] = b / "benchmark_manifest.json"
    files["predictions"] = b / "predictions.tsv.gz"
    files["feature_manifest"] = b / "matrix" / "feature_manifest.json"
    files["generalisation_drop"] = b / "generalisation_drop.tsv"
    files["fold_metrics"] = b / "fold_metrics.tsv"
    files["genome_verification"] = b / "genome_verification.tsv"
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


def check_upstream(config: dict, benchmark_dir: Path, representation_dir: Path) -> dict:
    got = upstream_block(benchmark_dir, representation_dir)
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


def scope_tasks(tasks: list[dict]) -> list[dict]:
    return sorted([t for t in tasks if t["cohort"] == COHORT and t["strategy"] in STRATEGIES],
                  key=lambda t: t["task_id"])


def frozen_fit(benchmark_dir: Path, task_id: str) -> dict:
    path = Path(benchmark_dir) / "tasks" / f"{task_id}.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


SCOPE_FIELDS = ("task_id", "antimicrobial", "split_strategy", "fold_or_holdout_id", "n_train", "train_R",
                "n_test", "published_features_used", "published_C", "published_nonzero", "split_sha256")


def scope_rows(tasks: list[dict], benchmark_dir: Path) -> list[dict]:
    rows = []
    for t in tasks:
        f = frozen_fit(benchmark_dir, t["task_id"])
        if f.get("status") != "success":
            raise ScopeError(f"{t['task_id']} has no successful frozen fit to compare against")
        if f["split_sha256"] != gb.task_digest(t):
            raise ScopeError(f"{t['task_id']} split hash differs from its frozen record")
        rows.append({"task_id": t["task_id"], "antimicrobial": t["antimicrobial"],
                     "split_strategy": t["strategy"], "fold_or_holdout_id": t["fold"],
                     "n_train": len(t["train"]), "train_R": sum(e["phenotype"] == "R" for e in t["train"]),
                     "n_test": len(t["test"]), "published_features_used": f["features_used"],
                     "published_C": f["C"], "published_nonzero": f["nonzero_coefficients"],
                     "split_sha256": f["split_sha256"]})
    return rows


# ---------------------------------------------------------------- matrix

def stage_matrix(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    verification = Path(benchmark_dir) / "genome_verification.tsv"
    rows = [(r["isolate_id"], r["assembly_accession"]) for r in pop.read_tsv(verification)
            if r["status"] == "verified"]
    m, f = config["matrix"], config["features"]
    built = gb.build_matrix(Path(benchmark_dir) / "sketches", rows, m["min_present"], m["min_absent"],
                            m["deduplicate_identical_columns"])
    meta = {"params": {"method": "FracMinHash k-mer presence", "tool": "sourmash", "ksize": f["ksize"],
                       "scaled": f["scaled"], "seed": f["hash_seed"]},
            "genome_verification_sha256": pop.sha256(verification),
            "global_prune": {"min_present": m["min_present"], "min_absent": m["min_absent"],
                             "note": "no cohort-wide prune; every observed feature becomes a column"},
            "deduplicated": m["deduplicate_identical_columns"], "builder_version": VERSION,
            "analysis_version": config["analysis_version"]}
    manifest = gb.save_matrix(p["matrix"], built, rows, meta)
    published = json.loads((Path(benchmark_dir) / "matrix" / "feature_manifest.json").read_text(encoding="utf-8"))
    if manifest["rows"] != published["rows"]:
        raise ScopeError("the alternative matrix does not hold the published rows")
    if manifest["observed_features"] != published["observed_features"]:
        raise ScopeError("the sketches gave a different number of observed features")
    if manifest["patterns"] != manifest["kept_features"]:
        raise ScopeError("columns were merged although the merge is switched off")
    if manifest["kept_features"] != published["observed_features"]:
        raise ScopeError("features were pruned although the prune is switched off")
    return {k: manifest[k] for k in ("rows", "observed_features", "kept_features", "patterns", "nnz")}


# ---------------------------------------------------------------- fits

def pilot_tasks(tasks: list[dict], count: int) -> list[dict]:
    """The smallest and largest training sets and evenly spaced sizes between them."""
    ordered = sorted(tasks, key=lambda t: (len(t["train"]), t["task_id"]))
    if count >= len(ordered):
        return ordered
    idx = [round(i * (len(ordered) - 1) / (count - 1)) for i in range(count)]
    return [ordered[i] for i in sorted(set(idx))]


def stage_pilot(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    inputs, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    chosen = pilot_tasks(scope_tasks(tasks), config["pilot"]["fits"])
    # One task per child process and no memory cap: the point of the pilot is to measure what a child
    # needs, and only the packed runner records a fit's own peak memory. A checkpoint left by an earlier
    # pass without that figure is dropped, so the fit is repeated rather than reused without it.
    for t in chosen:
        st = p["pilot"] / "tasks" / f"{t['task_id']}.json"
        if st.exists() and "max_rss_bytes" not in json.loads(st.read_text(encoding="utf-8")):
            st.unlink()
    rs.run_tasks_packed(chosen, p["matrix"], p["pilot"], inputs["config"], 1, float("inf"), 0.0)
    fits = []
    for t in chosen:
        st = json.loads((p["pilot"] / "tasks" / f"{t['task_id']}.json").read_text(encoding="utf-8"))
        if st.get("status") != "success":
            raise ScopeError(f"pilot fit {t['task_id']} did not succeed")
        fits.append({"task_id": t["task_id"], "n_train": st["n_train"], "features_used": st["features_used"],
                     "peak_rss_bytes": st.get("max_rss_bytes"), "seconds": st.get("seconds"),
                     "bytes_per_train": (st["max_rss_bytes"] / st["n_train"]) if st.get("max_rss_bytes") else None})
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
              "config_sha256": pop.sha256(config_path), "fits": fits,
              "bytes_per_train": max(f["bytes_per_train"] for f in fits if f["bytes_per_train"]),
              "written_at": now()}
    gb.write_json(p["pilot"] / "fit_pilot.json", record)
    return {"fits": len(fits), "bytes_per_train": round(record["bytes_per_train"]),
            "peak_rss_gb": round(max(f["peak_rss_bytes"] for f in fits) / 2 ** 30, 1)}


def packing_rate(outdir: Path) -> float:
    """Peak bytes per training isolate measured by this stage's own pilot, plus 10%."""
    record = json.loads((paths(outdir)["pilot"] / "fit_pilot.json").read_text(encoding="utf-8"))
    return 1.1 * record["bytes_per_train"]


def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
              baseline: Path, workers: int, only: str | None, limit: int | None,
              memory_gb: float | None) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    inputs, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    scope = scope_tasks(tasks)
    if limit:
        scope = scope[:limit]
    if memory_gb:
        # a quarter of the job's memory stays free, as the stage 07 selection rule requires of the largest task
        counts = rs.run_tasks_packed(scope, p["matrix"], p["fits"], inputs["config"], workers,
                                     0.75 * memory_gb * 2 ** 30, packing_rate(outdir), only)
    else:
        counts = gb.run_tasks(scope, p["matrix"], p["fits"], inputs["config"], workers, only)
    record = run_record(config, config_path, outdir, scope)
    return {"tasks": len(scope), "counts": dict(counts), "completed": record["completed"],
            "failed": record["failed"]}


def run_record(config: dict, config_path: Path, outdir: Path, scope: list[dict]) -> dict:
    p = paths(outdir)
    taskdir = p["fits"] / "tasks"
    per_fit, counts, peak = {}, Counter(), 0
    for t in scope:
        path = taskdir / f"{t['task_id']}.json"
        if not path.exists():
            counts["not_run"] += 1
            continue
        st = json.loads(path.read_text(encoding="utf-8"))
        counts[st.get("status", "unknown")] += 1
        peak = max(peak, int(st.get("max_rss_bytes") or 0))
        per_fit[t["task_id"]] = {k: st.get(k) for k in ("status", "C", "features_used", "nonzero_coefficients",
                                                       "n_train", "n_test", "train_R", "split_sha256",
                                                       "max_rss_bytes", "seconds", "reason")}
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
              "config_sha256": pop.sha256(config_path), "task_scope_sha256": pop.sha256(p["scope"]),
              "feature_manifest_sha256": pop.sha256(p["matrix"] / "feature_manifest.json"),
              "counts": dict(counts), "completed": counts["success"],
              "failed": counts["failed"] + counts["resource_failed"], "peak_rss_bytes": peak,
              "per_fit": per_fit, "finished_at": now()}
    gb.write_json(p["run_record"], record)
    return record


# ---------------------------------------------------------------- report

def auroc_on(rows: list[dict], probs: dict) -> float | None:
    if not rows or not all(e["isolate_id"] in probs for e in rows):
        return None
    y = np.array([r["phenotype"] == "R" for r in rows], dtype=bool)
    if y.all() or not y.any():
        return None
    return gb.auroc(y, np.array([probs[r["isolate_id"]] for r in rows], dtype=float))


def read_fit_predictions(taskdir: Path, task_id: str) -> dict:
    path = Path(taskdir) / f"{task_id}.tsv"
    if not path.exists():
        return {}
    return {r["isolate_id"]: float(r["predicted_probability"]) for r in pop.read_tsv(path)}


def frozen_predictions(path: Path) -> dict:
    """Frozen predictions by (drug, strategy, fold) over the common cohort."""
    out = {}
    for key, rows in ed.load_predictions(path).items():
        cohort, drug, strategy, fold = key
        if cohort == COHORT:
            # the frozen table keeps a row per isolate; only the probability is compared here
            out[(drug, strategy, fold)] = {i: float(r["predicted_probability"]) for i, r in rows.items()}
    return out


def fnum(v, digits: int = 6):
    return NA if v is None else round(float(v), digits)


def check_published(label: str, name: str, got: float | None, want) -> None:
    # the published tables are written to six decimals, so agreement is checked at that precision
    if want in (None, NA, "") or got is None:
        return
    if abs(float(want) - got) > ROUNDING:
        raise UpstreamError(f"{label}: recomputed {name} {got} differs from the published {want}")


COMPARISON_FIELDS = ("level", "antimicrobial", "split_strategy", "fold_or_holdout_id", "N", "N_R",
                     "n_train", "published_features_used", "rebuilt_features_used", "feature_ratio",
                     "published_C", "rebuilt_C", "published_nonzero", "rebuilt_nonzero",
                     "published_auroc", "rebuilt_auroc", "delta_auroc", "status")


def fold_rows(scope: list[dict], tasks: dict, outdir: Path, benchmark_dir: Path, frozen: dict,
              fold_metrics: dict) -> list[dict]:
    p = paths(outdir)
    taskdir = p["fits"] / "tasks"
    rows = []
    for s in scope:
        tid = s["task_id"]
        task = tasks[tid]
        key = (s["antimicrobial"], s["split_strategy"], s["fold_or_holdout_id"])
        pub_probs = frozen.get(key, {})
        new_probs = read_fit_predictions(taskdir, tid)
        fit = json.loads((taskdir / f"{tid}.json").read_text(encoding="utf-8")) if (taskdir / f"{tid}.json").exists() else {}
        if fit and fit.get("split_sha256") not in (None, s["split_sha256"]):
            raise ScopeError(f"{tid} was refitted on a different split")
        pub = auroc_on(task["test"], pub_probs)
        check_published(tid, "fold AUROC", pub, fold_metrics.get(key, {}).get("AUROC"))
        new = auroc_on(task["test"], new_probs) if new_probs else None
        pf, rf = s["published_features_used"], fit.get("features_used")
        rows.append({"level": "fold", "antimicrobial": s["antimicrobial"],
                     "split_strategy": s["split_strategy"], "fold_or_holdout_id": s["fold_or_holdout_id"],
                     "N": s["n_test"], "N_R": sum(e["phenotype"] == "R" for e in task["test"]),
                     "n_train": s["n_train"], "published_features_used": pf,
                     "rebuilt_features_used": rf if rf is not None else NA,
                     "feature_ratio": fnum(rf / pf, 4) if rf else NA,
                     "published_C": s["published_C"], "rebuilt_C": fit.get("C", NA),
                     "published_nonzero": s["published_nonzero"],
                     "rebuilt_nonzero": fit.get("nonzero_coefficients", NA),
                     "published_auroc": fnum(pub), "rebuilt_auroc": fnum(new),
                     "delta_auroc": fnum(new - pub) if (new is not None and pub is not None) else NA,
                     "status": fit.get("status", "not_run")})
    return rows


def pooled_rows(scope: list[dict], tasks: dict, outdir: Path, frozen: dict, drops: dict) -> list[dict]:
    """Per drug and strategy, AUROC pooled over the strategy's folds under both matrices."""
    taskdir = paths(outdir)["fits"] / "tasks"
    groups = defaultdict(list)
    for s in scope:
        groups[(s["antimicrobial"], s["split_strategy"])].append(s)
    rows = []
    for (drug, strategy), members in sorted(groups.items()):
        test, pub_probs, new_probs = [], {}, {}
        for s in members:
            task = tasks[s["task_id"]]
            test.extend(task["test"])
            pub_probs.update(frozen.get((drug, strategy, s["fold_or_holdout_id"]), {}))
            new_probs.update(read_fit_predictions(taskdir, s["task_id"]))
        pub, new = auroc_on(test, pub_probs), auroc_on(test, new_probs) if new_probs else None
        if strategy in HOLDOUTS:
            check_published(f"{drug} {strategy}", "pooled holdout AUROC", pub,
                            drops.get((drug, strategy), {}).get("AUROC_holdout"))
        rows.append({"level": "pooled", "antimicrobial": drug, "split_strategy": strategy,
                     "fold_or_holdout_id": "all", "N": len(test),
                     "N_R": sum(e["phenotype"] == "R" for e in test),
                     "n_train": NA, "published_features_used": NA, "rebuilt_features_used": NA,
                     "feature_ratio": NA, "published_C": NA, "rebuilt_C": NA, "published_nonzero": NA,
                     "rebuilt_nonzero": NA, "published_auroc": fnum(pub), "rebuilt_auroc": fnum(new),
                     "delta_auroc": fnum(new - pub) if (new is not None and pub is not None) else NA,
                     "status": "pooled" if new is not None else "incomplete"})
    return rows


def gap_rows(pooled: list[dict]) -> list[dict]:
    """Random against holdout gap per drug and strategy, under each matrix."""
    by = {(r["antimicrobial"], r["split_strategy"]): r for r in pooled}
    rows = []
    for (drug, strategy), r in sorted(by.items()):
        if strategy not in HOLDOUTS:
            continue
        ref = by.get((drug, "random"))
        if not ref:
            continue
        pub = [ref["published_auroc"], r["published_auroc"]]
        new = [ref["rebuilt_auroc"], r["rebuilt_auroc"]]
        gap_pub = pub[0] - pub[1] if NA not in pub else None
        gap_new = new[0] - new[1] if NA not in new else None
        rows.append({"level": "gap", "antimicrobial": drug, "split_strategy": strategy,
                     "fold_or_holdout_id": "all", "N": r["N"], "N_R": r["N_R"], "n_train": NA,
                     "published_features_used": NA, "rebuilt_features_used": NA, "feature_ratio": NA,
                     "published_C": NA, "rebuilt_C": NA, "published_nonzero": NA, "rebuilt_nonzero": NA,
                     "published_auroc": fnum(gap_pub), "rebuilt_auroc": fnum(gap_new),
                     "delta_auroc": fnum(gap_new - gap_pub) if (gap_new is not None and gap_pub is not None) else NA,
                     "status": "gap"})
    return rows


def quantiles(values: list[float]) -> dict:
    if not values:
        return {}
    a = np.array(sorted(values), dtype=float)
    return {"n": int(a.size), "median": fnum(float(np.median(a))),
            "p05": fnum(float(np.quantile(a, 0.05))), "p95": fnum(float(np.quantile(a, 0.95))),
            "max_abs": fnum(float(np.abs(a).max()))}


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                 baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    _, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    by_id = {t["task_id"]: t for t in scope_tasks(tasks)}
    scope = list(pop.read_tsv(p["scope"]))
    for s in scope:
        for k in ("n_train", "train_R", "n_test", "published_features_used", "published_nonzero"):
            s[k] = int(s[k])
        s["published_C"] = float(s["published_C"])
    frozen = frozen_predictions(Path(benchmark_dir) / "predictions.tsv.gz")
    drops = {(r["antimicrobial"], r["holdout_strategy"]): r
             for r in pop.read_tsv(Path(benchmark_dir) / "generalisation_drop.tsv")
             if r["cohort"] == COHORT and r["comparator"] == "random" and r["level"] == "pooled"}
    fold_metrics = {(r["antimicrobial"], r["split_strategy"], r["fold_or_holdout_id"]): r
                    for r in pop.read_tsv(Path(benchmark_dir) / "fold_metrics.tsv") if r["cohort"] == COHORT}
    folds = fold_rows(scope, by_id, outdir, benchmark_dir, frozen, fold_metrics)
    pooled = pooled_rows(scope, by_id, outdir, frozen, drops)
    gaps = gap_rows(pooled)
    write_tsv(p["comparison"], COMPARISON_FIELDS, folds + pooled + gaps)
    deltas = [float(r["delta_auroc"]) for r in folds if r["delta_auroc"] != NA]
    ratios = [float(r["feature_ratio"]) for r in folds if r["feature_ratio"] != NA]
    gap_deltas = [float(r["delta_auroc"]) for r in gaps if r["delta_auroc"] != NA]
    same_C = sum(1 for r in folds if r["rebuilt_C"] != NA and float(r["rebuilt_C"]) == r["published_C"])
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(config_path), "tasks": len(folds),
               "by_status": dict(Counter(r["status"] for r in folds)),
               "fold_auroc_delta": quantiles(deltas), "gap_delta": quantiles(gap_deltas),
               "feature_ratio": quantiles(ratios),
               "same_C": same_C, "same_C_of": sum(1 for r in folds if r["rebuilt_C"] != NA),
               "pooled_rows": len(pooled), "gap_rows": len(gaps),
               "task_scope_sha256": pop.sha256(p["scope"]), "written_at": now()}
    gb.write_json(p["summary"], summary)
    return {k: summary[k] for k in ("tasks", "by_status", "fold_auroc_delta", "gap_delta",
                                   "feature_ratio", "same_C", "same_C_of")}


# ---------------------------------------------------------------- command line

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("freeze", "check", "matrix", "pilot", "run", "report"))
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--benchmark", type=Path, required=True, help="generalisation_v1 output directory")
    parser.add_argument("--representation", type=Path,
                        help="representation_sensitivity_v1 output directory (freeze, check)")
    parser.add_argument("--population", type=Path, help="PR #6 population build directory")
    parser.add_argument("--baseline", type=Path, help="PR #7 baseline build directory")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--only", help="regular expression on task IDs (run)")
    parser.add_argument("--limit", type=int, help="refit at most this many tasks (run)")
    parser.add_argument("--memory-gb", type=float,
                        help="job memory (run): start fits only while their estimated memory fits 75%% of it")
    args = parser.parse_args(argv)
    p = paths(args.outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    representation = args.representation or (Path(args.benchmark).parent / "representation_sensitivity_v1")

    if args.command == "freeze":
        config = {**design(), "upstream": upstream_block(args.benchmark, representation)}
        if args.config.exists():
            if json.loads(args.config.read_text(encoding="utf-8")) != config:
                raise ValueError(f"{args.config} already exists and differs; start a new config version")
        else:
            gb.write_json(args.config, config)
        print(json.dumps({"config": str(args.config), "config_sha256": pop.sha256(args.config),
                          "config_version": config["config_version"]}))
        return 0

    config = load_config(args.config)
    up = check_upstream(config, args.benchmark, representation)

    if args.command == "check":
        if args.population is None or args.baseline is None:
            parser.error("check needs --population and --baseline")
        _, tasks, _ = load_benchmark(config, args.benchmark, args.population, args.baseline)
        scope = scope_tasks(tasks)
        rows = scope_rows(scope, args.benchmark)
        write_tsv(p["scope"], SCOPE_FIELDS, rows)
        published = json.loads((Path(args.benchmark) / "matrix" /
                                "feature_manifest.json").read_text(encoding="utf-8"))
        sizes = sorted(r["n_train"] for r in rows)
        manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                    "config_sha256": pop.sha256(args.config), "upstream": up, "tasks": len(rows),
                    "tasks_by_strategy": dict(Counter(r["split_strategy"] for r in rows)),
                    "antimicrobials": len({r["antimicrobial"] for r in rows}),
                    "n_train_min": sizes[0], "n_train_max": sizes[-1],
                    "published_matrix": {k: published[k] for k in ("observed_features", "kept_features",
                                                                   "patterns", "nnz")},
                    "task_scope_sha256": pop.sha256(p["scope"]), "written_at": now()}
        gb.write_json(p["manifest"], manifest)
        print(json.dumps({k: manifest[k] for k in ("tasks", "tasks_by_strategy", "antimicrobials",
                                                  "n_train_min", "n_train_max", "published_matrix")}))
        return 0

    if args.command == "matrix":
        print(json.dumps(stage_matrix(config, args.config, args.outdir, args.benchmark)))
        return 0

    if args.population is None or args.baseline is None:
        parser.error(f"{args.command} needs --population and --baseline")

    if args.command == "pilot":
        print(json.dumps(stage_pilot(config, args.config, args.outdir, args.benchmark,
                                     args.population, args.baseline)))
        return 0

    if args.command == "run":
        print(json.dumps(stage_run(config, args.config, args.outdir, args.benchmark, args.population,
                                   args.baseline, args.workers, args.only, args.limit, args.memory_gb)))
        return 0

    print(json.dumps(stage_report(config, args.config, args.outdir, args.benchmark,
                                  args.population, args.baseline)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
