#!/usr/bin/env python3
"""Sensitivity of the E. coli generalisation analysis to the PRJNA1322038 label correction.

One submitting project reported R and S the wrong way round, and correction
PC0001 swaps them. The manuscript shows what happens when that project's test
endpoints are left out of the evaluation with the models unchanged. This stage
answers the other two questions, both of which need the models refitted: what the study would have concluded with the project excluded
altogether, and what it would have concluded had the error never been found.
Design: decision 0017.

Commands, run in this order:
  freeze  write the analysis config with the upstream hashes; nothing is built
  check   rebuild the published tasks, recompute the two published correlations
          from the frozen predictions, and write the manifest
  tasks   derive each arm's drug plan, cohort and splits, and validate them
  run     fit an arm's tasks against the published matrix (resumable)
  report  pooled AUROC, gaps and both correlations, per arm, against the
          published run

The published outputs are never touched. Each arm re-derives its own splits,
because its cohort or its labels differ from the published ones.
"""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import error_decomposition as ed  # noqa: E402
import generalisation_benchmark as gb  # noqa: E402
import population_structure as pop  # noqa: E402
import representation_sensitivity as rs  # noqa: E402

VERSION = "1.0.0"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "label_sensitivity_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/label_sensitivity_v1.json"
COHORT = "common"
STRATEGIES = ("random", "random_cluster", "lineage", "project", "country", "geography", "temporal")
HOLDOUTS = ("lineage", "project", "country", "geography", "temporal")
ARMS = ("excluded", "original_labels")
PROJECT = "PRJNA1322038"
CORRECTION = "PC0001"
PUBLISHED_RHO = {"unseen_mechanism_fraction": 0.656653, "lineage_shift": -0.181352}
ROUNDING = 5e-7
REQUIRED_KEYS = ("analysis_version", "config_version", "cohort_id", "description", "decision_record",
                 "scope", "arms", "novelty", "published_correlations", "features", "upstream")

write_tsv, now = gb.write_tsv, gb.now


class UpstreamError(ValueError):
    pass


class ScopeError(ValueError):
    pass


def resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


def fnum(v, digits: int = 6):
    return NA if v is None else round(float(v), digits)


# ---------------------------------------------------------------- config

def design() -> dict:
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "cohort_id": "ecoli_research_v1",
        "description": ("Refit of the common-cohort analysis with project " + PROJECT + " excluded, and "
                        "again with correction " + CORRECTION + " undone, each arm scored against its own "
                        "labels."),
        "decision_record": "docs/decisions/0017-ecoli-label-sensitivity.md",
        "scope": {"cohort": COHORT, "strategies": list(STRATEGIES),
                  "note": ("each arm re-derives the drug plan, the cohort and the splits with the published "
                           "config, seed and rules; the frozen splits are not reused")},
        "arms": [
            {"id": "excluded", "project": PROJECT,
             "operation": "every endpoint of the project is dropped before the plan and the splits are derived"},
            {"id": "original_labels", "correction": CORRECTION,
             "operation": "every endpoint takes back its phenotype_pr5 label, which undoes the correction"},
        ],
        "novelty": {"min_training_carriers": 5,
                    "note": "the error_decomposition_v1 definition, so the recomputed variable is the published one"},
        "published_correlations": dict(PUBLISHED_RHO),
        "features": {"scaled": 200, "ksize": 31, "hash_seed": 42,
                     "note": "the published matrix and the published per-task filter, both unchanged"},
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
    if tuple(a["id"] for a in config["arms"]) != ARMS:
        raise ValueError("the config's arms are not the frozen ones")
    if config["published_correlations"] != PUBLISHED_RHO:
        raise ValueError("the config does not pin the published correlations")
    if config["features"]["scaled"] != 200:
        raise ValueError("this analysis runs at the published density only")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "label_sensitivity_manifest.json",
            "published": o / "published_variables.tsv", "plan": o / "plan_comparison.tsv",
            "gaps": o / "gap_comparison.tsv", "correlations": o / "correlations.tsv",
            "summary": o / "summary.json", "arms": o / "arms"}


def arm_paths(outdir: Path, arm: str) -> dict:
    a = paths(outdir)["arms"] / arm
    return {"root": a, "scope": a / "task_scope.tsv", "plan": a / "drug_plan.tsv",
            "folds": a / "fold_variables.tsv", "fits": a / "fits", "run_record": a / "run_record.json"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = {
    "generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
    "genome_manifest": "benchmark/cohorts/ecoli_research_v1/genome_manifest.tsv",
    "error_decomposition_config": "benchmark/cohorts/ecoli_research_v1/error_decomposition_v1.json",
    "phenotype_corrections": "benchmark/cohorts/ecoli_research_v1/phenotype_corrections_v1.tsv",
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


def packing_rate(config: dict, representation_dir: Path) -> float:
    """Peak bytes per training isolate for the published matrix, from the stage 07 fit pilot, plus 10%."""
    record = json.loads((Path(representation_dir) / "pilot" /
                         "fit_pilot_scaled_200.json").read_text(encoding="utf-8"))
    return 1.1 * max(f["peak_rss_bytes"] / f["n_train"] for f in record["fits"])


# ---------------------------------------------------------------- the published run and the arms

def load_published(config: dict, benchmark_dir: Path, population: Path, baseline: Path):
    """The frozen tasks, rebuilt; stops unless every split hash matches the frozen manifest."""
    gpath = resolve(config["upstream"]["generalisation_config"])
    inputs = gb.load_inputs(gpath, population, baseline, Path(benchmark_dir) / "genome_verification.tsv")
    manifest = json.loads((Path(benchmark_dir) / "benchmark_manifest.json").read_text(encoding="utf-8"))
    tasks, _ = gb.build_tasks(inputs["endpoints"], inputs["plan"], inputs["config"])
    gb.check_frozen(tasks, manifest, gpath)
    return inputs, tasks, manifest


def load_all_endpoints(config: dict, benchmark_dir: Path, population: Path, baseline: Path) -> dict:
    """Every binary endpoint, of every drug, so an arm can recompute the tiers itself."""
    gpath = resolve(config["upstream"]["generalisation_config"])
    return gb.load_inputs(gpath, population, baseline, Path(benchmark_dir) / "genome_verification.tsv",
                          study_only=False)


def arm_endpoints(rows: list[dict], arm: str, config: dict) -> list[dict]:
    if arm == "excluded":
        return [dict(e) for e in rows if e["project"] != PROJECT]
    out = []
    for e in rows:
        f = dict(e)
        if f["phenotype_pr5"] not in ("R", "S"):
            raise ScopeError(f"{f['isolate_id']} {f['antimicrobial']}: uncorrected label {f['phenotype_pr5']}")
        f["phenotype"] = f["phenotype_pr5"]
        f["phenotype_endpoint"] = f["phenotype_pr5"]
        out.append(f)
    return out


def arm_build(inputs: dict, arm: str, config: dict):
    """One arm's endpoints, drug plan and validated tasks, derived with the published rules."""
    rows = arm_endpoints(inputs["endpoints"], arm, config)
    plan = gb.drug_plan(rows, inputs["population_config"])
    study = {d for d, p in plan.items() if p["tier"] in ("primary", "secondary")}
    rows = [e for e in rows if e["antimicrobial"] in study]
    for e in rows:
        e["tier"] = plan[e["antimicrobial"]]["tier"]
    tasks, skipped = gb.build_tasks(rows, plan, inputs["config"])
    for t in tasks:
        gb.validate_task(t, inputs["config"])
    gb.validate_cv(tasks, rows)
    return rows, plan, scope_tasks(tasks), skipped


def scope_tasks(tasks: list[dict]) -> list[dict]:
    return sorted([t for t in tasks if t["cohort"] == COHORT and t["strategy"] in STRATEGIES],
                  key=lambda t: t["task_id"])


SCOPE_FIELDS = ("task_id", "antimicrobial", "tier", "split_strategy", "fold_or_holdout_id", "n_train",
                "train_R", "n_test", "test_R", "split_sha256", "in_published_run")


def scope_rows(tasks: list[dict], plan: dict, published_ids: set) -> list[dict]:
    rows = []
    for t in tasks:
        rows.append({"task_id": t["task_id"], "antimicrobial": t["antimicrobial"],
                     "tier": plan[t["antimicrobial"]]["tier"], "split_strategy": t["strategy"],
                     "fold_or_holdout_id": t["fold"], "n_train": len(t["train"]),
                     "train_R": sum(e["phenotype"] == "R" for e in t["train"]), "n_test": len(t["test"]),
                     "test_R": sum(e["phenotype"] == "R" for e in t["test"]),
                     "split_sha256": gb.task_digest(t),
                     "in_published_run": "true" if t["task_id"] in published_ids else "false"})
    return rows


# ---------------------------------------------------------------- the two explanatory variables

def determinants(baseline: Path, keys: set) -> tuple[dict, dict]:
    dets, status = {}, {}
    for r in pop.read_tsv(Path(baseline) / "genotype_phenotype_endpoints.tsv"):
        k = (r["isolate_id"], r["antimicrobial"])
        if k in keys:
            dets[k] = ed.split_determinants(r["determinant_ids"], r["determinant_types"])
            status[k] = ed.endpoint_status(r)
    return dets, status


FOLD_FIELDS = ("task_id", "antimicrobial", "split_strategy", "fold_or_holdout_id", "n_train", "n_test",
               "test_R", "test_R_determinant_positive", "test_R_mechanism_unseen", "lineage_tvd")


def fold_variables(tasks: list[dict], dets: dict, status: dict, minimum: int) -> list[dict]:
    """Per holdout fold: resistant determinant-positive test endpoints, how many of their mechanisms were
    unseen in that fold's training set, and the train against test lineage distance."""
    rows = []
    for t in tasks:
        if t["strategy"] not in HOLDOUTS:
            continue
        single, _ = ed.training_exposure(t["train"], dets)
        positive = unseen = 0
        for e in t["test"]:
            if e["phenotype"] != "R":
                continue
            k = (e["isolate_id"], e["antimicrobial"])
            if status.get(k, NA) != "positive":
                continue
            positive += 1
            g, m = dets.get(k, ([], []))
            if ed.mechanism_novelty("positive", g, m, single, minimum) == "unseen":
                unseen += 1
        rows.append({"task_id": t["task_id"], "antimicrobial": t["antimicrobial"],
                     "split_strategy": t["strategy"], "fold_or_holdout_id": t["fold"],
                     "n_train": len(t["train"]), "n_test": len(t["test"]),
                     "test_R": sum(e["phenotype"] == "R" for e in t["test"]),
                     "test_R_determinant_positive": positive, "test_R_mechanism_unseen": unseen,
                     # kept unrounded: the published aggregate averages the folds before rounding
                     "lineage_tvd": ed.tvd(Counter(e["lineage_id"] for e in t["train"]),
                                           Counter(e["lineage_id"] for e in t["test"]))})
    return rows


def fold_table(rows: list[dict]) -> list[dict]:
    return [{**r, "lineage_tvd": fnum(r["lineage_tvd"])} for r in rows]


def aggregate_variables(fold_rows: list[dict]) -> dict:
    """Per drug and strategy, as error_decomposition_v1 aggregates them: the unseen share pooled over the
    folds, and the lineage distance averaged over the folds weighted by test size."""
    out = {}
    groups = defaultdict(list)
    for r in fold_rows:
        groups[(r["antimicrobial"], r["split_strategy"])].append(r)
    for key, rows in groups.items():
        pos = sum(r["test_R_determinant_positive"] for r in rows)
        uns = sum(r["test_R_mechanism_unseen"] for r in rows)
        w = [(float(r["lineage_tvd"]), r["n_test"]) for r in rows if r["lineage_tvd"] is not None]
        out[key] = {"tasks": len(rows), "test_N": sum(r["n_test"] for r in rows),
                    "test_R_determinant_positive": pos, "test_R_mechanism_unseen": uns,
                    "unseen_mechanism_fraction": (uns / pos) if pos else None,
                    "lineage_shift": (sum(v * n for v, n in w) / sum(n for _, n in w)) if w else None}
    return out


# ---------------------------------------------------------------- pooled AUROC and gaps

def read_fit_predictions(taskdir: Path, task_id: str) -> dict:
    path = Path(taskdir) / f"{task_id}.tsv"
    if not path.exists():
        return {}
    return {r["isolate_id"]: float(r["predicted_probability"]) for r in pop.read_tsv(path)}


def frozen_predictions(path: Path) -> dict:
    """Frozen probabilities of the common cohort, by (drug, strategy, fold)."""
    out = {}
    for key, rows in ed.load_predictions(path).items():
        cohort, drug, strategy, fold = key
        if cohort == COHORT:
            out[(drug, strategy, fold)] = {i: float(r["predicted_probability"]) for i, r in rows.items()}
    return out


def auroc_on(rows: list[dict], probs: dict) -> float | None:
    import numpy as np
    if not rows or not all(e["isolate_id"] in probs for e in rows):
        return None
    y = np.array([r["phenotype"] == "R" for r in rows], dtype=bool)
    if y.all() or not y.any():
        return None
    return gb.auroc(y, np.array([probs[r["isolate_id"]] for r in rows], dtype=float))


def gap_table(tasks: list[dict], probs_of) -> dict:
    """Per drug and strategy: the holdout AUROC, the random comparator on the same test isolates, and the gap.

    `probs_of(drug, strategy, fold)` returns that fold's probabilities. The comparator is assembled as the
    published run assembles it: each test isolate's probability comes from the random fold that held it out.
    """
    by_strategy = defaultdict(list)
    for t in tasks:
        by_strategy[(t["antimicrobial"], t["strategy"])].append(t)
    random_probs = defaultdict(dict)
    for (drug, strategy), members in by_strategy.items():
        if strategy != "random":
            continue
        for t in members:
            random_probs[drug].update(probs_of(drug, "random", t["fold"]))
    out = {}
    for (drug, strategy), members in sorted(by_strategy.items()):
        if strategy not in HOLDOUTS:
            continue
        test, hold = [], {}
        for t in members:
            test.extend(t["test"])
            hold.update(probs_of(drug, strategy, t["fold"]))
        holdout = auroc_on(test, hold) if hold else None
        comparator = auroc_on(test, random_probs[drug]) if random_probs[drug] else None
        out[(drug, strategy)] = {
            "folds": len(members), "N": len(test), "N_R": sum(e["phenotype"] == "R" for e in test),
            "AUROC_holdout": holdout, "AUROC_comparator": comparator,
            "delta_AUROC": (comparator - holdout) if (holdout is not None and comparator is not None) else None}
    return out


def check_published(label: str, name: str, got: float | None, want) -> None:
    if want in (None, NA, "") or got is None:
        return
    if abs(float(want) - got) > ROUNDING:
        raise UpstreamError(f"{label}: recomputed {name} {got} differs from the published {want}")


def spearman(pairs: list[tuple]) -> dict:
    xs = [x for x, y in pairs if x is not None and y is not None]
    ys = [y for x, y in pairs if x is not None and y is not None]
    return ed._spearman(xs, ys)


# ---------------------------------------------------------------- stages

PUBLISHED_FIELDS = ("antimicrobial", "holdout_strategy", "folds", "N", "N_R", "AUROC_comparator",
                    "AUROC_holdout", "delta_AUROC", "unseen_mechanism_fraction", "lineage_shift",
                    "published_delta_AUROC", "published_unseen_mechanism_fraction", "published_lineage_shift")


def published_variables(config: dict, benchmark_dir: Path, decomposition_dir: Path, population: Path,
                        baseline: Path):
    """The published gaps and the two variables, recomputed from the frozen tasks and predictions."""
    inputs, tasks, manifest = load_published(config, benchmark_dir, population, baseline)
    scope = scope_tasks(tasks)
    frozen = frozen_predictions(Path(benchmark_dir) / "predictions.tsv.gz")
    gaps = gap_table(scope, lambda d, s, f: frozen.get((d, s, f), {}))
    keys = {(e["isolate_id"], e["antimicrobial"]) for e in inputs["endpoints"]}
    dets, status = determinants(baseline, keys)
    folds = fold_variables(scope, dets, status, config["novelty"]["min_training_carriers"])
    variables = aggregate_variables(folds)
    drops = {(r["antimicrobial"], r["holdout_strategy"]): r
             for r in pop.read_tsv(Path(benchmark_dir) / "generalisation_drop.tsv")
             if r["cohort"] == COHORT and r["comparator"] == "random" and r["level"] == "pooled"}
    explain = {(r["antimicrobial"], r["holdout_strategy"]): r
               for r in pop.read_tsv(Path(decomposition_dir) / "explain_generalisation_drop.tsv")}
    rows = []
    for key in sorted(gaps):
        g, v, d, x = gaps[key], variables.get(key, {}), drops.get(key, {}), explain.get(key, {})
        label = f"{key[0]} {key[1]}"
        check_published(label, "pooled holdout AUROC", g["AUROC_holdout"], d.get("AUROC_holdout"))
        check_published(label, "pooled comparator AUROC", g["AUROC_comparator"], d.get("AUROC_comparator"))
        check_published(label, "gap", g["delta_AUROC"], d.get("delta_AUROC"))
        check_published(label, "unseen mechanism fraction", v.get("unseen_mechanism_fraction"),
                        x.get("unseen_mechanism_fraction"))
        check_published(label, "lineage shift", v.get("lineage_shift"), x.get("lineage_shift"))
        rows.append({"antimicrobial": key[0], "holdout_strategy": key[1], "folds": g["folds"], "N": g["N"],
                     "N_R": g["N_R"], "AUROC_comparator": fnum(g["AUROC_comparator"]),
                     "AUROC_holdout": fnum(g["AUROC_holdout"]), "delta_AUROC": fnum(g["delta_AUROC"]),
                     "unseen_mechanism_fraction": fnum(v.get("unseen_mechanism_fraction")),
                     "lineage_shift": fnum(v.get("lineage_shift")),
                     "published_delta_AUROC": d.get("delta_AUROC", NA),
                     "published_unseen_mechanism_fraction": x.get("unseen_mechanism_fraction", NA),
                     "published_lineage_shift": x.get("lineage_shift", NA)})
    rho = {name: spearman([(r[name], r["delta_AUROC"]) for r in
                           [{k: (None if v == NA else v) for k, v in row.items()} for row in rows]])
           for name in ("unseen_mechanism_fraction", "lineage_shift")}
    for name, want in config["published_correlations"].items():
        got = rho[name]["rho"]
        if got is None or abs(got - want) > ROUNDING:
            raise UpstreamError(f"recomputed {name} correlation {got} differs from the published {want}")
    return inputs, scope, manifest, rows, rho


def stage_check(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, decomposition_dir: Path,
                population: Path, baseline: Path, upstream: dict) -> dict:
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    inputs, scope, _, rows, rho = published_variables(config, benchmark_dir, decomposition_dir, population,
                                                      baseline)
    write_tsv(p["published"], PUBLISHED_FIELDS, rows)
    manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                "config_sha256": pop.sha256(config_path), "upstream": upstream,
                "published_tasks": len(scope),
                "published_tasks_by_strategy": dict(Counter(t["strategy"] for t in scope)),
                "published_pairs": len(rows),
                "recomputed_correlations": {k: fnum(v["rho"]) for k, v in rho.items()},
                "published_variables_sha256": pop.sha256(p["published"]), "written_at": now()}
    gb.write_json(p["manifest"], manifest)
    return {k: manifest[k] for k in ("published_tasks", "published_tasks_by_strategy", "published_pairs",
                                     "recomputed_correlations")}


PLAN_FIELDS = ("antimicrobial", "published_tier", "arm_tier", "published_endpoints", "arm_endpoints",
               "published_R", "arm_R", "published_tasks", "arm_tasks", "change")


def stage_tasks(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    pub_inputs, pub_tasks, _ = load_published(config, benchmark_dir, population, baseline)
    pub_scope = scope_tasks(pub_tasks)
    pub_ids = {t["task_id"] for t in pub_scope}
    pub_counts = Counter(t["antimicrobial"] for t in pub_scope)
    pub_rows = Counter(e["antimicrobial"] for e in pub_inputs["endpoints"])
    pub_r = Counter(e["antimicrobial"] for e in pub_inputs["endpoints"] if e["phenotype"] == "R")
    allrows = load_all_endpoints(config, benchmark_dir, population, baseline)
    out = {}
    plan_rows = []
    for arm in ARMS:
        a = arm_paths(outdir, arm)
        a["root"].mkdir(parents=True, exist_ok=True)
        rows, plan, tasks, skipped = arm_build(allrows, arm, config)
        write_tsv(a["scope"], SCOPE_FIELDS, scope_rows(tasks, plan, pub_ids))
        counts = Counter(t["antimicrobial"] for t in tasks)
        arm_rows = Counter(e["antimicrobial"] for e in rows)
        arm_r = Counter(e["antimicrobial"] for e in rows if e["phenotype"] == "R")
        for drug in sorted(set(pub_rows) | set(arm_rows)):
            pt = pub_inputs["plan"].get(drug, {}).get("tier", "excluded")
            at = plan.get(drug, {}).get("tier", "excluded")
            change = "same" if pt == at else f"{pt} to {at}"
            plan_rows.append({"antimicrobial": drug, "published_tier": pt, "arm_tier": at,
                              "published_endpoints": pub_rows[drug], "arm_endpoints": arm_rows[drug],
                              "published_R": pub_r[drug], "arm_R": arm_r[drug],
                              "published_tasks": pub_counts[drug], "arm_tasks": counts[drug],
                              "change": change, "arm": arm})
        out[arm] = {"endpoints": len(rows), "isolates": len({e["isolate_id"] for e in rows}),
                    "tasks": len(tasks), "tasks_by_strategy": dict(Counter(t["strategy"] for t in tasks)),
                    "antimicrobials": len(counts), "not_feasible": len(skipped),
                    "shared_with_published": sum(1 for t in tasks if t["task_id"] in pub_ids),
                    "tier_changes": sorted({r["antimicrobial"] for r in plan_rows
                                            if r["arm"] == arm and r["change"] != "same"})}
    write_tsv(p["plan"], PLAN_FIELDS + ("arm",), plan_rows)
    return out


def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
              baseline: Path, representation_dir: Path, arm: str, workers: int, only: str | None,
              memory_gb: float | None) -> dict:
    p, a = paths(outdir), arm_paths(outdir, arm)
    read_manifest(p, config_path)
    if arm not in ARMS:
        raise ScopeError(f"unknown arm {arm}")
    allrows = load_all_endpoints(config, benchmark_dir, population, baseline)
    _, plan, tasks, _ = arm_build(allrows, arm, config)
    frozen = {r["task_id"]: r["split_sha256"] for r in pop.read_tsv(a["scope"])}
    if {t["task_id"]: gb.task_digest(t) for t in tasks} != frozen:
        raise ScopeError(f"{arm}: rebuilt splits differ from the scope written by the tasks stage")
    matrix = Path(benchmark_dir) / "matrix"
    if memory_gb:
        counts = rs.run_tasks_packed(tasks, matrix, a["fits"], allrows["config"], workers,
                                     0.75 * memory_gb * 2 ** 30, packing_rate(config, representation_dir),
                                     only)
    else:
        counts = gb.run_tasks(tasks, matrix, a["fits"], allrows["config"], workers, only)
        counts = Counter(counts) if not isinstance(counts, Counter) else counts
    peak, per_fit = 0, {}
    for t in tasks:
        f = a["fits"] / "tasks" / f"{t['task_id']}.json"
        if not f.exists():
            continue
        st = json.loads(f.read_text(encoding="utf-8"))
        peak = max(peak, int(st.get("max_rss_bytes") or 0))
        per_fit[t["task_id"]] = {k: st.get(k) for k in ("status", "n_train", "features_used", "C",
                                                        "nonzero_coefficients", "max_rss_bytes", "seconds",
                                                        "reason")}
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION, "arm": arm,
              "config_sha256": pop.sha256(config_path), "task_scope_sha256": pop.sha256(a["scope"]),
              "counts": dict(counts), "completed": counts["success"],
              "failed": counts["failed"] + counts["resource_failed"],
              # None rather than zero when the serial runner was used, which records no memory
              "peak_rss_bytes": peak or None,
              "per_fit": per_fit, "finished_at": now()}
    gb.write_json(a["run_record"], record)
    return {k: record[k] for k in ("arm", "counts", "completed", "failed", "peak_rss_bytes")}


GAP_FIELDS = ("arm", "antimicrobial", "holdout_strategy", "in_published_run", "folds", "N", "N_R",
              "published_AUROC_comparator", "arm_AUROC_comparator", "published_AUROC_holdout",
              "arm_AUROC_holdout", "published_delta_AUROC", "arm_delta_AUROC", "delta_of_delta",
              "published_unseen_mechanism_fraction", "arm_unseen_mechanism_fraction",
              "published_lineage_shift", "arm_lineage_shift")

CORR_FIELDS = ("arm", "variable", "published_rho", "published_n", "arm_rho", "arm_n", "shared_rho",
               "shared_n")


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, decomposition_dir: Path,
                 population: Path, baseline: Path) -> dict:
    import numpy as np
    p = paths(outdir)
    read_manifest(p, config_path)
    pub = {(r["antimicrobial"], r["holdout_strategy"]): r for r in pop.read_tsv(p["published"])}
    allrows = load_all_endpoints(config, benchmark_dir, population, baseline)
    minimum = config["novelty"]["min_training_carriers"]
    gap_rows, corr_rows, summary_arms = [], [], {}
    for arm in ARMS:
        a = arm_paths(outdir, arm)
        _, plan, tasks, _ = arm_build(allrows, arm, config)
        taskdir = a["fits"] / "tasks"
        for t in tasks:
            f = taskdir / f"{t['task_id']}.json"
            if f.exists():
                st = json.loads(f.read_text(encoding="utf-8"))
                if st.get("status") == "success" and st.get("split_sha256") != gb.task_digest(t):
                    raise ScopeError(f"{arm} {t['task_id']} was fitted on a different split")
        gaps = gap_table(tasks, lambda d, s, fo, td=taskdir: read_fit_predictions(
            td, gb.task_id(COHORT, d, s, fo)))
        keys = {(e["isolate_id"], e["antimicrobial"]) for e in
                [e for t in tasks for e in t["train"] + t["test"]]}
        dets, status = determinants(baseline, keys)
        folds = fold_variables(tasks, dets, status, minimum)
        write_tsv(a["folds"], FOLD_FIELDS, fold_table(folds))
        variables = aggregate_variables(folds)
        for key in sorted(gaps):
            g, v, q = gaps[key], variables.get(key, {}), pub.get(key, {})
            pd = None if q.get("delta_AUROC", NA) == NA else float(q["delta_AUROC"])
            gap_rows.append({
                "arm": arm, "antimicrobial": key[0], "holdout_strategy": key[1],
                "in_published_run": "true" if key in pub else "false", "folds": g["folds"], "N": g["N"],
                "N_R": g["N_R"], "published_AUROC_comparator": q.get("AUROC_comparator", NA),
                "arm_AUROC_comparator": fnum(g["AUROC_comparator"]),
                "published_AUROC_holdout": q.get("AUROC_holdout", NA),
                "arm_AUROC_holdout": fnum(g["AUROC_holdout"]),
                "published_delta_AUROC": q.get("delta_AUROC", NA), "arm_delta_AUROC": fnum(g["delta_AUROC"]),
                "delta_of_delta": fnum(g["delta_AUROC"] - pd) if (g["delta_AUROC"] is not None
                                                                  and pd is not None) else NA,
                "published_unseen_mechanism_fraction": q.get("unseen_mechanism_fraction", NA),
                "arm_unseen_mechanism_fraction": fnum(v.get("unseen_mechanism_fraction")),
                "published_lineage_shift": q.get("lineage_shift", NA),
                "arm_lineage_shift": fnum(v.get("lineage_shift"))})
        mine = [r for r in gap_rows if r["arm"] == arm]
        num = lambda r, k: None if r[k] == NA else float(r[k])  # noqa: E731
        for name in ("unseen_mechanism_fraction", "lineage_shift"):
            pub_pairs = [(num(r, "published_" + name), num(r, "published_delta_AUROC")) for r in mine]
            arm_pairs = [(num(r, "arm_" + name), num(r, "arm_delta_AUROC")) for r in mine]
            shared = [(num(r, "arm_" + name), num(r, "arm_delta_AUROC")) for r in mine
                      if r["in_published_run"] == "true"]
            pr, ar, sr = spearman(pub_pairs), spearman(arm_pairs), spearman(shared)
            corr_rows.append({"arm": arm, "variable": name, "published_rho": fnum(pr["rho"]),
                              "published_n": pr["n"], "arm_rho": fnum(ar["rho"]), "arm_n": ar["n"],
                              "shared_rho": fnum(sr["rho"]), "shared_n": sr["n"]})
        shifts = [float(r["delta_of_delta"]) for r in mine if r["delta_of_delta"] != NA]
        summary_arms[arm] = {
            "pairs": len(mine), "pairs_in_published_run": sum(r["in_published_run"] == "true" for r in mine),
            "gap_shift": ({"n": len(shifts), "median": fnum(float(np.median(shifts))),
                           "p05": fnum(float(np.quantile(shifts, 0.05))),
                           "p95": fnum(float(np.quantile(shifts, 0.95))),
                           "max_abs": fnum(float(np.abs(shifts).max()))} if shifts else {}),
            "correlations": {r["variable"]: {"arm_rho": r["arm_rho"], "arm_n": r["arm_n"]}
                             for r in corr_rows if r["arm"] == arm}}
    write_tsv(p["gaps"], GAP_FIELDS, gap_rows)
    write_tsv(p["correlations"], CORR_FIELDS, corr_rows)
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(config_path), "arms": summary_arms,
               "published_correlations": config["published_correlations"], "written_at": now()}
    gb.write_json(p["summary"], summary)
    return summary_arms


# ---------------------------------------------------------------- command line

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("freeze", "check", "tasks", "run", "report"))
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--benchmark", type=Path, required=True, help="generalisation_v1 output directory")
    parser.add_argument("--decomposition", type=Path, help="error_decomposition_v1 output directory")
    parser.add_argument("--representation", type=Path, help="representation_sensitivity_v1 output directory")
    parser.add_argument("--population", type=Path, required=True, help="PR #6 population build directory")
    parser.add_argument("--baseline", type=Path, required=True, help="PR #7 baseline build directory")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--arm", choices=ARMS, help="which arm to fit (run)")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--memory-gb", type=float, help="turn on memory packing with this job memory")
    parser.add_argument("--only", help="substring of the task ids to fit")
    args = parser.parse_args(argv)

    if args.command == "freeze":
        for name in ("decomposition", "representation"):
            if getattr(args, name) is None:
                parser.error(f"freeze needs --{name}")
        config = {**design(), "upstream": upstream_block(args.benchmark, args.decomposition,
                                                         args.representation, args.baseline)}
        gb.write_json(args.config, config)
        print(json.dumps({"config": str(args.config), "sha256": pop.sha256(args.config)}))
        return 0

    config = load_config(args.config)

    if args.command == "check":
        for name in ("decomposition", "representation"):
            if getattr(args, name) is None:
                parser.error(f"check needs --{name}")
        up = check_upstream(config, args.benchmark, args.decomposition, args.representation, args.baseline)
        print(json.dumps(stage_check(config, args.config, args.outdir, args.benchmark, args.decomposition,
                                     args.population, args.baseline, up)))
        return 0

    if args.command == "tasks":
        print(json.dumps(stage_tasks(config, args.config, args.outdir, args.benchmark, args.population,
                                     args.baseline)))
        return 0

    if args.command == "run":
        if args.arm is None:
            parser.error("run needs --arm")
        if args.memory_gb and args.representation is None:
            parser.error("packing needs --representation for the stage 07 fit pilot")
        print(json.dumps(stage_run(config, args.config, args.outdir, args.benchmark, args.population,
                                   args.baseline, args.representation, args.arm, args.workers, args.only,
                                   args.memory_gb)))
        return 0

    if args.decomposition is None:
        parser.error("report needs --decomposition")
    print(json.dumps(stage_report(config, args.config, args.outdir, args.benchmark, args.decomposition,
                                  args.population, args.baseline)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
