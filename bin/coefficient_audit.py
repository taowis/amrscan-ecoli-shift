#!/usr/bin/env python3
"""What the fitted L1 models of the E. coli benchmark put their weight on.

The task records keep C, the retained column count, the vocabulary hash and the
number of non-zero coefficients, but not the weights, so this stage repeats the
fits and checks each refit against its record before looking at anything. Two
attributions are then made for every non-zero column: whether a k-mer sampled
from inside a called determinant falls in it, and whether its presence pattern
tracks carriage of a drug-relevant determinant or membership of a sequence type
across the fit's training isolates. Design: decision 0015.

Commands, run in this order:
  freeze  write the analysis config with the upstream hashes read from the
          frozen stages; nothing is fitted
  check   verify the frozen inputs, list the audited fits, and write the
          manifest; no model is fitted
  run     refit each audited task, verify it against its frozen record, and
          store its non-zero weights with both attributions (resumable)
  report  weight shares per fit and per drug, and the largest weights per drug

Nothing here changes a generalisation_v1 or error_decomposition_v1 output, and
no model is refitted on a selected subset of features.
"""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import error_decomposition as ed  # noqa: E402
import generalisation_benchmark as gb  # noqa: E402
import population_structure as pop  # noqa: E402

VERSION = "1.0.1"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "coefficient_audit_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/coefficient_audit_v1.json"
COHORT = "common"
# decision 0015, decision 1
AUDITED_STRATEGIES = ("random", "country")
FLUOROQUINOLONES = ("ciprofloxacin", "levofloxacin", "nalidixic acid")
PHI_CUT = 0.5
MIN_ST_ISOLATES = 20
TOP_FEATURES = 20

write_tsv, now = gb.write_tsv, gb.now

FIT_FIELDS = ("task_id", "cohort", "antimicrobial", "split_strategy", "fold_or_holdout_id",
              "n_train", "train_R", "features_used", "nonzero", "abs_weight",
              "positional_any", "positional_drug",
              "share_determinant_tracking", "share_lineage_tracking", "share_both", "share_neither",
              "share_determinant_tracking_positive", "share_lineage_tracking_positive",
              "share_both_positive", "share_neither_positive",
              "positive_abs_weight", "negative_abs_weight", "status")
DRUG_FIELDS = ("antimicrobial", "split_strategy", "drug_class", "folds", "mean_nonzero",
               "mean_share_determinant_tracking_positive", "mean_share_lineage_tracking_positive",
               "mean_share_both_positive", "mean_share_neither_positive",
               "mean_positional_drug_share")
TOP_FIELDS = ("antimicrobial", "split_strategy", "fold_or_holdout_id", "rank", "column",
              "coefficient", "positional_determinants", "phi_determinant", "phi_determinant_name",
              "phi_lineage", "phi_lineage_st", "feature_class")


class UpstreamError(ValueError):
    pass


class ScopeError(ValueError):
    pass


class RefitMismatch(ValueError):
    pass


# ---------------------------------------------------------------- paths
def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "coefficient_audit_manifest.json", "scope": o / "audited_fits.tsv",
            "fits": o / "fits", "run_record": o / "run_record.json",
            "per_fit": o / "weight_shares_by_fit.tsv", "per_drug": o / "weight_shares_by_drug.tsv",
            "top": o / "largest_weights.tsv", "summary": o / "summary.json"}


def resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


# ---------------------------------------------------------------- upstream
UPSTREAM_FILES = {"generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
                  "mechanism_catalogue": "benchmark/mappings/ecoli_amr_mechanisms_v1.tsv"}


def upstream_block(benchmark_dir: Path, decomposition_dir: Path, baseline: Path) -> dict:
    b, d = Path(benchmark_dir), Path(decomposition_dir)
    files = {name: resolve(path) for name, path in UPSTREAM_FILES.items()}
    files["benchmark_manifest"] = b / "benchmark_manifest.json"
    files["fold_metrics"] = b / "fold_metrics.tsv"
    files["feature_manifest"] = b / "matrix" / "feature_manifest.json"
    files["determinant_capture"] = d / "determinant_capture.tsv.gz"
    files["endpoints"] = Path(baseline) / "genotype_phenotype_endpoints.tsv"
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {missing}")
    out = {}
    for name, path in sorted(files.items()):
        if name in UPSTREAM_FILES:
            out[name] = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        out[f"{name}_sha256"] = pop.sha256(path)
    return out


def check_upstream(config: dict, benchmark_dir: Path, decomposition_dir: Path, baseline: Path) -> dict:
    fresh = upstream_block(benchmark_dir, decomposition_dir, baseline)
    frozen = config["upstream"]
    moved = sorted(k for k in frozen if k.endswith("_sha256") and frozen[k] != fresh.get(k))
    if moved:
        raise UpstreamError(f"frozen input changed since the config was written: {moved}")
    return fresh


# ---------------------------------------------------------------- design
def design(config_version: str) -> dict:
    return {"analysis_version": ANALYSIS_VERSION, "config_version": config_version,
            "description": "Share of the fitted L1 weight on columns that track resistance "
                           "determinants against columns that track lineage.",
            "decision_record": "docs/decisions/0015-ecoli-coefficient-audit.md",
            "cohort": COHORT, "audited_strategies": list(AUDITED_STRATEGIES),
            "fluoroquinolones": list(FLUOROQUINOLONES),
            "attribution": {"phi_cut": PHI_CUT, "minimum_st_isolates": MIN_ST_ISOLATES,
                            "phi_scope": "the fit's training isolates only",
                            "positional_source": "determinant_capture.tsv.gz columns field"},
            "top_features_per_fit": TOP_FEATURES,
            "refit_must_match": ["C", "features_used", "vocabulary_sha256", "nonzero_coefficients"]}


# ---------------------------------------------------------------- inputs
def load_benchmark(config: dict, benchmark_dir: Path, population: Path, baseline: Path):
    gpath = resolve(config["upstream"]["generalisation_config"])
    inputs = gb.load_inputs(gpath, population, baseline, Path(benchmark_dir) / "genome_verification.tsv")
    manifest = json.loads((Path(benchmark_dir) / "benchmark_manifest.json").read_text(encoding="utf-8"))
    tasks, _ = gb.build_tasks(inputs["endpoints"], inputs["plan"], inputs["config"])
    gb.check_frozen(tasks, manifest, gpath)
    return inputs, tasks, manifest


def audited_tasks(config: dict, tasks: list[dict]) -> list[dict]:
    keep = [t for t in tasks
            if t["cohort"] == config["cohort"] and t["strategy"] in config["audited_strategies"]]
    return sorted(keep, key=lambda t: t["task_id"])


def positional_columns(decomposition_dir: Path, catalogue_path: Path) -> tuple[dict, dict]:
    """column -> determinants whose sampled k-mers fall in it, and determinant -> antimicrobials."""
    by_column = defaultdict(set)
    path = Path(decomposition_dir) / "determinant_capture.tsv.gz"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        ci, di = header.index("columns"), header.index("determinant")
        for line in handle:
            row = line.rstrip("\n").split("\t")
            if row[ci] in ("", NA):
                continue
            for col in row[ci].split(";"):
                by_column[int(col)].add(row[di])
    drugs_of = defaultdict(set)
    for row in ed.read_tsv(Path(catalogue_path)):
        drugs_of[row["determinant"]].add(row["antimicrobial"])
    return dict(by_column), dict(drugs_of)


def carriage_and_lineage(baseline: Path) -> tuple[dict, dict]:
    """isolate and antimicrobial -> called determinants, and isolate -> sequence type."""
    carriage, st = defaultdict(set), {}
    for row in ed.read_tsv(Path(baseline) / "genotype_phenotype_endpoints.tsv"):
        iso = row["isolate_id"]
        if row.get("mlst_st") not in (None, "", NA):
            st[iso] = row["mlst_st"]
        ids = row.get("determinant_ids")
        if ids in (None, "", NA):
            continue
        carriage[(iso, row["antimicrobial"])].update(ids.split(";"))
    return dict(carriage), st


# ---------------------------------------------------------------- statistics
def phi(a: np.ndarray, b: np.ndarray) -> float:
    """Phi coefficient of two 0/1 vectors; 0 when either has no variation."""
    n = a.shape[0]
    sa, sb = int(a.sum()), int(b.sum())
    if sa in (0, n) or sb in (0, n):
        return 0.0
    # int64 on both sides: a dot product of two int8 vectors accumulates in
    # int8 and wraps once the pair co-occurs in more than 127 isolates.
    both = float(np.dot(a.astype(np.int64), b.astype(np.int64)))
    num = both * n - sa * sb
    den = np.sqrt(float(sa) * (n - sa) * float(sb) * (n - sb))
    return float(num / den) if den > 0 else 0.0


def best_phi(column_vector: np.ndarray, indicators: dict) -> tuple[float, str]:
    best, name = 0.0, NA
    for key, vec in indicators.items():
        value = abs(phi(column_vector, vec))
        if value > best:
            best, name = value, key
    return best, name


def classify(phi_det: float, phi_st: float, cut: float) -> str:
    det, lin = phi_det >= cut, phi_st >= cut
    if det and lin:
        return "both"
    if det:
        return "determinant_tracking"
    if lin:
        return "lineage_tracking"
    return "neither"


# ---------------------------------------------------------------- one fit
def audit_fit(task: dict, X, row_of: dict, config: dict, gconfig: dict, frozen: dict,
              by_column: dict, drugs_of: dict, carriage: dict, st_of: dict) -> dict:
    model, features = gconfig["model"], gconfig["features"]
    tr_rows = np.array([row_of[e["isolate_id"]] for e in task["train"]], dtype=np.int64)
    y = np.array([e["phenotype"] == "R" for e in task["train"]], dtype=np.int8)
    C, _ = gb.select_C(X[tr_rows], y, [e["split_unit"] for e in task["train"]], model, features,
                       gconfig["seeds"]["inner_cv"])
    cols = gb.feature_filter(X, tr_rows, features["min_train_present"], features["min_train_absent"])
    clf = gb.fit_model(X[tr_rows][:, cols], y, C, model, gconfig["seeds"]["model"])
    coef = clf.coef_[0]
    got = {"C": C, "features_used": int(cols.shape[0]),
           "vocabulary_sha256": gb.sha256_bytes(cols.astype(np.int64).tobytes()),
           "nonzero_coefficients": int(np.count_nonzero(coef))}
    for key in config["refit_must_match"]:
        if got[key] != frozen.get(key):
            raise RefitMismatch(f"{task['task_id']}: {key} refit {got[key]} against frozen {frozen.get(key)}")

    drug = task["antimicrobial"]
    isolates = [e["isolate_id"] for e in task["train"]]
    determinants = defaultdict(list)
    for i, iso in enumerate(isolates):
        for det in carriage.get((iso, drug), ()):  # called determinants for this drug
            determinants[det].append(i)
    det_vectors = {}
    for det, idx in determinants.items():
        vec = np.zeros(len(isolates), dtype=np.int8)
        vec[idx] = 1
        if 0 < vec.sum() < len(isolates):
            det_vectors[det] = vec
    st_groups = defaultdict(list)
    for i, iso in enumerate(isolates):
        if iso in st_of:
            st_groups[st_of[iso]].append(i)
    st_vectors = {}
    for key, idx in st_groups.items():
        if len(idx) < config["attribution"]["minimum_st_isolates"]:
            continue
        vec = np.zeros(len(isolates), dtype=np.int8)
        vec[idx] = 1
        if vec.sum() < len(isolates):
            st_vectors[key] = vec

    nz = np.flatnonzero(coef)
    sub = X[tr_rows][:, cols[nz]].toarray().astype(np.int8) if nz.shape[0] else np.zeros((len(isolates), 0), np.int8)
    cut = config["attribution"]["phi_cut"]
    per_column = []
    for j, k in enumerate(nz):
        column = int(cols[k])
        dets = sorted(by_column.get(column, ()))
        pos_drug = any(drug in drugs_of.get(d, ()) for d in dets)
        pd_, pd_name = best_phi(sub[:, j], det_vectors)
        pl_, pl_name = best_phi(sub[:, j], st_vectors)
        per_column.append({"column": column, "coefficient": float(coef[k]),
                           "positional_determinants": ";".join(dets) if dets else NA,
                           "positional_drug": bool(pos_drug),
                           "phi_determinant": round(pd_, 4), "phi_determinant_name": pd_name,
                           "phi_lineage": round(pl_, 4), "phi_lineage_st": pl_name,
                           "feature_class": classify(pd_, pl_, cut)})
    return {"task_id": task["task_id"], "status": "success", "antimicrobial": drug,
            "cohort": task["cohort"], "split_strategy": task["strategy"],
            "fold_or_holdout_id": task["fold"],
            "n_train": int(tr_rows.shape[0]), "train_R": int(y.sum()),
            "determinants_in_training": len(det_vectors), "sequence_types_tested": len(st_vectors),
            **got, "columns": per_column}


def shares(record: dict) -> dict:
    cols = record["columns"]
    total = sum(abs(c["coefficient"]) for c in cols)
    pos = sum(abs(c["coefficient"]) for c in cols if c["coefficient"] > 0)
    neg = total - pos
    out = {"abs_weight": round(total, 6), "positive_abs_weight": round(pos, 6),
           "negative_abs_weight": round(neg, 6),
           "positional_any": sum(1 for c in cols if c["positional_determinants"] != NA),
           "positional_drug": sum(1 for c in cols if c["positional_drug"])}
    for cls in ("determinant_tracking", "lineage_tracking", "both", "neither"):
        w = sum(abs(c["coefficient"]) for c in cols if c["feature_class"] == cls)
        wp = sum(abs(c["coefficient"]) for c in cols if c["feature_class"] == cls and c["coefficient"] > 0)
        out[f"share_{cls}"] = round(w / total, 4) if total else NA
        out[f"share_{cls}_positive"] = round(wp / pos, 4) if pos else NA
    return out


# ---------------------------------------------------------------- stages
def stage_freeze(config_path: Path, benchmark_dir: Path, decomposition_dir: Path, baseline: Path) -> dict:
    config = design(CONFIG_VERSION)
    config["upstream"] = upstream_block(benchmark_dir, decomposition_dir, baseline)
    pop.write_json_atomic(Path(config_path), config)
    return {"config": str(config_path), "config_sha256": pop.sha256(Path(config_path))}


def stage_check(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                decomposition_dir: Path, population: Path, baseline: Path) -> dict:
    check_upstream(config, benchmark_dir, decomposition_dir, baseline)
    _, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    audited = audited_tasks(config, tasks)
    by_column, drugs_of = positional_columns(decomposition_dir, resolve(config["upstream"]["mechanism_catalogue"]))
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    write_tsv(p["scope"], ("task_id", "antimicrobial", "split_strategy", "fold_or_holdout_id",
                           "n_train", "train_R"),
              [{"task_id": t["task_id"], "antimicrobial": t["antimicrobial"],
                "split_strategy": t["strategy"], "fold_or_holdout_id": t["fold"],
                "n_train": len(t["train"]), "train_R": sum(1 for e in t["train"] if e["phenotype"] == "R")}
               for t in audited])
    by_strategy = Counter(t["strategy"] for t in audited)
    scope = {"audited_fits": len(audited), "by_strategy": dict(sorted(by_strategy.items())),
             "antimicrobials": len({t["antimicrobial"] for t in audited}),
             "positionally_attributable_columns": len(by_column),
             "determinants_with_columns": len({d for ds in by_column.values() for d in ds}),
             "kept_kmers": json.loads((Path(benchmark_dir) / "matrix" / "feature_manifest.json")
                                      .read_text(encoding="utf-8"))["kept_features"],
             # the matrix merges k-mers with identical presence patterns, so its columns
             # are patterns and not k-mers
             "matrix_columns": int(np.load(Path(benchmark_dir) / "matrix" / "feature_pattern.npy").max()) + 1}
    gb.write_json(p["manifest"], {"analysis_version": config["analysis_version"],
                                  "builder_version": VERSION,
                                  "config_sha256": pop.sha256(Path(config_path)),
                                  "scope_sha256": pop.sha256(p["scope"]), **scope,
                                  "written_at": now()})
    return scope


def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
              decomposition_dir: Path, population: Path, baseline: Path,
              workers: int, limit: int | None, only: str | None) -> dict:
    check_upstream(config, benchmark_dir, decomposition_dir, baseline)
    inputs, tasks, _ = load_benchmark(config, benchmark_dir, population, baseline)
    audited = audited_tasks(config, tasks)
    if only:
        audited = [t for t in audited if only in t["task_id"]]
    if limit:
        audited = audited[:limit]
    by_column, drugs_of = positional_columns(decomposition_dir, resolve(config["upstream"]["mechanism_catalogue"]))
    carriage, st_of = carriage_and_lineage(baseline)
    taskdir = paths(outdir)["fits"]
    taskdir.mkdir(parents=True, exist_ok=True)
    todo = []
    counts = Counter()
    for t in audited:
        path = taskdir / f"{t['task_id']}.json"
        if path.exists():
            prev = json.loads(path.read_text(encoding="utf-8"))
            if prev.get("status") == "success" and prev.get("vocabulary_sha256"):
                counts["reused"] += 1
                continue
        todo.append(t)
    if todo:
        frozen_records = frozen_task_records(benchmark_dir)
        for t in todo:
            if t["task_id"] not in frozen_records:
                raise ScopeError(f"no frozen task record for {t['task_id']}")
        matrix_dir = str(Path(benchmark_dir) / "matrix")
        shared = (config, inputs["config"], by_column, drugs_of, carriage, st_of)

        def save(record):
            gb.write_json(taskdir / f"{record['task_id']}.json", {**record, "finished_at": now()})
            counts["success"] += 1
            print(f"{now()} {record['task_id']} success {len(record['columns'])} non-zero", flush=True)

        if workers <= 1:
            X, row_of, _ = gb.load_matrix(Path(matrix_dir))
            for t in todo:
                save(audit_fit(t, X, row_of, config, inputs["config"], frozen_records[t["task_id"]],
                               by_column, drugs_of, carriage, st_of))
        else:
            # the fits are deterministic, so splitting them over processes cannot change a result
            from concurrent.futures import ProcessPoolExecutor, as_completed
            with ProcessPoolExecutor(max_workers=workers) as pool:
                futures = [pool.submit(_worker, (t,
                                                 matrix_dir, frozen_records[t["task_id"]], shared))
                           for t in todo]
                for future in as_completed(futures):
                    save(future.result())
    record = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
              "config_sha256": pop.sha256(Path(config_path)),
              "audited_fits": len(audited), "counts": dict(counts), "finished_at": now()}
    gb.write_json(paths(outdir)["run_record"], record)
    return {"audited_fits": len(audited), "counts": dict(counts)}


_MATRIX = {}


def _worker(payload):
    task, matrix_dir, frozen, shared = payload
    if matrix_dir not in _MATRIX:
        _MATRIX[matrix_dir] = gb.load_matrix(Path(matrix_dir))[:2]
    X, row_of = _MATRIX[matrix_dir]
    config, gconfig, by_column, drugs_of, carriage, st_of = shared
    return audit_fit(task, X, row_of, config, gconfig, frozen, by_column, drugs_of, carriage, st_of)


def frozen_task_records(benchmark_dir: Path) -> dict:
    out = {}
    for path in sorted((Path(benchmark_dir) / "tasks").glob("*.json")):
        row = json.loads(path.read_text(encoding="utf-8"))
        if row.get("status") == "success":
            out[row["task_id"]] = row
    return out


def drug_class(drug: str, config: dict) -> str:
    return "fluoroquinolone" if drug in config["fluoroquinolones"] else "acquired_gene"


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path,
                 decomposition_dir: Path, baseline: Path) -> dict:
    check_upstream(config, benchmark_dir, decomposition_dir, baseline)
    p = paths(outdir)
    records = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(p["fits"].glob("*.json"))]
    if not records:
        raise ScopeError("no audited fits; run the run stage first")
    fit_rows, top_rows = [], []
    for r in records:
        s = shares(r)
        fit_rows.append({"task_id": r["task_id"], "cohort": r["cohort"],
                         "antimicrobial": r["antimicrobial"], "split_strategy": r["split_strategy"],
                         "fold_or_holdout_id": r["fold_or_holdout_id"], "n_train": r["n_train"],
                         "train_R": r["train_R"], "features_used": r["features_used"],
                         "nonzero": len(r["columns"]), "status": r["status"], **s})
        ranked = sorted(r["columns"], key=lambda c: -abs(c["coefficient"]))[:config["top_features_per_fit"]]
        for i, c in enumerate(ranked, start=1):
            top_rows.append({"antimicrobial": r["antimicrobial"], "split_strategy": r["split_strategy"],
                             "fold_or_holdout_id": r["fold_or_holdout_id"], "rank": i,
                             "column": c["column"], "coefficient": round(c["coefficient"], 6),
                             "positional_determinants": c["positional_determinants"],
                             "phi_determinant": c["phi_determinant"],
                             "phi_determinant_name": c["phi_determinant_name"],
                             "phi_lineage": c["phi_lineage"], "phi_lineage_st": c["phi_lineage_st"],
                             "feature_class": c["feature_class"]})
    grouped = defaultdict(list)
    for row in fit_rows:
        grouped[(row["antimicrobial"], row["split_strategy"])].append(row)
    mean = lambda rows, key: round(float(np.mean([r[key] for r in rows if r[key] != NA])), 4)  # noqa: E731
    drug_rows = []
    for (drug, strategy), rows in sorted(grouped.items()):
        drug_rows.append({"antimicrobial": drug, "split_strategy": strategy,
                          "drug_class": drug_class(drug, config), "folds": len(rows),
                          "mean_nonzero": round(float(np.mean([r["nonzero"] for r in rows])), 1),
                          "mean_share_determinant_tracking_positive":
                              mean(rows, "share_determinant_tracking_positive"),
                          "mean_share_lineage_tracking_positive":
                              mean(rows, "share_lineage_tracking_positive"),
                          "mean_share_both_positive": mean(rows, "share_both_positive"),
                          "mean_share_neither_positive": mean(rows, "share_neither_positive"),
                          "mean_positional_drug_share":
                              round(float(np.mean([r["positional_drug"] / r["nonzero"] if r["nonzero"] else 0
                                                   for r in rows])), 4)})
    write_tsv(p["per_fit"], FIT_FIELDS, fit_rows)
    write_tsv(p["per_drug"], DRUG_FIELDS, drug_rows)
    write_tsv(p["top"], TOP_FIELDS, top_rows)
    by_class = defaultdict(list)
    for row in drug_rows:
        by_class[(row["drug_class"], row["split_strategy"])].append(row)
    contrast = {f"{cls}/{strategy}": {
        "drugs": len(rows),
        "median_share_determinant_tracking_positive":
            round(float(np.median([r["mean_share_determinant_tracking_positive"] for r in rows])), 4),
        "median_share_lineage_tracking_positive":
            round(float(np.median([r["mean_share_lineage_tracking_positive"] for r in rows])), 4)}
        for (cls, strategy), rows in sorted(by_class.items())}
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(Path(config_path)), "fits": len(fit_rows),
               "positional_drug_columns_used": sum(r["positional_drug"] for r in fit_rows),
               "contrast": contrast, "written_at": now()}
    gb.write_json(p["summary"], summary)
    return {k: summary[k] for k in ("fits", "positional_drug_columns_used", "contrast")}


# ---------------------------------------------------------------- cli
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("stage", choices=("freeze", "check", "run", "report"))
    parser.add_argument("--benchmark", type=Path, required=True)
    parser.add_argument("--decomposition", type=Path, required=True)
    parser.add_argument("--population", type=Path)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--only", type=str)
    args = parser.parse_args(argv)

    if args.stage == "freeze":
        out = stage_freeze(args.config, args.benchmark, args.decomposition, args.baseline)
    else:
        config = json.loads(Path(args.config).read_text(encoding="utf-8"))
        if config.get("config_version") != CONFIG_VERSION:
            raise ScopeError(f"config version {config.get('config_version')} is not {CONFIG_VERSION}")
        if args.stage == "check":
            out = stage_check(config, args.config, args.outdir, args.benchmark, args.decomposition,
                              args.population, args.baseline)
        elif args.stage == "run":
            out = stage_run(config, args.config, args.outdir, args.benchmark, args.decomposition,
                            args.population, args.baseline, args.workers, args.limit, args.only)
        else:
            out = stage_report(config, args.config, args.outdir, args.benchmark, args.decomposition,
                               args.baseline)
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
