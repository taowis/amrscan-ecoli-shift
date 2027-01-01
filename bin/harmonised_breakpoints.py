#!/usr/bin/env python3
"""Labels re-derived from the MIC values under one breakpoint standard, and the analysis refitted on them.

The submitted R and S calls were made by many laboratories against whatever
standard each used. This stage re-adjudicates every endpoint from its MIC
values against the criteria FDA recognises for Enterobacterales, which are the
CLSI M100-Ed36 Table 2A-1 criteria with the FDA exceptions applied, and refits
the analysis on the result. Censored values are read as intervals and
adjudicated only when the interval lies wholly inside one category, so how much
of each drug can be answered is part of the answer. Design: decision 0020.

Commands, run in this order:
  freeze      write the analysis config with the breakpoints and the upstream
              hashes; nothing is built
  check       rebuild the published tasks, recompute the two published
              correlations from the frozen predictions, and write the manifest
  adjudicate  re-adjudicate every endpoint from its MIC values and write the
              per-endpoint labels and the concordance table
  tasks       derive each arm's drug plan, cohort and splits, and validate them
  run         fit an arm's tasks against the published matrix (resumable)
  report      pooled AUROC, gaps and both correlations, per arm, against the
              published run

The published outputs are never touched. Each arm re-derives its own splits,
because its cohort differs from the published one.
"""

import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import error_decomposition as ed  # noqa: E402
import generalisation_benchmark as gb  # noqa: E402
import label_sensitivity as ls  # noqa: E402
import population_structure as pop  # noqa: E402
import representation_sensitivity as rs  # noqa: E402

VERSION = "1.0.0"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "harmonised_breakpoints_v1"
NA = "NA"
INF = math.inf
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/harmonised_breakpoints_v1.json"
COHORT = "common"
STRATEGIES = ("random", "random_cluster", "lineage", "project", "country", "geography", "temporal")
HOLDOUTS = ("lineage", "project", "country", "geography", "temporal")
ARMS = ("harmonised", "intermediate_resistant")
PROJECT = "PRJNA1322038"
PUBLISHED_RHO = dict(ls.PUBLISHED_RHO)
ROUNDING = 5e-7
MIC_UNITS = "mg/L"
REQUIRED_KEYS = ("analysis_version", "config_version", "cohort_id", "description", "decision_record",
                 "scope", "arms", "breakpoints", "adjudication", "novelty", "published_correlations",
                 "features", "upstream")

write_tsv, now = gb.write_tsv, gb.now
UpstreamError, ScopeError = ls.UpstreamError, ls.ScopeError
resolve, fnum, spearman = ls.resolve, ls.fnum, ls.spearman
scope_tasks, scope_rows, SCOPE_FIELDS = ls.scope_tasks, ls.scope_rows, ls.SCOPE_FIELDS
gap_table, read_fit_predictions, check_published = ls.gap_table, ls.read_fit_predictions, ls.check_published
determinants, fold_variables, fold_table = ls.determinants, ls.fold_variables, ls.fold_table
aggregate_variables, FOLD_FIELDS = ls.aggregate_variables, ls.FOLD_FIELDS

# The published gaps were measured on the endpoints the submitters labelled; an arm's are measured
# on the endpoints its own labels resolve, which is a different test set. Scoring the published
# model on the arm's endpoints under the arm's labels sits between the two and splits the move in
# the gap into the part the labels account for and the part the refit accounts for.
GAP_FIELDS = ls.GAP_FIELDS + ("scope_delta_AUROC", "relabelled_folds", "relabelled_AUROC_comparator",
                              "relabelled_AUROC_holdout", "relabelled_delta_AUROC",
                              "scope_effect", "label_effect", "refit_effect")

# The criteria FDA recognises for Enterobacterales, in mg/L. The baseline is CLSI M100-Ed36 Table 2A-1;
# `source` names the row a value came from. `middle` is the category between S and R where the standard
# defines one: I, or SDD where the standard calls it susceptible-dose dependent. A drug with middle None
# has no category between the two, so a value that falls there is left unresolved.
CLSI = "CLSI M100-Ed36 Table 2A-1"
FDA = "FDA exception to the recognised standard"
BREAKPOINTS = {
    "amoxicillin-clavulanic acid": {"S": 8, "R": 32, "middle": "I", "source": CLSI,
                                    "note": "amoxicillin component, clavulanate fixed at 4"},
    "ampicillin": {"S": 8, "R": 32, "middle": "I", "source": CLSI},
    "cefazolin": {"S": 2, "R": 8, "middle": "I", "source": CLSI,
                  "note": ("systemic criteria; FDA does not recognise the uncomplicated urinary tract "
                           "infection criteria of 16 and 32")},
    "cefepime": {"S": 2, "R": 16, "middle": "SDD", "source": CLSI,
                 "note": "the band from 4 to 8 is susceptible-dose dependent, not intermediate"},
    "cefoxitin": {"S": 4, "R": 16, "middle": "I", "source": FDA,
                  "note": "FDA sets its own Enterobacterales criteria; CLSI gives 8, 16 and 32"},
    "ceftazidime": {"S": 4, "R": 16, "middle": "I", "source": CLSI},
    "ceftriaxone": {"S": 1, "R": 4, "middle": "I", "source": CLSI},
    "chloramphenicol": {"S": 8, "R": 32, "middle": "I", "source": CLSI},
    "ciprofloxacin": {"S": 0.25, "R": 1, "middle": "I", "source": CLSI},
    "gentamicin": {"S": 2, "R": 8, "middle": "I", "source": CLSI},
    "levofloxacin": {"S": 0.5, "R": 2, "middle": "I", "source": CLSI},
    "nalidixic acid": {"S": 16, "R": 32, "middle": None, "source": CLSI,
                       "note": "urine-only criteria; the drug is not in the FDA list"},
    "sulfisoxazole": {"S": 256, "R": 512, "middle": None, "source": CLSI,
                      "note": "the sulfonamides row, urine-only criteria; the drug is not in the FDA list"},
    "tetracycline": {"S": 4, "R": 16, "middle": "I", "source": CLSI},
    "trimethoprim-sulfamethoxazole": {"S": 2, "R": 4, "middle": None, "source": CLSI,
                                      "note": "trimethoprim component, sulfamethoxazole at 19 times it"},
    "amikacin": {"S": 4, "R": 16, "middle": "I", "source": CLSI},
    "aztreonam": {"S": 4, "R": 16, "middle": "I", "source": CLSI},
    "ertapenem": {"S": 0.5, "R": 2, "middle": "I", "source": CLSI},
    "kanamycin": {"S": 16, "R": 64, "middle": "I", "source": CLSI},
    "meropenem": {"S": 1, "R": 4, "middle": "I", "source": CLSI},
    "piperacillin-tazobactam": {"S": 8, "R": 32, "middle": "SDD", "source": CLSI,
                                "note": "piperacillin component, tazobactam fixed at 4"},
    "tobramycin": {"S": 2, "R": 8, "middle": "I", "source": CLSI},
}
NO_CRITERIA = {
    "streptomycin": "M100 Table 2A-1 gives disk diffusion criteria only, with no MIC breakpoints",
    "ceftiofur": "a veterinary agent, not in the human table",
}


class AdjudicationError(ValueError):
    pass


# ---------------------------------------------------------------- the MIC intervals

def interval(operator: str, mic: float, series: bool = True):
    """The MIC interval an observation allows, as (low, low_closed, high, high_closed).

    Broth and agar dilution panels step by two, so a value reported as above x means the next tested
    concentration was not reached and the true value is at least 2x; one reported as below x means at most
    x/2. Reading the two strict inequalities that way is what `series` turns on. It can only tighten an
    interval, never move it, and because the breakpoints also sit on the series it can only call R where x
    is exactly one dilution below the resistant breakpoint. Pass series=False for the literal reading,
    which keeps those two operators unbounded on the open side.
    """
    if operator == "=":
        return (mic, True, mic, True)
    if operator == "<=":
        return (0.0, False, mic, True)
    if operator == "<":
        return (0.0, False, mic / 2 if series else mic, True if series else False)
    if operator == ">=":
        return (mic, True, INF, False)
    if operator == ">":
        return (2 * mic if series else mic, True if series else False, INF, False)
    return None


def intersect(a, b):
    """The interval both allow, or None when they contradict each other."""
    if a is None or b is None:
        return None
    alo, alc, ahi, ahc = a
    blo, blc, bhi, bhc = b
    if alo > blo:
        lo, lc = alo, alc
    elif blo > alo:
        lo, lc = blo, blc
    else:
        lo, lc = alo, alc and blc
    if ahi < bhi:
        hi, hc = ahi, ahc
    elif bhi < ahi:
        hi, hc = bhi, bhc
    else:
        hi, hc = ahi, ahc and bhc
    if lo > hi or (lo == hi and not (lc and hc)):
        return None
    return (lo, lc, hi, hc)


def adjudicate(iv, criteria: dict):
    """The category the interval forces, or None when it spans more than one."""
    lo, lo_closed, hi, hi_closed = iv
    s_bp, r_bp = criteria["S"], criteria["R"]
    if hi <= s_bp:
        return "S"
    if lo >= r_bp:
        return "R"
    if criteria["middle"] is None:
        return None
    above = lo > s_bp or (lo == s_bp and not lo_closed)
    below = hi < r_bp or (hi == r_bp and not hi_closed)
    return "I" if (above and below) else None


# ---------------------------------------------------------------- the census

def census_paths(census: Path) -> dict:
    c = Path(census)
    return {"observations": c / "ast_observations.tsv", "endpoints": c / "isolate_drug_endpoints.tsv"}


def read_observations(census: Path, drugs: set) -> dict:
    """Every MIC-bearing observation of the drugs in scope, by its source record id."""
    out = {}
    for r in pop.read_tsv(census_paths(census)["observations"]):
        if r["antimicrobial"] not in drugs:
            continue
        out[r["source_record_id"]] = {
            "mic": r["mic"], "operator": r["mic_operator"], "units": r["mic_units"],
            "standard": r["breakpoint_standard"], "antimicrobial": r["antimicrobial"]}
    return out


def read_census_endpoints(census: Path, drugs: set) -> dict:
    """The census endpoint rows of the drugs in scope, by (isolate, drug)."""
    out = {}
    for r in pop.read_tsv(census_paths(census)["endpoints"]):
        if r["antimicrobial"] not in drugs:
            continue
        out[(r["isolate_id"], r["antimicrobial"])] = r
    return out


def endpoint_interval(record: dict, observations: dict):
    """The intersection of an endpoint's observation intervals, read on the series and literally."""
    whole = (0.0, False, INF, False)
    iv, strict, used, standards, seen = whole, whole, 0, Counter(), 0
    for rid in json.loads(record["source_record_ids_json"]):
        o = observations.get(rid)
        if o is None:
            continue
        seen += 1
        standards[o["standard"]] += 1
        if o["mic"] in ("", NA) or o["units"] != MIC_UNITS:
            continue
        try:
            mic = float(o["mic"])
        except ValueError:
            continue
        this = interval(o["operator"], mic)
        if this is None:
            continue
        used += 1
        iv = intersect(iv, this)
        strict = intersect(strict, interval(o["operator"], mic, series=False))
        if iv is None:
            break
    return iv, strict, used, seen, standards


LABEL_FIELDS = ("isolate_id", "antimicrobial", "submitted", "observations", "mic_observations",
                "interval_low", "interval_high", "resolved_category", "literal_category", "status",
                "agreement", "harmonised", "intermediate_resistant", "breakpoint_standards")


def endpoint_labels(rows: list[dict], census: dict, observations: dict) -> list[dict]:
    """One row per study endpoint: what its MIC values force, and the label each arm gives it."""
    out = []
    for e in rows:
        drug = e["antimicrobial"]
        key = (e["isolate_id"], drug)
        record = census.get(key)
        criteria = BREAKPOINTS.get(drug)
        row = {"isolate_id": e["isolate_id"], "antimicrobial": drug, "submitted": e["phenotype"],
               "observations": 0, "mic_observations": 0, "interval_low": NA, "interval_high": NA,
               "resolved_category": NA, "literal_category": NA,
               "status": "no_criteria" if criteria is None else "no_record",
               "agreement": NA, "harmonised": NA, "intermediate_resistant": NA,
               "breakpoint_standards": NA}
        if criteria is not None and record is not None:
            iv, strict, used, seen, standards = endpoint_interval(record, observations)
            row["observations"] = seen
            row["mic_observations"] = used
            row["breakpoint_standards"] = ";".join(f"{k}:{v}" for k, v in sorted(standards.items())) or NA
            if iv is None:
                row["status"] = "conflicting"
            elif used == 0:
                row["status"] = "no_mic"
            else:
                row["interval_low"] = fnum(iv[0])
                row["interval_high"] = NA if iv[2] == INF else fnum(iv[2])
                literal = adjudicate(strict, criteria) if strict is not None else None
                row["literal_category"] = literal or NA
                call = adjudicate(iv, criteria)
                if call is None:
                    row["status"] = "unresolved"
                else:
                    row["status"] = "resolved"
                    row["resolved_category"] = call
                    if call in ("S", "R"):
                        row["agreement"] = "agree" if call == e["phenotype"] else "disagree"
                        row["harmonised"] = call
                        row["intermediate_resistant"] = call
                    else:
                        row["intermediate_resistant"] = "R"
        out.append(row)
    return out


CONCORDANCE_FIELDS = ("antimicrobial", "tier", "endpoints", "with_mic", "resolved", "resolved_fraction",
                      "resolved_literal", "call_S", "call_R", "call_I", "agree", "disagree", "unresolved",
                      "conflicting", "no_mic", "no_criteria", "clsi_fraction", "eucast_fraction")


def concordance(labels: list[dict], tiers: dict, observations: dict, census: dict) -> list[dict]:
    """Per drug: how much resolves, how far it agrees with the submitted label, and which standards were
    declared. Standard shares are counted over the observations of the study's own endpoints."""
    groups = defaultdict(list)
    for r in labels:
        groups[r["antimicrobial"]].append(r)
    rows = []
    for drug in sorted(groups):
        mine = groups[drug]
        std = Counter()
        for r in mine:
            if r["breakpoint_standards"] == NA:
                continue
            for item in r["breakpoint_standards"].split(";"):
                name, _, count = item.partition(":")
                std[name] += int(count)
        total_std = sum(std.values())
        status = Counter(r["status"] for r in mine)
        calls = Counter(r["resolved_category"] for r in mine if r["status"] == "resolved")
        agree = Counter(r["agreement"] for r in mine if r["agreement"] != NA)
        n = len(mine)
        rows.append({
            "antimicrobial": drug, "tier": tiers.get(drug, NA), "endpoints": n,
            "with_mic": sum(1 for r in mine if r["mic_observations"] > 0),
            "resolved": status["resolved"],
            "resolved_fraction": fnum(status["resolved"] / n) if n else NA,
            "resolved_literal": sum(1 for r in mine if r["literal_category"] != NA),
            "call_S": calls["S"], "call_R": calls["R"], "call_I": calls["I"],
            "agree": agree["agree"], "disagree": agree["disagree"],
            "unresolved": status["unresolved"], "conflicting": status["conflicting"],
            "no_mic": status["no_mic"], "no_criteria": status["no_criteria"],
            "clsi_fraction": fnum(std["CLSI"] / total_std) if total_std else NA,
            "eucast_fraction": fnum(std["EUCAST"] / total_std) if total_std else NA})
    return rows


def correction_check(labels: list[dict], baseline: Path) -> dict:
    """The re-adjudicated labels of the corrected project against both the corrected and the original ones.

    The MIC values were never touched by correction PC0001, so re-adjudicating them is an independent test
    of decision 0004 rather than a restatement of it.
    """
    original = {}
    for r in pop.read_tsv(Path(baseline) / "genotype_phenotype_endpoints.tsv"):
        if r.get("project") == PROJECT:
            original[(r["isolate_id"], r["antimicrobial"])] = (r["phenotype"], r["phenotype_pr5"])
    counts = Counter()
    for row in labels:
        key = (row["isolate_id"], row["antimicrobial"])
        if key not in original or row["harmonised"] == NA:
            continue
        corrected, uncorrected = original[key]
        counts["resolved"] += 1
        counts["matches_corrected"] += row["harmonised"] == corrected
        counts["matches_original"] += row["harmonised"] == uncorrected
    return dict(counts)


# ---------------------------------------------------------------- config

def design() -> dict:
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "cohort_id": "ecoli_research_v1",
        "description": ("Labels re-derived from the MIC values under the Enterobacterales criteria FDA "
                        "recognises, and the common-cohort analysis refitted on them, once with the "
                        "intermediate endpoints dropped and once with them called resistant."),
        "decision_record": "docs/decisions/0020-ecoli-harmonised-breakpoints.md",
        "scope": {"cohort": COHORT, "strategies": list(STRATEGIES),
                  "note": ("each arm re-derives the drug plan, the cohort and the splits with the published "
                           "config, seed and rules; the frozen splits are not reused")},
        "arms": [
            {"id": "harmonised",
             "operation": ("endpoints resolving to S or R take that label; those resolving to the middle "
                           "category, those that do not resolve and those without a MIC are dropped")},
            {"id": "intermediate_resistant",
             "operation": ("as harmonised, except that an endpoint resolving to the middle category takes "
                           "R")},
        ],
        "breakpoints": {"standard": ("the Enterobacterales criteria FDA recognises: " + CLSI +
                                     ", with the FDA exceptions applied"),
                        "units": MIC_UNITS,
                        "criteria": {drug: dict(values) for drug, values in sorted(BREAKPOINTS.items())},
                        "no_criteria": dict(sorted(NO_CRITERIA.items()))},
        "adjudication": {
            "rule": ("each observation gives a MIC interval; the intervals of an endpoint are intersected "
                     "and the result is adjudicated only when it lies wholly inside one category"),
            "intervals": {"=": "[x, x]", "<=": "(0, x]", "<": "(0, x/2]", ">=": "[x, inf)",
                          ">": "[2x, inf)"},
            "dilution_series": ("dilution panels step by two, so above x is read as at least 2x and below "
                                "x as at most x/2; because the breakpoints sit on the same series this can "
                                "only call R where x is one dilution below the resistant breakpoint"),
            "literal_reading": ("the same adjudication with the two strict inequalities left unbounded is "
                                "reported in the literal_category column of the label table and the "
                                "resolved_literal column of the concordance table"),
            "empty_intersection": "recorded as conflicting, not resolved"},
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
    criteria = config["breakpoints"]["criteria"]
    if {k: dict(v) for k, v in criteria.items()} != {k: dict(v) for k, v in BREAKPOINTS.items()}:
        raise ValueError("the config's breakpoints are not the ones this builder adjudicates with")
    if config["breakpoints"]["units"] != MIC_UNITS:
        raise ValueError(f"the breakpoints must be in {MIC_UNITS}")
    if config["published_correlations"] != PUBLISHED_RHO:
        raise ValueError("the config does not pin the published correlations")
    if config["features"]["scaled"] != 200:
        raise ValueError("this analysis runs at the published density only")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "harmonised_breakpoints_manifest.json",
            "published": o / "published_variables.tsv", "labels": o / "endpoint_labels.tsv",
            "concordance": o / "label_concordance.tsv", "plan": o / "plan_comparison.tsv",
            "gaps": o / "gap_comparison.tsv", "correlations": o / "correlations.tsv",
            "summary": o / "summary.json", "arms": o / "arms"}


def arm_paths(outdir: Path, arm: str) -> dict:
    a = paths(outdir)["arms"] / arm
    return {"root": a, "scope": a / "task_scope.tsv", "folds": a / "fold_variables.tsv",
            "fits": a / "fits", "run_record": a / "run_record.json"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = dict(ls.UPSTREAM_FILES)


def upstream_block(benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path, baseline: Path,
                   census: Path) -> dict:
    out = ls.upstream_block(benchmark_dir, decomposition_dir, representation_dir, baseline)
    files = census_paths(census)
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {['ast_' + m for m in missing]}")
    for name, path in sorted(files.items()):
        out[f"ast_{name}_sha256"] = pop.sha256(path)
    return out


def check_upstream(config: dict, benchmark_dir: Path, decomposition_dir: Path, representation_dir: Path,
                   baseline: Path, census: Path) -> dict:
    got = upstream_block(benchmark_dir, decomposition_dir, representation_dir, baseline, census)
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


# ---------------------------------------------------------------- the arms

def read_labels(p: dict) -> dict:
    """The adjudicated label of every endpoint, by (isolate, drug), per arm."""
    out = {}
    for r in pop.read_tsv(p["labels"]):
        out[(r["isolate_id"], r["antimicrobial"])] = r
    return out


def restore_labels(tasks: list[dict], allrows: dict) -> list[dict]:
    """The arm's tasks with the submitted phenotype back on every endpoint.

    Scoring the published model on these separates what re-adjudication did by dropping endpoints from
    what it did by calling them differently: the folds and the endpoint set are the arm's either way.
    """
    submitted = {(e["isolate_id"], e["antimicrobial"]): e["phenotype"] for e in allrows["endpoints"]}
    out = []
    for t in tasks:
        copy = dict(t)
        for side in ("train", "test"):
            rows = []
            for e in t[side]:
                r = dict(e)
                was = submitted.get((e["isolate_id"], e["antimicrobial"]))
                if was is not None:
                    r["phenotype"] = r["phenotype_endpoint"] = was
                rows.append(r)
            copy[side] = rows
        out.append(copy)
    return out


def arm_endpoints(rows: list[dict], arm: str, labels: dict) -> list[dict]:
    out = []
    for e in rows:
        row = labels.get((e["isolate_id"], e["antimicrobial"]))
        if row is None:
            continue
        call = row[arm]
        if call not in ("R", "S"):
            continue
        f = dict(e)
        f["phenotype"] = call
        f["phenotype_endpoint"] = call
        out.append(f)
    return out


def arm_build(inputs: dict, arm: str, labels: dict):
    """One arm's endpoints, drug plan and validated tasks, derived with the published rules."""
    rows = arm_endpoints(inputs["endpoints"], arm, labels)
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


# ---------------------------------------------------------------- stages

def stage_check(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, decomposition_dir: Path,
                population: Path, baseline: Path, upstream: dict) -> dict:
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    inputs, scope, _, rows, rho = ls.published_variables(config, benchmark_dir, decomposition_dir,
                                                         population, baseline)
    write_tsv(p["published"], ls.PUBLISHED_FIELDS, rows)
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


def stage_adjudicate(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                     baseline: Path, census: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    allrows = ls.load_all_endpoints(config, benchmark_dir, population, baseline)
    drugs = set(BREAKPOINTS) | set(NO_CRITERIA)
    study = {d for d, v in allrows["plan"].items() if v["tier"] in ("primary", "secondary")}
    if study != drugs:
        raise AdjudicationError(
            "the panel this builder holds criteria for is not the study panel: "
            f"missing criteria {sorted(study - drugs)}, criteria for non-study drugs "
            f"{sorted(drugs - study)}")
    rows = [e for e in allrows["endpoints"] if e["antimicrobial"] in drugs]
    observations = read_observations(census, drugs)
    endpoints = read_census_endpoints(census, drugs)
    labels = endpoint_labels(rows, endpoints, observations)
    write_tsv(p["labels"], LABEL_FIELDS, labels)
    tiers = {d: v["tier"] for d, v in allrows["plan"].items()}
    table = concordance(labels, tiers, observations, endpoints)
    write_tsv(p["concordance"], CONCORDANCE_FIELDS, table)
    status = Counter(r["status"] for r in labels)
    return {"endpoints": len(labels), "status": dict(status),
            "arm_endpoints": {arm: sum(1 for r in labels if r[arm] in ("R", "S")) for arm in ARMS},
            "drugs_without_criteria": sorted(NO_CRITERIA),
            "correction_check": correction_check(labels, baseline),
            "labels_sha256": pop.sha256(p["labels"]),
            "concordance_sha256": pop.sha256(p["concordance"])}


def stage_tasks(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    labels = read_labels(p)
    pub_inputs, pub_tasks, _ = ls.load_published(config, benchmark_dir, population, baseline)
    pub_scope = scope_tasks(pub_tasks)
    pub_ids = {t["task_id"] for t in pub_scope}
    pub_counts = Counter(t["antimicrobial"] for t in pub_scope)
    pub_rows = Counter(e["antimicrobial"] for e in pub_inputs["endpoints"])
    pub_r = Counter(e["antimicrobial"] for e in pub_inputs["endpoints"] if e["phenotype"] == "R")
    allrows = ls.load_all_endpoints(config, benchmark_dir, population, baseline)
    out, plan_rows = {}, []
    for arm in ARMS:
        a = arm_paths(outdir, arm)
        a["root"].mkdir(parents=True, exist_ok=True)
        rows, plan, tasks, skipped = arm_build(allrows, arm, labels)
        write_tsv(a["scope"], SCOPE_FIELDS, scope_rows(tasks, plan, pub_ids))
        counts = Counter(t["antimicrobial"] for t in tasks)
        arm_rows = Counter(e["antimicrobial"] for e in rows)
        arm_r = Counter(e["antimicrobial"] for e in rows if e["phenotype"] == "R")
        for drug in sorted(set(pub_rows) | set(arm_rows)):
            pt = pub_inputs["plan"].get(drug, {}).get("tier", "excluded")
            at = plan.get(drug, {}).get("tier", "excluded")
            plan_rows.append({"antimicrobial": drug, "published_tier": pt, "arm_tier": at,
                              "published_endpoints": pub_rows[drug], "arm_endpoints": arm_rows[drug],
                              "published_R": pub_r[drug], "arm_R": arm_r[drug],
                              "published_tasks": pub_counts[drug], "arm_tasks": counts[drug],
                              "change": "same" if pt == at else f"{pt} to {at}", "arm": arm})
        out[arm] = {"endpoints": len(rows), "isolates": len({e["isolate_id"] for e in rows}),
                    "tasks": len(tasks), "tasks_by_strategy": dict(Counter(t["strategy"] for t in tasks)),
                    "antimicrobials": len(counts), "not_feasible": len(skipped),
                    "shared_with_published": sum(1 for t in tasks if t["task_id"] in pub_ids),
                    "tier_changes": sorted({r["antimicrobial"] for r in plan_rows
                                            if r["arm"] == arm and r["change"] != "same"})}
    write_tsv(p["plan"], ls.PLAN_FIELDS + ("arm",), plan_rows)
    return out


def stage_run(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
              baseline: Path, representation_dir: Path, arm: str, workers: int, only: str | None,
              memory_gb: float | None) -> dict:
    p, a = paths(outdir), arm_paths(outdir, arm)
    read_manifest(p, config_path)
    if arm not in ARMS:
        raise ScopeError(f"unknown arm {arm}")
    labels = read_labels(p)
    allrows = ls.load_all_endpoints(config, benchmark_dir, population, baseline)
    _, _, tasks, _ = arm_build(allrows, arm, labels)
    frozen = {r["task_id"]: r["split_sha256"] for r in pop.read_tsv(a["scope"])}
    if {t["task_id"]: gb.task_digest(t) for t in tasks} != frozen:
        raise ScopeError(f"{arm}: rebuilt splits differ from the scope written by the tasks stage")
    matrix = Path(benchmark_dir) / "matrix"
    if memory_gb:
        counts = rs.run_tasks_packed(tasks, matrix, a["fits"], allrows["config"], workers,
                                     0.75 * memory_gb * 2 ** 30,
                                     ls.packing_rate(config, representation_dir), only)
    else:
        counts = gb.run_tasks(tasks, matrix, a["fits"], allrows["config"], workers, only)
        counts = counts if isinstance(counts, Counter) else Counter(counts)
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
              "peak_rss_bytes": peak or None, "per_fit": per_fit, "finished_at": now()}
    gb.write_json(a["run_record"], record)
    return {k: record[k] for k in ("arm", "counts", "completed", "failed", "peak_rss_bytes")}


def stage_report(config: dict, config_path: Path, outdir: Path, benchmark_dir: Path, population: Path,
                 baseline: Path) -> dict:
    import numpy as np
    p = paths(outdir)
    read_manifest(p, config_path)
    labels = read_labels(p)
    pub = {(r["antimicrobial"], r["holdout_strategy"]): r for r in pop.read_tsv(p["published"])}
    allrows = ls.load_all_endpoints(config, benchmark_dir, population, baseline)
    minimum = config["novelty"]["min_training_carriers"]
    # the published model's own predictions, one per isolate within a drug and strategy, so an arm's
    # folds can be scored with them even where the arm rebuilt the folds
    published_probs = defaultdict(dict)
    for (drug, strategy, _), probs in ls.frozen_predictions(
            resolve(benchmark_dir) / "predictions.tsv.gz").items():
        published_probs[(drug, strategy)].update(probs)
    gap_rows, corr_rows, summary_arms = [], [], {}
    for arm in ARMS:
        a = arm_paths(outdir, arm)
        _, _, tasks, _ = arm_build(allrows, arm, labels)
        taskdir = a["fits"] / "tasks"
        for t in tasks:
            f = taskdir / f"{t['task_id']}.json"
            if f.exists():
                st = json.loads(f.read_text(encoding="utf-8"))
                if st.get("status") == "success" and st.get("split_sha256") != gb.task_digest(t):
                    raise ScopeError(f"{arm} {t['task_id']} was fitted on a different split")
        gaps = gap_table(tasks, lambda d, s, fo, td=taskdir: read_fit_predictions(
            td, gb.task_id(COHORT, d, s, fo)))
        # the published model on this arm's endpoints, first under the submitted labels and then under
        # the arm's, so the move in the gap splits three ways: which endpoints are evaluable, what they
        # are called, and the refit. A fold whose test isolates the published run did not all predict
        # yields no AUROC and drops out of the decomposition.
        probs = lambda d, s, fo: published_probs.get((d, s), {})  # noqa: E731
        scoped = gap_table(restore_labels(tasks, allrows), probs)
        relabelled = gap_table(tasks, probs)
        keys = {(e["isolate_id"], e["antimicrobial"]) for t in tasks for e in t["train"] + t["test"]}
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
                "published_delta_AUROC": q.get("delta_AUROC", NA),
                "arm_delta_AUROC": fnum(g["delta_AUROC"]),
                "delta_of_delta": fnum(g["delta_AUROC"] - pd) if (g["delta_AUROC"] is not None
                                                                  and pd is not None) else NA,
                "published_unseen_mechanism_fraction": q.get("unseen_mechanism_fraction", NA),
                "arm_unseen_mechanism_fraction": fnum(v.get("unseen_mechanism_fraction")),
                "published_lineage_shift": q.get("lineage_shift", NA),
                "arm_lineage_shift": fnum(v.get("lineage_shift"))})
            rl, sc = relabelled.get(key, {}), scoped.get(key, {})
            rd, sd, ad = rl.get("delta_AUROC"), sc.get("delta_AUROC"), g["delta_AUROC"]
            step = lambda a, b: fnum(a - b) if (a is not None and b is not None) else NA  # noqa: E731
            gap_rows[-1].update({
                "scope_delta_AUROC": fnum(sd),
                "relabelled_folds": rl.get("folds", NA),
                "relabelled_AUROC_comparator": fnum(rl.get("AUROC_comparator")),
                "relabelled_AUROC_holdout": fnum(rl.get("AUROC_holdout")),
                "relabelled_delta_AUROC": fnum(rd),
                "scope_effect": step(sd, pd), "label_effect": step(rd, sd),
                "refit_effect": step(ad, rd)})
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
        def spread(field, rows=mine):
            v = [float(r[field]) for r in rows if r[field] != NA]
            if not v:
                return {}
            return {"n": len(v), "median": fnum(float(np.median(v))),
                    "p05": fnum(float(np.quantile(v, 0.05))), "p95": fnum(float(np.quantile(v, 0.95))),
                    "max_abs": fnum(float(np.abs(v).max()))}

        summary_arms[arm] = {
            "pairs": len(mine), "pairs_in_published_run": sum(r["in_published_run"] == "true" for r in mine),
            "gap_shift": spread("delta_of_delta"), "scope_effect": spread("scope_effect"),
            "label_effect": spread("label_effect"), "refit_effect": spread("refit_effect"),
            "correlations": {r["variable"]: {"arm_rho": r["arm_rho"], "arm_n": r["arm_n"]}
                             for r in corr_rows if r["arm"] == arm}}
    write_tsv(p["gaps"], GAP_FIELDS, gap_rows)
    write_tsv(p["correlations"], ls.CORR_FIELDS, corr_rows)
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(config_path), "arms": summary_arms,
               "published_correlations": config["published_correlations"], "written_at": now()}
    gb.write_json(p["summary"], summary)
    return summary_arms


# ---------------------------------------------------------------- command line

def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=("freeze", "check", "adjudicate", "tasks", "run", "report"))
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--benchmark", type=Path, required=True, help="generalisation_v1 output directory")
    parser.add_argument("--decomposition", type=Path, help="error_decomposition_v1 output directory")
    parser.add_argument("--representation", type=Path, help="representation_sensitivity_v1 output directory")
    parser.add_argument("--census", type=Path, help="AST census processed directory")
    parser.add_argument("--population", type=Path, required=True, help="PR #6 population build directory")
    parser.add_argument("--baseline", type=Path, required=True, help="PR #7 baseline build directory")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--arm", choices=ARMS, help="which arm to fit (run)")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--memory-gb", type=float, help="turn on memory packing with this job memory")
    parser.add_argument("--only", help="substring of the task ids to fit")
    args = parser.parse_args(argv)

    if args.command == "freeze":
        for name in ("decomposition", "representation", "census"):
            if getattr(args, name) is None:
                parser.error(f"freeze needs --{name}")
        config = {**design(), "upstream": upstream_block(args.benchmark, args.decomposition,
                                                         args.representation, args.baseline, args.census)}
        gb.write_json(args.config, config)
        print(json.dumps({"config": str(args.config), "sha256": pop.sha256(args.config)}))
        return 0

    config = load_config(args.config)

    if args.command == "check":
        for name in ("decomposition", "representation", "census"):
            if getattr(args, name) is None:
                parser.error(f"check needs --{name}")
        up = check_upstream(config, args.benchmark, args.decomposition, args.representation, args.baseline,
                            args.census)
        print(json.dumps(stage_check(config, args.config, args.outdir, args.benchmark, args.decomposition,
                                     args.population, args.baseline, up)))
        return 0

    if args.command == "adjudicate":
        if args.census is None:
            parser.error("adjudicate needs --census")
        print(json.dumps(stage_adjudicate(config, args.config, args.outdir, args.benchmark, args.population,
                                          args.baseline, args.census)))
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

    print(json.dumps(stage_report(config, args.config, args.outdir, args.benchmark, args.population,
                                  args.baseline)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
