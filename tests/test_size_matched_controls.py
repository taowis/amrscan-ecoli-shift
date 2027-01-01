"""Offline tests for the size-matched controls (synthetic draws, and the study for the stages)."""

from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
sys.path.insert(0, str(ROOT / "tests"))
spec = importlib.util.spec_from_file_location("size_matched_controls", ROOT / "bin/size_matched_controls.py")
smc = importlib.util.module_from_spec(spec)
sys.modules["size_matched_controls"] = smc
spec.loader.exec_module(smc)
gb, ed, pop = smc.gb, smc.ed, smc.pop
NA = smc.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def endpoints(start, n_r, n_s, drug="ampicillin"):
    out = []
    for k in range(n_r + n_s):
        out.append({"isolate_id": f"PDT{start + k:09d}.1", "antimicrobial": drug,
                    "phenotype": "R" if k < n_r else "S", "split_unit": f"u{start + k}"})
    return out


def task(drug, strategy, fold, train, test):
    return gb.make_task(smc.COHORT, drug, strategy, fold, train, test)


class ConfigTests(unittest.TestCase):
    def config(self, tmp, **changes):
        config = {**smc.design(20261220), "upstream": {}}
        for key, value in changes.items():
            if value is None:
                config.pop(key)
            else:
                config[key] = value
        path = Path(tmp) / "config.json"
        gb.write_json(path, config)
        return path

    def test_the_frozen_design_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = smc.load_config(self.config(tmp))
            self.assertEqual(config["draws"]["count"], 20)
            self.assertEqual(config["draws"]["base_seed"], 20261220)
            self.assertEqual(tuple(config["scope"]["strategies"]), smc.HOLDOUTS)
            self.assertEqual(config["supersedes"], "docs/decisions/0012-ecoli-size-matched-controls.md")
            self.assertTrue(config["decision_record"].endswith("0013-ecoli-size-matched-controls-v2.md"))

    def test_a_config_missing_a_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                smc.load_config(self.config(tmp, bootstrap=None))
            self.assertIn("bootstrap", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                smc.load_config(self.config(tmp, config_version="1.0.0"))
            self.assertIn(smc.ANALYSIS_VERSION, str(e.exception))

    def test_a_config_with_another_scope_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                smc.load_config(self.config(tmp, scope={"cohort": "maximal",
                                                        "strategies": list(smc.HOLDOUTS)}))
            self.assertIn("scope is not the frozen one", str(e.exception))

    def test_a_config_with_other_control_variants_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            control = {**smc.design(1)["control"], "variants": {"size_only": "x"}}
            with self.assertRaises(ValueError) as e:
                smc.load_config(self.config(tmp, control=control))
            self.assertIn("control variants", str(e.exception))

    def test_a_config_without_a_fixed_seed_or_draws_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            for draws in ({"count": 0, "base_seed": 1}, {"count": 20, "base_seed": "random"}):
                with self.assertRaises(ValueError) as e:
                    smc.load_config(self.config(tmp, draws={**smc.design(1)["draws"], **draws}))
                self.assertIn("base seed", str(e.exception))

    def test_a_config_at_another_density_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            features = {**smc.design(1)["features"], "scaled": 1000}
            with self.assertRaises(ValueError) as e:
                smc.load_config(self.config(tmp, features=features))
            self.assertIn("R0 density", str(e.exception))

    def test_paths_sit_under_the_outdir(self):
        p = smc.paths(Path("/tmp/out"))
        for key in ("manifest", "scope", "targets", "fits", "run_record", "matched_gap", "correlations",
                    "summary"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))

    def test_resolve_leaves_an_absolute_path_alone(self):
        self.assertEqual(smc.resolve("/tmp/x"), Path("/tmp/x"))
        self.assertEqual(smc.resolve("bin"), ROOT / "bin")


class ScopeTests(unittest.TestCase):
    def folds(self, sizes, r_share=0.5):
        out = {}
        for i, n in enumerate(sizes):
            n_r = int(n * r_share)
            out[f"fold{i + 1}"] = task("ampicillin", "random", f"fold{i + 1}",
                                       endpoints(1000 * (i + 1), n_r, n - n_r), endpoints(1, 5, 5))
        return out

    def test_counts_split_the_phenotypes(self):
        self.assertEqual(smc.counts(endpoints(1, 3, 7)), (10, 3))
        self.assertEqual(smc.counts([]), (0, 0))

    def test_a_task_smaller_than_every_random_fold_is_deficient(self):
        holdout = task("ampicillin", "country", "AU", endpoints(1, 10, 10), endpoints(500, 5, 5))
        row = smc.classify(holdout, self.folds([60, 80]))
        self.assertEqual(row["status"], "deficient")
        self.assertEqual(row["size_deficit"], 40)
        self.assertEqual((row["size_only"], row["size_and_balance"]), ("yes", "yes"))
        self.assertEqual((row["balance_shortfall_R"], row["balance_shortfall_S"]), (0, 0))

    def test_a_task_as_large_as_the_smallest_fold_has_no_deficit(self):
        holdout = task("ampicillin", "country", "AU", endpoints(1, 30, 30), endpoints(500, 5, 5))
        row = smc.classify(holdout, self.folds([60, 80]))
        self.assertEqual(row["status"], "no_size_deficit")
        self.assertEqual(row["size_deficit"], 0)
        self.assertEqual((row["size_only"], row["size_and_balance"]), ("no", "no"))

    def test_a_balance_a_fold_cannot_supply_is_recorded_with_its_shortfall(self):
        # the holdout trains on 15 isolates, 14 of them resistant; the smallest fold has 10 resistant
        holdout = task("ampicillin", "country", "AU", endpoints(1, 14, 1), endpoints(500, 5, 5))
        row = smc.classify(holdout, self.folds([40, 20], r_share=0.5))
        self.assertEqual(row["status"], "deficient")
        self.assertEqual(row["size_deficit"], 5)
        self.assertEqual((row["size_only"], row["size_and_balance"]), ("yes", "no"))
        self.assertEqual(row["balance_shortfall_R"], 4)

    def test_holdout_tasks_and_random_folds_split_the_benchmark(self):
        tasks = [task("ampicillin", "country", "AU", endpoints(1, 5, 5), endpoints(90, 2, 2)),
                 task("ampicillin", "random", "fold1", endpoints(1, 5, 5), endpoints(90, 2, 2)),
                 {**task("ampicillin", "lineage", "ST1", endpoints(1, 5, 5), endpoints(90, 2, 2)),
                  "cohort": "maximal"},
                 task("ampicillin", "random_cluster", "fold1", endpoints(1, 5, 5), endpoints(90, 2, 2))]
        self.assertEqual([t["strategy"] for t in smc.holdout_tasks(tasks)], ["country"])
        self.assertEqual(list(smc.random_folds(tasks)["ampicillin"]), ["fold1"])

    def test_targets_are_shared_by_tasks_that_ask_for_the_same_counts(self):
        scope = [{"task_id": "a", "antimicrobial": "amp", "n_train": 50, "train_R": 20,
                  "status": "deficient", "size_only": "yes", "size_and_balance": "yes"},
                 {"task_id": "b", "antimicrobial": "amp", "n_train": 50, "train_R": 20,
                  "status": "deficient", "size_only": "yes", "size_and_balance": "yes"},
                 {"task_id": "c", "antimicrobial": "amp", "n_train": 50, "train_R": 30,
                  "status": "deficient", "size_only": "yes", "size_and_balance": "no"},
                 {"task_id": "d", "antimicrobial": "amp", "n_train": 99, "train_R": 40,
                  "status": "no_size_deficit", "size_only": "no", "size_and_balance": "no"}]
        found = smc.targets_of(scope)
        self.assertEqual(found[("size_only", "amp", 50, None)], ["a", "b", "c"])
        self.assertEqual(found[("size_and_balance", "amp", 50, 20)], ["a", "b"])
        self.assertNotIn(("size_and_balance", "amp", 50, 30), found)


class DrawTests(unittest.TestCase):
    def fold(self, n_r=30, n_s=30):
        return task("ampicillin", "random", "fold1", endpoints(1, n_r, n_s), endpoints(9000, 5, 5))

    def test_a_control_is_named_by_its_target_and_not_by_a_task(self):
        name = smc.control_id("size_only", "piperacillin/tazobactam", 50, None, "fold1", 7)
        self.assertEqual(name, "size_only__piperacillin_tazobactam__n50__rany__fold1__draw07")
        self.assertEqual(smc.control_id("size_and_balance", "amp", 50, 20, "fold2", 0),
                         "size_and_balance__amp__n50__r20__fold2__draw00")

    def test_the_draw_seed_depends_on_every_part_of_the_target(self):
        base = dict(base_seed=1, variant="size_only", drug="amp", fold="fold1", n=50, r=None, index=0)
        seed = smc.draw_seed(**base)
        self.assertEqual(seed, smc.draw_seed(**base))
        for change in ({"base_seed": 2}, {"variant": "size_and_balance"}, {"drug": "tet"},
                       {"fold": "fold2"}, {"n": 51}, {"r": 20}, {"index": 1}):
            self.assertNotEqual(seed, smc.draw_seed(**{**base, **change}), change)

    def test_a_draw_does_not_depend_on_the_pool_order(self):
        pool = self.fold()["train"]
        first = [e["isolate_id"] for e in smc.subsample(sorted(pool, key=lambda e: e["isolate_id"]), 10, 5)]
        shuffled = sorted(pool, key=lambda e: e["isolate_id"], reverse=True)
        second = [e["isolate_id"] for e in smc.subsample(sorted(shuffled, key=lambda e: e["isolate_id"]), 10, 5)]
        self.assertEqual(first, second)

    def test_a_size_only_draw_takes_the_asked_for_number(self):
        drawn = smc.draw_training(self.fold(), 20, None, 11)
        self.assertEqual(len(drawn), 20)
        self.assertEqual(len({e["isolate_id"] for e in drawn}), 20)
        pool = {e["isolate_id"] for e in self.fold()["train"]}
        self.assertTrue({e["isolate_id"] for e in drawn} <= pool)

    def test_a_balanced_draw_takes_the_asked_for_class_counts(self):
        drawn = smc.draw_training(self.fold(), 20, 15, 11)
        self.assertEqual(len(drawn), 20)
        self.assertEqual(sum(e["phenotype"] == "R" for e in drawn), 15)

    def test_a_draw_the_fold_cannot_supply_is_refused(self):
        self.assertIsNone(smc.draw_training(self.fold(), 200, None, 1))
        self.assertIsNone(smc.draw_training(self.fold(), 40, 35, 1))
        self.assertIsNone(smc.draw_training(self.fold(), 40, 5, 1))

    def test_a_draw_never_reaches_into_the_fold_test_isolates(self):
        fold = self.fold()
        leaky = {**fold, "test": fold["train"][:5]}
        with self.assertRaises(smc.ScopeError) as e:
            smc.draw_training(leaky, 30, None, 3)
        self.assertIn("reaches into the fold's test isolates", str(e.exception))

    def test_a_draw_is_sorted_and_without_replacement(self):
        drawn = smc.draw_training(self.fold(), 25, 10, 7)
        ids = [e["isolate_id"] for e in drawn]
        self.assertEqual(ids, sorted(ids))
        self.assertEqual(len(ids), len(set(ids)))


class ReportHelperTests(unittest.TestCase):
    def test_quantiles_of_an_empty_list_say_nothing(self):
        self.assertEqual(smc.quantiles([]), {"median": None, "p05": None, "p95": None, "n": 0})
        q = smc.quantiles([0.1, 0.2, 0.3])
        self.assertEqual((q["median"], q["n"]), (0.2, 3))

    def test_fnum_rounds_and_keeps_a_missing_value_missing(self):
        self.assertEqual(smc.fnum(None), NA)
        self.assertEqual(smc.fnum(NA), NA)
        self.assertEqual(smc.fnum(""), NA)
        self.assertEqual(smc.fnum(0.1234567), 0.123457)

    def test_check_published_stops_on_a_difference_only(self):
        smc.check_published("t", "AUROC", None, 0.5)
        smc.check_published("t", "AUROC", 0.5, NA)
        smc.check_published("t", "AUROC", 0.5, 0.5 + smc.ROUNDING / 2)
        with self.assertRaises(smc.UpstreamError) as e:
            smc.check_published("task1", "AUROC", 0.5, 0.6)
        self.assertIn("task1", str(e.exception))

    def test_auroc_needs_every_probability(self):
        rows = endpoints(1, 3, 3)
        probs = {r["isolate_id"]: 0.9 if r["phenotype"] == "R" else 0.1 for r in rows}
        self.assertEqual(smc.auroc_on(rows, probs), 1.0)
        self.assertIsNone(smc.auroc_on(rows, {}))

    def test_published_reads_the_frozen_drop_table(self):
        drops = {("amp", "country", "AU"): {"AUROC_holdout": "0.8"}}
        self.assertEqual(smc.published(drops, "amp", "country", "AU"), {"AUROC_holdout": "0.8"})
        self.assertEqual(smc.published(drops, "amp", "country", "NZ"), {})

    def test_read_fit_returns_nothing_for_a_control_not_fitted(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertIsNone(smc.read_fit(Path(tmp), "x"))
            gb.write_tsv(Path(tmp) / "x.tsv", ("isolate_id", "predicted_probability"),
                         [{"isolate_id": "A", "predicted_probability": "0.25"}])
            self.assertEqual(smc.read_fit(Path(tmp), "x"), {"A": 0.25})

    def test_control_predictions_drop_a_draw_with_a_missing_fold(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            folds = {"amp": {"fold1": None, "fold2": None}}
            for index in (0, 1):
                for fold in ("fold1", "fold2"):
                    if index == 1 and fold == "fold2":
                        continue
                    gb.write_tsv(d / f"{smc.control_id('size_only', 'amp', 5, None, fold, index)}.tsv",
                                 ("isolate_id", "predicted_probability"),
                                 [{"isolate_id": f"{fold}A", "predicted_probability": "0.5"}])
            out = smc.control_predictions(d, folds, "size_only", "amp", 5, None, 2)
            self.assertEqual(len(out), 1)
            self.assertEqual(sorted(out[0]), ["fold1A", "fold2A"])

    def test_the_gap_row_reports_the_matched_and_residual_gap(self):
        test = endpoints(1, 5, 5)
        scope = {"n_train": 50, "train_R": 20, "comparator_n_train_min": 90, "size_deficit": 40}
        row = smc.gap_row("fold", "size_only", "amp", "country", "AU", test, scope, 0.90, 0.70,
                          [0.80, 0.82, 0.84], {"delta_AUROC_ci_lower": "0.05"}, 3)
        self.assertEqual(row["status"], "complete")
        self.assertAlmostEqual(float(row["holdout_gap"]), 0.20)
        self.assertAlmostEqual(float(row["matched_gap_median"]), 0.08)
        self.assertAlmostEqual(float(row["residual_gap"]), 0.12)
        self.assertAlmostEqual(float(row["size_share"]), 0.08 / 0.20)
        self.assertEqual(row["draws"], 3)

    def test_a_gap_row_without_a_published_interval_above_zero_has_no_size_share(self):
        test = endpoints(1, 5, 5)
        row = smc.gap_row("fold", "size_only", "amp", "country", "AU", test, {}, 0.9, 0.7, [0.8],
                          {"delta_AUROC_ci_lower": "-0.01"}, 1)
        self.assertEqual(row["size_share"], NA)

    def test_a_gap_row_with_fewer_draws_than_asked_for_is_incomplete(self):
        test = endpoints(1, 5, 5)
        base = ("fold", "size_only", "amp", "country", "AU", test, {})
        self.assertEqual(smc.gap_row(*base, 0.9, 0.7, [0.8], {}, 3)["status"], "incomplete")
        self.assertEqual(smc.gap_row(*base, 0.9, 0.7, [], {}, 3)["status"], "not_run")
        self.assertEqual(smc.gap_row(*base, 0.9, 0.7, [], {}, 3)["matched_gap_median"], NA)

    def test_a_status_override_wins(self):
        test = endpoints(1, 5, 5)
        row = smc.gap_row("fold", "size_and_balance", "amp", "country", "AU", test,
                          {"status_override": "balance_not_available"}, 0.9, 0.7, [], {}, 3)
        self.assertEqual(row["status"], "balance_not_available")

    def test_the_packing_rate_adds_a_tenth(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "pilot.json"
            gb.write_json(path, {"fits": [{"peak_rss_bytes": 1000, "n_train": 10},
                                          {"peak_rss_bytes": 3000, "n_train": 10}]})
            self.assertAlmostEqual(smc.packing_rate({"upstream": {"fit_pilot": str(path)}}), 330.0)


# ------------------------------------------------------------ end-to-end on the synthetic study

class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study. The frozen design asks for 20 draws of each control;
    this study is run with 2, which is the smallest number that still gives a median and an interval, so that
    the fits stay in the seconds a test may take. Nothing else in the design is changed."""

    DRAWS = 2

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_decomposition_study()
        root = cls.root = study.root
        cls.bench, cls.dec = study.study.out, study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        cls.representation = root / "representation"
        (cls.representation / "pilot").mkdir(parents=True, exist_ok=True)
        gb.write_json(cls.representation / "pilot" / "fit_pilot_scaled_200.json",
                      {"fits": [{"peak_rss_bytes": 20 * 2 ** 20, "n_train": 50}]})
        cls.upstream_files = dict(smc.UPSTREAM_FILES)
        smc.UPSTREAM_FILES["generalisation_config"] = str(study.study.config_path)
        cls.outdir = root / "size_matched"
        cls.frozen_path = root / "size_matched_frozen.json"
        cls.config_path = root / "size_matched.json"
        cls.common = ["--benchmark", str(cls.bench), "--decomposition", str(cls.dec),
                      "--representation", str(cls.representation), "--population", str(cls.population),
                      "--baseline", str(cls.baseline), "--outdir", str(cls.outdir)]
        cls.codes = {}
        with patch("sys.stdout"):
            # freeze writes the design as it stands; the run below reads a copy with fewer draws
            cls.codes["freeze"] = smc.main(["freeze", "--config", str(cls.frozen_path), *cls.common])
            config = json.loads(cls.frozen_path.read_text(encoding="utf-8"))
            config["draws"]["count"] = cls.DRAWS
            gb.write_json(cls.config_path, config)
            run = ["--config", str(cls.config_path), *cls.common]
            cls.codes["check"] = smc.main(["check", *run])
            cls.codes["plan"] = smc.main(["plan", *run])
            cls.codes["run"] = smc.main(["run", *run])
            cls.codes["report"] = smc.main(["report", *run])
        cls.config = smc.load_config(cls.config_path)

    @classmethod
    def tearDownClass(cls):
        smc.UPSTREAM_FILES.clear()
        smc.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def read(self, key):
        return pop.read_tsv(smc.paths(self.outdir)[key])

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_freezing_over_a_different_design_is_refused(self):
        kept = self.frozen_path.read_text(encoding="utf-8")
        config = json.loads(kept)
        config["draws"]["count"] = 5
        gb.write_json(self.frozen_path, config)
        try:
            with self.assertRaises(ValueError) as e:
                with patch("sys.stdout"):
                    smc.main(["freeze", "--config", str(self.frozen_path), *self.common])
            self.assertIn("already exists and differs", str(e.exception))
        finally:
            self.frozen_path.write_text(kept, encoding="utf-8")

    def test_the_manifest_records_the_holdout_scope_and_the_comparator(self):
        manifest = json.loads(smc.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        self.assertEqual(manifest["tasks"], len(self.read("scope")))
        self.assertTrue(set(manifest["tasks_by_strategy"]) <= set(smc.HOLDOUTS))
        self.assertTrue(all(n == 5 for n in manifest["comparator_folds"].values()))
        self.assertLessEqual(manifest["n_train_min"], manifest["n_train_max"])

    def test_the_plan_separates_the_deficient_tasks_from_the_rest(self):
        scope = self.read("scope")
        by_status = Counter(r["status"] for r in scope)
        self.assertTrue(by_status["deficient"])
        self.assertTrue(by_status["no_size_deficit"])
        for row in scope:
            deficit = int(row["size_deficit"])
            self.assertEqual(deficit > 0, row["status"] == "deficient")
            self.assertEqual(int(row["n_train"]), int(row["train_R"]) + int(row["train_S"]))
            if row["status"] == "no_size_deficit":
                self.assertEqual((row["size_only"], row["size_and_balance"]), ("no", "no"))

    def test_the_targets_are_the_fits_the_plan_asks_for(self):
        targets = self.read("targets")
        self.assertEqual({r["variant"] for r in targets}, set(smc.VARIANTS))
        for row in targets:
            self.assertEqual(int(row["fits"]), int(row["folds"]) * int(row["draws"]))
            self.assertEqual(int(row["draws"]), self.DRAWS)
            if row["variant"] == "size_only":
                self.assertEqual(row["train_R"], NA)
            else:
                self.assertNotEqual(row["train_R"], NA)

    def test_every_control_fit_ran_on_its_target_counts(self):
        record = json.loads(smc.paths(self.outdir)["run_record"].read_text(encoding="utf-8"))
        targets = self.read("targets")
        self.assertEqual(record["failed"], 0)
        self.assertEqual(record["completed"], sum(int(r["fits"]) for r in targets))
        want = {(r["variant"], r["antimicrobial"], int(r["n_train"])): r for r in targets}
        for name, fit in record["per_fit"].items():
            variant, drug, n, _r, _fold, _draw = name.split("__")
            self.assertEqual(fit["status"], "success")
            self.assertEqual(fit["n_train"], int(n[1:]))
            self.assertIn((variant, drug, int(n[1:])), want)

    def test_a_balanced_control_carries_the_target_resistant_count(self):
        record = json.loads(smc.paths(self.outdir)["run_record"].read_text(encoding="utf-8"))
        balanced = {k: v for k, v in record["per_fit"].items() if k.startswith("size_and_balance__")}
        self.assertTrue(balanced)
        for name, fit in balanced.items():
            self.assertEqual(fit["train_R"], int(name.split("__")[3][1:]))

    def test_the_same_target_is_drawn_the_same_way_every_time(self):
        _, tasks, _ = smc.load_benchmark(self.config, self.bench, self.population, self.baseline)
        first = smc.control_tasks(self.config, self.outdir, tasks)
        second = smc.control_tasks(self.config, self.outdir, tasks)
        self.assertEqual([[e["isolate_id"] for e in t["train"]] for t in first],
                         [[e["isolate_id"] for e in t["train"]] for t in second])
        self.assertEqual({t["task_id"] for t in first}, {t["task_id"] for t in second})

    def test_a_target_the_plan_and_the_config_disagree_on_is_refused(self):
        _, tasks, _ = smc.load_benchmark(self.config, self.bench, self.population, self.baseline)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            rows = self.read("targets")
            rows[0]["n_train"] = "100000"
            gb.write_tsv(smc.paths(out)["targets"], smc.TARGET_FIELDS, rows)
            with self.assertRaises(smc.ScopeError) as e:
                smc.control_tasks(self.config, out, tasks)
            self.assertIn("cannot supply the target counts", str(e.exception))

    def test_a_comparator_with_another_number_of_folds_is_refused(self):
        _, tasks, _ = smc.load_benchmark(self.config, self.bench, self.population, self.baseline)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            rows = self.read("targets")
            for row in rows:
                row["folds"] = "4"
            gb.write_tsv(smc.paths(out)["targets"], smc.TARGET_FIELDS, rows)
            with self.assertRaises(smc.ScopeError) as e:
                smc.control_tasks(self.config, out, tasks)
            self.assertIn("folds", str(e.exception))

    def test_the_report_reproduces_the_published_aurocs_and_adds_the_matched_gap(self):
        rows = self.read("matched_gap")
        levels = Counter(r["level"] for r in rows)
        self.assertTrue(levels["fold"] and levels["pooled"])
        folds = [r for r in rows if r["level"] == "fold" and r["variant"] == "size_only"]
        self.assertEqual(len(folds), len(self.read("scope")))
        self.assertTrue(all(r["status"] in self.config["statuses"] for r in folds))
        complete = [r for r in folds if r["status"] == "complete"]
        self.assertTrue(complete)
        for r in complete:
            self.assertEqual(int(r["draws"]), self.DRAWS)
            self.assertAlmostEqual(float(r["holdout_gap"]),
                                   float(r["AUROC_random"]) - float(r["AUROC_holdout"]), places=5)
            self.assertAlmostEqual(float(r["residual_gap"]),
                                   float(r["holdout_gap"]) - float(r["matched_gap_median"]), places=5)

    def test_a_task_with_no_deficit_has_a_matched_gap_of_zero(self):
        rows = [r for r in self.read("matched_gap")
                if r["level"] == "fold" and r["status"] == "no_size_deficit"]
        self.assertTrue(rows)
        for r in rows:
            self.assertEqual(float(r["matched_gap_median"]), 0.0)
            self.assertEqual(float(r["residual_gap"]), float(r["holdout_gap"]))

    def test_the_correlations_are_recomputed_on_the_residual_gap(self):
        rows = self.read("correlations")
        self.assertEqual([r["variable"] for r in rows], self.config["correlations"]["against"])
        self.assertTrue(all(r["variant"] == "size_only" for r in rows))
        summary = json.loads(smc.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(summary["explain_pairs"]["pairs"],
                         len(ed.read_tsv(self.dec / "explain_generalisation_drop.tsv")))
        self.assertTrue(summary["by_status"])
        self.assertEqual(summary["tasks"], len(self.read("scope")))

    def test_a_published_auroc_that_does_not_reproduce_stops_the_report(self):
        path = self.bench / "generalisation_drop.tsv"
        kept = path.read_bytes()
        rows = pop.read_tsv(path)
        for r in rows:
            if r["cohort"] == smc.COHORT and r["comparator"] == "random":
                r["AUROC_holdout"] = "0.123456"
        gb.write_tsv(path, tuple(rows[0]), rows)
        try:
            with self.assertRaises(smc.UpstreamError) as e:
                smc.stage_report(self.config, self.outdir, self.bench, self.dec, self.population,
                                 self.baseline)
            self.assertIn("AUROC_holdout", str(e.exception))
        finally:
            path.write_bytes(kept)

    def test_the_run_can_be_limited_to_one_variant(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            p = smc.paths(out)
            gb.write_tsv(p["scope"], smc.SCOPE_FIELDS, self.read("scope"))
            gb.write_tsv(p["targets"], smc.TARGET_FIELDS, self.read("targets"))
            with patch("sys.stdout"):
                out_json = smc.stage_run(self.config, self.config_path, out, self.bench, self.population,
                                         self.baseline, 1, "size_only", None, 3, None)
            self.assertEqual(out_json["control_fits"], 3)
            self.assertEqual(out_json["completed"], 3)
            record = json.loads((out / "run_record_size_only.json").read_text(encoding="utf-8"))
            self.assertEqual(record["variant"], "size_only")
            self.assertTrue(all(k.startswith("size_only__") for k in record["per_fit"]))

    def test_a_memory_capped_run_uses_the_packed_runner(self):
        calls = {}

        def fake(tasks, matrix_dir, outdir, config, workers, cap, rate, only):
            calls.update({"n": len(tasks), "cap": cap, "rate": rate})
            return Counter({"success": len(tasks)})

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            p = smc.paths(out)
            gb.write_tsv(p["scope"], smc.SCOPE_FIELDS, self.read("scope"))
            gb.write_tsv(p["targets"], smc.TARGET_FIELDS, self.read("targets"))
            with patch.object(smc.rs, "run_tasks_packed", fake), patch("sys.stdout"):
                smc.stage_run(self.config, self.config_path, out, self.bench, self.population,
                              self.baseline, 2, None, None, 4, 8.0)
            self.assertEqual(calls["n"], 4)
            self.assertAlmostEqual(calls["cap"], 0.75 * 8.0 * 2 ** 30)
            self.assertAlmostEqual(calls["rate"], 1.1 * 20 * 2 ** 20 / 50)

    def test_a_control_not_run_is_counted_rather_than_assumed(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            p = smc.paths(out)
            gb.write_tsv(p["scope"], smc.SCOPE_FIELDS, self.read("scope"))
            gb.write_tsv(p["targets"], smc.TARGET_FIELDS, self.read("targets"))
            record = smc.run_record(self.config, self.config_path, out, [{"task_id": "nope"}], self.bench)
            self.assertEqual(record["counts"], {"not_run": 1})
            self.assertEqual(record["completed"], 0)

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "pilot").mkdir()
            gb.write_json(Path(tmp) / "pilot" / "fit_pilot_scaled_200.json", {"fits": []})
            with self.assertRaises(smc.UpstreamError) as e:
                smc.check_upstream(self.config, self.bench, self.dec, Path(tmp))
            self.assertIn("fit_pilot_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(smc.UpstreamError) as e:
                smc.upstream_block(self.bench, self.dec, Path(tmp))
            self.assertIn("fit_pilot", str(e.exception))

    def test_the_manifest_is_read_against_the_config_it_was_written_for(self):
        p = smc.paths(self.outdir)
        smc.read_manifest(p, self.config_path)
        with tempfile.TemporaryDirectory() as tmp:
            other = Path(tmp) / "other.json"
            other.write_text('{"x": 1}', encoding="utf-8")
            with self.assertRaises(ValueError) as e:
                smc.read_manifest(p, other)
            self.assertIn("changed after check", str(e.exception))

    def test_the_stages_that_need_the_builds_say_so(self):
        with patch("sys.stderr"):
            for command in ("check", "plan", "run", "report"):
                with self.assertRaises(SystemExit):
                    smc.main([command, "--config", str(self.config_path), "--benchmark", str(self.bench),
                              "--decomposition", str(self.dec), "--representation", str(self.representation),
                              "--outdir", str(self.outdir)])

    def test_the_frozen_predictions_are_read_for_the_common_cohort(self):
        preds = smc.read_predictions(self.bench / "predictions.tsv.gz")
        self.assertTrue(any(len(k) == 3 and k[2] == "random" for k in preds))
        self.assertTrue(any(len(k) == 4 and k[2] in smc.HOLDOUTS for k in preds))
        self.assertTrue(all(k[0] == smc.COHORT for k in preds))


if __name__ == "__main__":
    unittest.main()
