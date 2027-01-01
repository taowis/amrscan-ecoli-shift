"""Offline tests for the transductive filter check (synthetic tasks, and the study for the stages)."""

from collections import Counter
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
sys.path.insert(0, str(ROOT / "tests"))
spec = importlib.util.spec_from_file_location("transductive_filter_check",
                                              ROOT / "bin/transductive_filter_check.py")
tfc = importlib.util.module_from_spec(spec)
sys.modules["transductive_filter_check"] = tfc
spec.loader.exec_module(tfc)
gb, ed, pop = tfc.gb, tfc.ed, tfc.pop
NA = tfc.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def rows_for(start, n, drug="ampicillin"):
    return [{"isolate_id": f"PDT{start + k:09d}.1", "antimicrobial": drug,
             "phenotype": "R" if k % 2 == 0 else "S", "split_unit": f"u{start + k}"} for k in range(n)]


def task(drug, strategy, fold, train, test):
    return gb.make_task(tfc.COHORT, drug, strategy, fold, train, test)


def comparison_row(level, drug, strategy, published, rebuilt, fold="all", n=40, n_r=20):
    return {"level": level, "antimicrobial": drug, "split_strategy": strategy, "fold_or_holdout_id": fold,
            "N": n, "N_R": n_r, "published_auroc": published, "rebuilt_auroc": rebuilt}


class ConfigTests(unittest.TestCase):
    def test_design_removes_both_cohort_wide_steps(self):
        d = tfc.design()
        self.assertEqual(d["matrix"]["min_present"], 0)
        self.assertEqual(d["matrix"]["min_absent"], 0)
        self.assertFalse(d["matrix"]["deduplicate_identical_columns"])
        self.assertEqual(tuple(d["scope"]["strategies"]), tfc.STRATEGIES)
        self.assertEqual(d["features"]["scaled"], 200)
        self.assertEqual(d["pilot"]["fits"], 4)
        self.assertTrue(d["decision_record"].endswith("0016-ecoli-transductive-filter-check.md"))

    def write_config(self, tmp, **changes):
        config = {**tfc.design(), "upstream": {}}
        for key, value in changes.items():
            if value is None:
                config.pop(key)
            else:
                config[key] = value
        path = Path(tmp) / "config.json"
        gb.write_json(path, config)
        return path

    def test_the_frozen_config_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(tfc.load_config(self.write_config(tmp))["config_version"], tfc.CONFIG_VERSION)

    def test_a_config_missing_a_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                tfc.load_config(self.write_config(tmp, matrix=None))
            self.assertIn("matrix", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                tfc.load_config(self.write_config(tmp, config_version="2.0.0"))
            self.assertIn(tfc.ANALYSIS_VERSION, str(e.exception))

    def test_a_config_with_another_scope_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                tfc.load_config(self.write_config(tmp, scope={"cohort": "maximal",
                                                              "strategies": list(tfc.STRATEGIES)}))
            self.assertIn("scope is not the frozen one", str(e.exception))

    def test_a_config_that_keeps_a_cohort_wide_step_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            for change in ({"min_present": 5}, {"min_absent": 5}, {"deduplicate_identical_columns": True}):
                matrix = {**tfc.design()["matrix"], **change}
                with self.assertRaises(ValueError) as e:
                    tfc.load_config(self.write_config(tmp, matrix=matrix))
                self.assertIn("cohort-wide feature steps", str(e.exception))

    def test_a_config_at_another_density_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                tfc.load_config(self.write_config(tmp, features={**tfc.design()["features"], "scaled": 20}))
            self.assertIn("published density", str(e.exception))

    def test_paths_sit_under_the_outdir(self):
        p = tfc.paths(Path("/tmp/out"))
        for key in ("manifest", "scope", "matrix", "pilot", "fits", "run_record", "comparison", "summary"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))

    def test_resolve_leaves_an_absolute_path_alone(self):
        self.assertEqual(tfc.resolve("/tmp/x"), Path("/tmp/x"))
        self.assertEqual(tfc.resolve("bin"), ROOT / "bin")


class HelperTests(unittest.TestCase):
    def test_fnum_and_check_published(self):
        self.assertEqual(tfc.fnum(None), NA)
        self.assertEqual(tfc.fnum(0.1234567), 0.123457)
        tfc.check_published("t", "AUROC", None, 0.5)
        tfc.check_published("t", "AUROC", 0.5, NA)
        tfc.check_published("t", "AUROC", 0.5, 0.5 + tfc.ROUNDING / 2)
        with self.assertRaises(tfc.UpstreamError) as e:
            tfc.check_published("task1", "AUROC", 0.5, 0.9)
        self.assertIn("task1", str(e.exception))

    def test_auroc_needs_both_classes_and_every_probability(self):
        rows = rows_for(1, 6)
        probs = {r["isolate_id"]: 0.9 if r["phenotype"] == "R" else 0.1 for r in rows}
        self.assertEqual(tfc.auroc_on(rows, probs), 1.0)
        self.assertIsNone(tfc.auroc_on([], probs))
        self.assertIsNone(tfc.auroc_on(rows, {}))
        self.assertIsNone(tfc.auroc_on([r for r in rows if r["phenotype"] == "R"], probs))

    def test_read_fit_predictions_returns_nothing_for_a_task_not_fitted(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(tfc.read_fit_predictions(Path(tmp), "x"), {})
            gb.write_tsv(Path(tmp) / "x.tsv", ("isolate_id", "predicted_probability"),
                         [{"isolate_id": "A", "predicted_probability": "0.75"}])
            self.assertEqual(tfc.read_fit_predictions(Path(tmp), "x"), {"A": 0.75})

    def test_frozen_predictions_keeps_the_common_cohort_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predictions.tsv.gz"
            fields = ("cohort", "antimicrobial", "split_strategy", "fold_or_holdout_id", "isolate_id",
                      *ed.PRED_KEEP)
            with gzip.open(path, "wt", newline="") as h:
                h.write("\t".join(fields) + "\n")
                h.write("\t".join(("common", "amp", "lineage", "ST1", "A", "0.8", "R", "yes", "yes",
                                   "yes", "yes", "no")) + "\n")
                h.write("\t".join(("maximal", "amp", "lineage", "ST1", "B", "0.2", "S", "yes", "yes",
                                   "yes", "yes", "no")) + "\n")
            out = tfc.frozen_predictions(path)
            self.assertEqual(out, {("amp", "lineage", "ST1"): {"A": 0.8}})

    def test_read_manifest_refuses_a_config_changed_after_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            out, config_path = Path(tmp) / "out", Path(tmp) / "config.json"
            out.mkdir()
            config_path.write_text("{}", encoding="utf-8")
            gb.write_json(tfc.paths(out)["manifest"], {"config_sha256": sha(config_path)})
            tfc.read_manifest(tfc.paths(out), config_path)
            config_path.write_text('{"x": 1}', encoding="utf-8")
            with self.assertRaises(ValueError):
                tfc.read_manifest(tfc.paths(out), config_path)

    def test_packing_rate_adds_a_tenth(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            (out / "pilot").mkdir(parents=True)
            gb.write_json(out / "pilot" / "fit_pilot.json", {"bytes_per_train": 1000})
            self.assertAlmostEqual(tfc.packing_rate(out), 1100.0)

    def test_quantiles_of_an_empty_list_is_empty(self):
        self.assertEqual(tfc.quantiles([]), {})
        q = tfc.quantiles([-0.3, 0.0, 0.1])
        self.assertEqual(q["n"], 3)
        self.assertEqual(q["median"], 0.0)
        self.assertEqual(q["max_abs"], 0.3)

    def test_pilot_tasks_span_the_training_sizes(self):
        tasks = [task("amp", "random", f"f{i}", rows_for(1, 2 * (i + 1)), rows_for(100, 4))
                 for i in range(10)]
        picked = tfc.pilot_tasks(tasks, 4)
        self.assertEqual([len(t["train"]) for t in picked], [2, 8, 14, 20])
        self.assertEqual(len(tfc.pilot_tasks(tasks, 20)), 10)

    def test_pilot_tasks_do_not_repeat_a_task(self):
        tasks = [task("amp", "random", f"f{i}", rows_for(1, 4), rows_for(100, 4)) for i in range(3)]
        picked = tfc.pilot_tasks(tasks, 2)
        self.assertEqual(len({t["task_id"] for t in picked}), len(picked))

    def test_scope_tasks_keeps_the_common_cohort_in_order(self):
        tasks = [task("amp", "lineage", "ST2", rows_for(1, 4), rows_for(50, 4)),
                 {**task("amp", "random", "f1", rows_for(1, 4), rows_for(50, 4)), "cohort": "maximal"},
                 {**task("amp", "season", "x", rows_for(1, 4), rows_for(50, 4)), "strategy": "season"}]
        self.assertEqual([t["strategy"] for t in tfc.scope_tasks(tasks)], ["lineage"])


class ScopeRowTests(unittest.TestCase):
    def frozen(self, tmp, t, **changes):
        d = Path(tmp) / "tasks"
        d.mkdir(parents=True, exist_ok=True)
        record = {"status": "success", "split_sha256": gb.task_digest(t), "features_used": 30, "C": 0.1,
                  "nonzero_coefficients": 5, **changes}
        gb.write_json(d / f"{t['task_id']}.json", record)
        return Path(tmp)

    def test_a_row_carries_the_frozen_fit(self):
        t = task("amp", "lineage", "ST2", rows_for(1, 6), rows_for(50, 4))
        with tempfile.TemporaryDirectory() as tmp:
            bench = self.frozen(tmp, t)
            row = tfc.scope_rows([t], bench)[0]
            self.assertEqual((row["n_train"], row["train_R"], row["n_test"]), (6, 3, 4))
            self.assertEqual((row["published_features_used"], row["published_C"], row["published_nonzero"]),
                             (30, 0.1, 5))

    def test_a_task_without_a_successful_frozen_fit_is_refused(self):
        t = task("amp", "lineage", "ST2", rows_for(1, 6), rows_for(50, 4))
        with tempfile.TemporaryDirectory() as tmp:
            bench = self.frozen(tmp, t, status="failed")
            with self.assertRaises(tfc.ScopeError) as e:
                tfc.scope_rows([t], bench)
            self.assertIn("no successful frozen fit", str(e.exception))

    def test_a_frozen_fit_of_another_split_is_refused(self):
        t = task("amp", "lineage", "ST2", rows_for(1, 6), rows_for(50, 4))
        with tempfile.TemporaryDirectory() as tmp:
            bench = self.frozen(tmp, t, split_sha256="0" * 64)
            with self.assertRaises(tfc.ScopeError) as e:
                tfc.scope_rows([t], bench)
            self.assertIn("split hash differs", str(e.exception))

    def test_a_task_with_no_frozen_record_at_all_is_refused(self):
        t = task("amp", "lineage", "ST2", rows_for(1, 6), rows_for(50, 4))
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(tfc.ScopeError):
                tfc.scope_rows([t], Path(tmp))


class GapRowTests(unittest.TestCase):
    def test_the_gap_is_the_random_auroc_less_the_holdout_one_under_each_matrix(self):
        pooled = [comparison_row("pooled", "amp", "random", 0.95, 0.94),
                  comparison_row("pooled", "amp", "lineage", 0.90, 0.80)]
        rows = tfc.gap_rows(pooled)
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual(r["split_strategy"], "lineage")
        self.assertAlmostEqual(float(r["published_auroc"]), 0.05)
        self.assertAlmostEqual(float(r["rebuilt_auroc"]), 0.14)
        self.assertAlmostEqual(float(r["delta_auroc"]), 0.09)

    def test_without_a_random_row_there_is_no_gap(self):
        self.assertEqual(tfc.gap_rows([comparison_row("pooled", "amp", "lineage", 0.9, 0.8)]), [])

    def test_a_missing_auroc_leaves_the_gap_blank(self):
        pooled = [comparison_row("pooled", "amp", "random", 0.95, NA),
                  comparison_row("pooled", "amp", "lineage", 0.90, 0.80)]
        r = tfc.gap_rows(pooled)[0]
        self.assertAlmostEqual(float(r["published_auroc"]), 0.05)
        self.assertEqual(r["rebuilt_auroc"], NA)
        self.assertEqual(r["delta_auroc"], NA)

    def test_a_random_only_study_has_no_gap_rows(self):
        self.assertEqual(tfc.gap_rows([comparison_row("pooled", "amp", "random", 0.9, 0.9)]), [])


# ------------------------------------------------------------ end-to-end on the synthetic study

def stub_packed_runner(tasks, matrix_dir, outdir, config, workers, cap, rate, only=None):
    """Stand-in for the packed runner, which fits in child processes; here the fits run in this process.

    The packed runner is the representation stage's and is tested there; what matters to this stage is
    that the checkpoint it leaves carries the fit's own peak memory.
    """
    counts = gb.run_tasks(tasks, matrix_dir, outdir, config, 1, only)
    taskdir = Path(outdir) / "tasks"
    for path in taskdir.glob("*.json"):
        state = json.loads(path.read_text(encoding="utf-8"))
        state.setdefault("max_rss_bytes", 64 * 2 ** 20)
        gb.write_json(path, state)
    return counts


class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study: the matrix rebuilt without either cohort-wide
    step, every task refitted on it, and the published fold and pooled AUROCs reproduced as the gate."""

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_benchmark_study()
        root = cls.root = study.root
        cls.bench = study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        pilot = root / "representation" / "pilot"
        pilot.mkdir(parents=True)
        gb.write_json(pilot / "fit_pilot_scaled_200.json",
                      {"fits": [{"peak_rss_bytes": 20 * 2 ** 20, "n_train": 50}]})
        cls.representation = root / "representation"
        cls.outdir = root / "transductive"
        cls.config_path = root / "transductive.json"
        cls.upstream_files = dict(tfc.UPSTREAM_FILES)
        tfc.UPSTREAM_FILES["generalisation_config"] = str(study.config_path)
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--benchmark", str(cls.bench), "--representation", str(cls.representation),
                      "--population", str(cls.population), "--baseline", str(cls.baseline)]
        cls.codes = {}
        with patch("sys.stdout"):
            cls.codes["freeze"] = tfc.main(["freeze", *cls.common])
            cls.codes["freeze_again"] = tfc.main(["freeze", *cls.common])
            cls.codes["check"] = tfc.main(["check", *cls.common])
            cls.codes["matrix"] = tfc.main(["matrix", *cls.common])
            with patch.object(tfc.rs, "run_tasks_packed", stub_packed_runner):
                cls.codes["pilot"] = tfc.main(["pilot", *cls.common])
            cls.codes["run"] = tfc.main(["run", *cls.common])
            cls.codes["report"] = tfc.main(["report", *cls.common])
        cls.config = tfc.load_config(cls.config_path)

    @classmethod
    def tearDownClass(cls):
        tfc.UPSTREAM_FILES.clear()
        tfc.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_freezing_twice_over_a_different_config_is_refused(self):
        kept = self.config_path.read_text(encoding="utf-8")
        config = json.loads(kept)
        config["pilot"]["fits"] = 9
        gb.write_json(self.config_path, config)
        try:
            with self.assertRaises(ValueError) as e:
                with patch("sys.stdout"):
                    tfc.main(["freeze", *self.common])
            self.assertIn("already exists and differs", str(e.exception))
        finally:
            self.config_path.write_text(kept, encoding="utf-8")

    def test_the_manifest_records_the_published_matrix_and_the_scope(self):
        manifest = json.loads(tfc.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        published = json.loads((self.bench / "matrix" / "feature_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["published_matrix"]["observed_features"], published["observed_features"])
        rows = pop.read_tsv(tfc.paths(self.outdir)["scope"])
        self.assertEqual(manifest["tasks"], len(rows))
        self.assertEqual(manifest["n_train_min"], min(int(r["n_train"]) for r in rows))

    def test_the_rebuilt_matrix_keeps_every_observed_feature_unmerged(self):
        built = json.loads((tfc.paths(self.outdir)["matrix"] /
                            "feature_manifest.json").read_text(encoding="utf-8"))
        published = json.loads((self.bench / "matrix" / "feature_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(built["rows"], published["rows"])
        self.assertEqual(built["observed_features"], published["observed_features"])
        self.assertEqual(built["kept_features"], published["observed_features"])
        self.assertEqual(built["patterns"], built["kept_features"])
        self.assertGreater(built["kept_features"], published["kept_features"])
        self.assertFalse(built["deduplicated"])

    def test_the_matrix_stage_refuses_a_matrix_that_pruned_or_merged(self):
        """Built into its own directory, so the matrix the other tests read is left alone."""
        config = json.loads(json.dumps(self.config))
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            gb.write_json(tfc.paths(out)["manifest"], {"config_sha256": sha(self.config_path)})
            # in this study every feature is present in at least five rows, so the absence rule is what prunes
            config["matrix"]["min_absent"] = 5
            with self.assertRaises(tfc.ScopeError) as e:
                tfc.stage_matrix(config, self.config_path, out, self.bench)
            self.assertIn("pruned", str(e.exception))
            config["matrix"].update({"min_absent": 0, "deduplicate_identical_columns": True})
            with self.assertRaises(tfc.ScopeError) as e:
                tfc.stage_matrix(config, self.config_path, out, self.bench)
            self.assertIn("merged", str(e.exception))

    def test_the_pilot_measures_memory_per_training_isolate(self):
        record = json.loads((tfc.paths(self.outdir)["pilot"] / "fit_pilot.json").read_text(encoding="utf-8"))
        self.assertEqual(len(record["fits"]), self.config["pilot"]["fits"])
        self.assertTrue(all(f["peak_rss_bytes"] for f in record["fits"]))
        self.assertAlmostEqual(record["bytes_per_train"],
                               max(f["bytes_per_train"] for f in record["fits"]))

    def test_the_pilot_repeats_a_fit_whose_checkpoint_has_no_memory_figure(self):
        taskdir = tfc.paths(self.outdir)["pilot"] / "tasks"
        victim = sorted(taskdir.glob("*.json"))[0]
        kept = victim.read_text(encoding="utf-8")
        state = json.loads(kept)
        state.pop("max_rss_bytes", None)
        gb.write_json(victim, state)
        try:
            with patch.object(tfc.rs, "run_tasks_packed", stub_packed_runner), patch("sys.stdout"):
                tfc.stage_pilot(self.config, self.config_path, self.outdir, self.bench, self.population,
                                self.baseline)
            self.assertIn("max_rss_bytes", json.loads(victim.read_text(encoding="utf-8")))
        finally:
            victim.write_text(kept, encoding="utf-8")

    def test_every_task_was_refitted_and_recorded(self):
        record = json.loads(tfc.paths(self.outdir)["run_record"].read_text(encoding="utf-8"))
        scope = pop.read_tsv(tfc.paths(self.outdir)["scope"])
        self.assertEqual(record["failed"], 0)
        self.assertEqual(record["completed"], len(scope))
        self.assertEqual(len(record["per_fit"]), len(scope))
        self.assertEqual(record["task_scope_sha256"], sha(tfc.paths(self.outdir)["scope"]))

    def test_a_task_not_run_is_counted_rather_than_assumed(self):
        scope = [{"task_id": "common__ampicillin__lineage__NOPE"}]
        with patch.object(tfc, "paths", tfc.paths):
            record = tfc.run_record(self.config, self.config_path, self.outdir, scope)
        self.assertEqual(record["counts"], {"not_run": 1})
        # the real record is written again so the other tests keep seeing the full run
        tfc.run_record(self.config, self.config_path, self.outdir,
                       pop.read_tsv(tfc.paths(self.outdir)["scope"]))

    def test_the_report_reproduces_the_published_aurocs_and_compares_the_rebuild(self):
        rows = pop.read_tsv(tfc.paths(self.outdir)["comparison"])
        levels = Counter(r["level"] for r in rows)
        self.assertTrue(levels["fold"] and levels["pooled"] and levels["gap"])
        folds = [r for r in rows if r["level"] == "fold"]
        self.assertTrue(all(r["status"] == "success" for r in folds))
        self.assertTrue(any(float(r["feature_ratio"]) > 1 for r in folds if r["feature_ratio"] != NA))
        summary = json.loads(tfc.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(summary["tasks"], len(folds))
        self.assertEqual(summary["by_status"], {"success": len(folds)})
        self.assertEqual(summary["pooled_rows"], levels["pooled"])
        self.assertEqual(summary["gap_rows"], levels["gap"])
        self.assertLessEqual(summary["same_C"], summary["same_C_of"])

    def test_a_refit_on_another_split_stops_the_report(self):
        taskdir = tfc.paths(self.outdir)["fits"] / "tasks"
        victim = sorted(taskdir.glob("*.json"))[0]
        kept = victim.read_text(encoding="utf-8")
        state = json.loads(kept)
        state["split_sha256"] = "0" * 64
        gb.write_json(victim, state)
        try:
            with self.assertRaises(tfc.ScopeError) as e:
                tfc.stage_report(self.config, self.config_path, self.outdir, self.bench, self.population,
                                 self.baseline)
            self.assertIn("refitted on a different split", str(e.exception))
        finally:
            victim.write_text(kept, encoding="utf-8")

    def test_a_published_fold_auroc_that_does_not_reproduce_stops_the_report(self):
        path = self.bench / "fold_metrics.tsv"
        kept = path.read_bytes()
        rows = pop.read_tsv(path)
        changed = 0
        for r in rows:
            if r["cohort"] == tfc.COHORT and r["AUROC"] not in (NA, ""):
                r["AUROC"] = "0.123456"
                changed += 1
        gb.write_tsv(path, tuple(rows[0]), rows)
        try:
            self.assertTrue(changed)
            with self.assertRaises(tfc.UpstreamError) as e:
                tfc.stage_report(self.config, self.config_path, self.outdir, self.bench, self.population,
                                 self.baseline)
            self.assertIn("fold AUROC", str(e.exception))
        finally:
            path.write_bytes(kept)

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / "pilot").mkdir()
            gb.write_json(Path(tmp) / "pilot" / "fit_pilot_scaled_200.json", {"fits": []})
            with self.assertRaises(tfc.UpstreamError) as e:
                tfc.check_upstream(self.config, self.bench, Path(tmp))
            self.assertIn("fit_pilot_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(tfc.UpstreamError) as e:
                tfc.upstream_block(self.bench, Path(tmp))
            self.assertIn("fit_pilot", str(e.exception))

    def test_the_upstream_block_counts_the_genome_manifest_rows(self):
        block = tfc.upstream_block(self.bench, self.representation)
        rows = len(pop.read_tsv(tfc.resolve(tfc.UPSTREAM_FILES["genome_manifest"])))
        self.assertEqual(block["genome_manifest_rows"], rows)

    def test_the_run_can_be_limited_to_a_few_tasks(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir(parents=True)
            p = tfc.paths(out)
            gb.write_json(p["manifest"], {"config_sha256": sha(self.config_path)})
            gb.write_tsv(p["scope"], tfc.SCOPE_FIELDS, pop.read_tsv(tfc.paths(self.outdir)["scope"]))
            p["matrix"].mkdir(parents=True)
            gb.write_json(p["matrix"] / "feature_manifest.json", {"rows": 150})
            calls = {}

            def fake(tasks, matrix, fits, config, workers, cap, rate, only):
                calls.update({"n": len(tasks), "cap": cap, "rate": rate})
                return Counter({"success": len(tasks)})

            with patch.object(tfc.rs, "run_tasks_packed", fake), \
                    patch.object(tfc, "packing_rate", lambda outdir: 1000.0):
                out_json = tfc.stage_run(self.config, self.config_path, out, self.bench, self.population,
                                         self.baseline, 2, None, 3, 8.0)
            self.assertEqual(calls["n"], 3)
            self.assertAlmostEqual(calls["cap"], 0.75 * 8.0 * 2 ** 30)
            self.assertEqual(out_json["tasks"], 3)


class CommandLineTests(unittest.TestCase):
    def test_the_stages_that_need_the_builds_say_so(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = ["--benchmark", "b", "--outdir", str(Path(tmp) / "o")]
            with patch("sys.stderr"), patch.object(tfc, "load_config", lambda path: tfc.design()), \
                    patch.object(tfc, "check_upstream", lambda *a: {}):
                for command in ("check", "pilot", "run", "report"):
                    with self.assertRaises(SystemExit):
                        tfc.main([command, *base])


if __name__ == "__main__":
    unittest.main()
