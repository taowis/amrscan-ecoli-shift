"""Offline tests for the second and third model family (synthetic gaps, and the study for the stages).

LightGBM is not installed in the test environment, so the gradient-boosted family's fits are stood in for
by a runner that perturbs the refitted L1 predictions. What is tested here is this stage's own work: the
reproduction gate, the per-family tables, the paired contrast and the command line. The fitting itself
belongs to the benchmark and representation modules and is tested there.
"""

from collections import Counter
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
spec = importlib.util.spec_from_file_location("model_family", ROOT / "bin/model_family.py")
mf = importlib.util.module_from_spec(spec)
sys.modules["model_family"] = mf
spec.loader.exec_module(mf)
gb, ls, pop = mf.gb, mf.ls, mf.pop
NA = mf.NA
PUBLISHED_MODEL = json.loads(
    (ROOT / "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json").read_text())["model"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def gap(delta, holdout=0.9, comparator=None, n=40, n_r=20, folds=1):
    if comparator is None:
        comparator = None if delta is None else holdout + delta
    return {"folds": folds, "N": n, "N_R": n_r, "AUROC_holdout": holdout,
            "AUROC_comparator": comparator, "delta_AUROC": delta}


class ConfigTests(unittest.TestCase):
    def test_the_l1_block_is_the_published_one_and_l2_differs_only_in_the_penalty(self):
        blocks = mf.model_blocks(PUBLISHED_MODEL)
        self.assertEqual(tuple(blocks), mf.ARMS)
        self.assertEqual(blocks["l1"]["penalty"], PUBLISHED_MODEL["penalty"])
        self.assertEqual(blocks["l1"]["C_grid"], PUBLISHED_MODEL["C_grid"])
        self.assertEqual(blocks["l2"]["penalty"], "l2")
        self.assertEqual({k: v for k, v in blocks["l2"].items() if k != "penalty"},
                         {k: v for k, v in blocks["l1"].items() if k != "penalty"})

    def test_the_blocks_are_copies_so_editing_one_leaves_the_published_model_alone(self):
        blocks = mf.model_blocks(PUBLISHED_MODEL)
        blocks["l1"]["C_grid"] = [999]
        self.assertNotEqual(PUBLISHED_MODEL["C_grid"], [999])
        self.assertNotEqual(blocks["l2"]["C_grid"], [999])

    def test_the_boosted_block_borrows_the_published_selection_rule(self):
        lgbm = mf.model_blocks(PUBLISHED_MODEL)["lightgbm"]
        self.assertEqual(lgbm["grid_parameter"], "num_leaves")
        self.assertEqual(lgbm["grid"], [7, 31, 127])
        for key in ("threshold", "threshold_policy", "inner_folds", "inner_unit", "selection_metric"):
            self.assertEqual(lgbm[key], PUBLISHED_MODEL[key])
        self.assertEqual(gb.model_grid(lgbm), [7, 31, 127])

    def test_each_family_selects_among_three_values(self):
        for block in mf.model_blocks(PUBLISHED_MODEL).values():
            self.assertEqual(len(gb.model_grid(block)), 3)

    def test_design_pins_the_families_and_the_published_values(self):
        d = mf.design(PUBLISHED_MODEL)
        self.assertEqual(tuple(d["families"]), mf.ARMS)
        self.assertEqual(d["published_correlations"], dict(mf.PUBLISHED_RHO))
        self.assertEqual(d["features"]["scaled"], 200)
        self.assertEqual(tuple(d["scope"]["strategies"]), mf.STRATEGIES)
        self.assertTrue(d["decision_record"].endswith("0018-ecoli-second-model-family.md"))

    def write_config(self, tmp, **changes):
        config = {**mf.design(PUBLISHED_MODEL), "upstream": {}}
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
            self.assertEqual(mf.load_config(self.write_config(tmp))["config_version"], mf.CONFIG_VERSION)

    def test_a_config_missing_a_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, selection=None))
            self.assertIn("selection", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, analysis_version="something_else"))
            self.assertIn(mf.ANALYSIS_VERSION, str(e.exception))

    def test_a_config_with_another_scope_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            scope = {**mf.design(PUBLISHED_MODEL)["scope"], "cohort": "maximal"}
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, scope=scope))
            self.assertIn("scope is not the frozen one", str(e.exception))

    def test_a_config_with_other_families_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, families={"l1": {}}))
            self.assertIn("families are not the frozen ones", str(e.exception))

    def test_a_config_that_does_not_pin_the_published_values_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, published_correlations={}))
            self.assertIn("published correlations", str(e.exception))

    def test_a_config_at_another_density_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            features = {**mf.design(PUBLISHED_MODEL)["features"], "scaled": 50}
            with self.assertRaises(ValueError) as e:
                mf.load_config(self.write_config(tmp, features=features))
            self.assertIn("published density", str(e.exception))

    def test_paths_and_family_paths_sit_under_the_outdir(self):
        p = mf.paths(Path("/tmp/out"))
        self.assertEqual(p["families"], Path("/tmp/out/families"))
        for key in ("manifest", "scope", "pilot", "gaps", "comparison", "correlations", "selection",
                    "contrast", "summary"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))
        self.assertEqual(mf.family_paths(Path("/tmp/out"), "l2")["fits"],
                         Path("/tmp/out/families/l2/fits"))

    def test_the_family_config_only_replaces_the_model_block(self):
        published = {"model": {"penalty": "l1"}, "seeds": {"model": 1}, "endpoints": {"x": 1}}
        config = {"families": mf.model_blocks(PUBLISHED_MODEL)}
        out = mf.family_config(published, config, "l2")
        self.assertEqual(out["model"]["penalty"], "l2")
        self.assertEqual(out["seeds"], published["seeds"])
        self.assertEqual(published["model"], {"penalty": "l1"})


class TableTests(unittest.TestCase):
    def test_scope_rows_count_the_classes_in_task_order(self):
        rows = [{"isolate_id": f"PDT{i:09d}.1", "antimicrobial": "amp",
                 "phenotype": "R" if i % 2 == 0 else "S", "split_unit": f"u{i}"} for i in range(8)]
        tasks = [gb.make_task("common", "amp", "lineage", "ST2", rows[:6], rows[6:]),
                 gb.make_task("common", "amp", "random", "fold1", rows[:4], rows[4:])]
        out = mf.scope_rows(tasks)
        self.assertEqual([r["task_id"] for r in out], sorted(r["task_id"] for r in out))
        first = next(r for r in out if r["split_strategy"] == "lineage")
        self.assertEqual((first["n_train"], first["train_R"], first["n_test"], first["test_R"]), (6, 3, 2, 1))
        self.assertEqual(first["split_sha256"], gb.task_digest(tasks[0]))

    def test_published_novelty_keeps_the_common_cohort(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "explain_generalisation_drop.tsv"
            gb.write_tsv(path, ("cohort", "antimicrobial", "holdout_strategy", "unseen_mechanism_fraction"),
                         [{"cohort": "common", "antimicrobial": "amp", "holdout_strategy": "lineage",
                           "unseen_mechanism_fraction": "0.5"},
                          {"cohort": "maximal", "antimicrobial": "amp", "holdout_strategy": "lineage",
                           "unseen_mechanism_fraction": "0.9"}])
            out = mf.published_novelty(Path(tmp))
            self.assertEqual(list(out), [("amp", "lineage")])
            self.assertEqual(out[("amp", "lineage")]["unseen_mechanism_fraction"], "0.5")

    def test_published_novelty_accepts_a_table_without_a_cohort_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "explain_generalisation_drop.tsv"
            gb.write_tsv(path, ("antimicrobial", "holdout_strategy"),
                         [{"antimicrobial": "amp", "holdout_strategy": "country"}])
            self.assertEqual(list(mf.published_novelty(Path(tmp))), [("amp", "country")])


class ContrastTests(unittest.TestCase):
    def gaps(self, l2_shift, lgbm_shift, n=10, strategies=("lineage", "country")):
        keys = [(f"drug{i:02d}", strategies[i % len(strategies)]) for i in range(n)]
        base = {k: gap(0.01 * (i + 1)) for i, k in enumerate(keys)}
        return {"l1": base,
                "l2": {k: gap(v["delta_AUROC"] + l2_shift) for k, v in base.items()},
                "lightgbm": {k: gap(v["delta_AUROC"] + lgbm_shift) for k, v in base.items()}}

    def test_a_family_with_a_wider_gap_everywhere_is_reported_as_wider(self):
        rows = {(r["contrast"], r["scope"]): r for r in mf.contrast_rows(self.gaps(0.02, -0.01))}
        l2 = rows[("l2_minus_l1", "all")]
        self.assertEqual(l2["n"], 10)
        self.assertAlmostEqual(float(l2["median_difference"]), 0.02)
        self.assertEqual((l2["pairs_wider_gap"], l2["pairs_narrower_gap"]), (10, 0))
        self.assertLess(float(l2["ci_lower"]), 0.0201)
        lgbm = rows[("lightgbm_minus_l1", "all")]
        self.assertAlmostEqual(float(lgbm["median_difference"]), -0.01)
        self.assertEqual((lgbm["pairs_wider_gap"], lgbm["pairs_narrower_gap"]), (0, 10))

    def test_each_design_gets_its_own_row(self):
        rows = mf.contrast_rows(self.gaps(0.02, -0.01))
        scopes = sorted({r["scope"] for r in rows})
        self.assertEqual(scopes, ["all", "country", "lineage"])
        self.assertEqual({r["contrast"] for r in rows}, {"l2_minus_l1", "lightgbm_minus_l1"})

    def test_the_contrast_is_reproducible(self):
        gaps = self.gaps(0.02, -0.01)
        self.assertEqual(mf.contrast_rows(gaps), mf.contrast_rows(gaps))

    def test_a_pair_one_family_could_not_score_is_left_out(self):
        gaps = self.gaps(0.02, -0.01)
        key = ("drug00", "lineage")
        gaps["l2"][key] = gap(None)
        rows = {(r["contrast"], r["scope"]): r for r in mf.contrast_rows(gaps)}
        self.assertEqual(rows[("l2_minus_l1", "all")]["n"], 9)
        self.assertEqual(rows[("lightgbm_minus_l1", "all")]["n"], 10)

    def test_no_difference_at_all_leaves_the_test_undefined(self):
        rows = {(r["contrast"], r["scope"]): r for r in mf.contrast_rows(self.gaps(0.0, 0.0))}
        self.assertEqual(rows[("l2_minus_l1", "all")]["wilcoxon_p"], NA)
        self.assertEqual(float(rows[("l2_minus_l1", "all")]["median_difference"]), 0.0)

    def test_a_small_p_value_keeps_its_figures(self):
        rows = {(r["contrast"], r["scope"]): r for r in mf.contrast_rows(self.gaps(0.02, -0.01), seed=5)}
        p = rows[("l2_minus_l1", "all")]["wilcoxon_p"]
        self.assertNotEqual(p, "0")
        self.assertGreater(float(p), 0.0)

    def test_a_family_with_no_shared_pair_gives_no_row(self):
        gaps = self.gaps(0.02, -0.01)
        gaps["l2"] = {}
        rows = {r["contrast"] for r in mf.contrast_rows(gaps)}
        self.assertEqual(rows, {"lightgbm_minus_l1"})


# ------------------------------------------------------------ end-to-end on the synthetic study

def stand_in_runner(source_fits, bump=0.05):
    """A runner for the family whose library the test environment lacks: the L1 predictions, nudged."""
    def run(tasks, matrix_dir, outdir, config, workers=1, only=None):
        taskdir = Path(outdir) / "tasks"
        taskdir.mkdir(parents=True, exist_ok=True)
        counts = Counter()
        for t in tasks:
            name = t["task_id"]
            rows = pop.read_tsv(Path(source_fits) / "tasks" / f"{name}.tsv")
            for j, r in enumerate(rows):
                p = min(0.999, max(0.001, float(r["predicted_probability"]) + (bump if j % 3 == 0 else 0)))
                r["predicted_probability"] = f"{p:.6f}"
                r["predicted_class"] = "R" if p >= 0.5 else "S"
            gb.write_tsv(taskdir / f"{name}.tsv", gb.PRED_FIELDS, rows)
            state = json.loads((Path(source_fits) / "tasks" / f"{name}.json").read_text(encoding="utf-8"))
            state.update({"C": 31, "nonzero_coefficients": None, "max_rss_bytes": 1234})
            gb.write_json(taskdir / f"{name}.json", state)
            counts["success"] += 1
        return counts
    return run


class InlinePool:
    """Stand-in for a one-worker process pool, so a stage's pool branch runs without pickling anything."""

    def __init__(self, max_workers=1):
        self.max_workers = max_workers

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def submit(self, fn, arg):
        class Done:
            def __init__(self, value):
                self.value = value

            def result(self):
                return self.value
        return Done(fn(arg))


class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study: L1 and L2 fitted for real, the boosted family
    stood in for, and the reproduction gate enforced against the study's own published run."""

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_decomposition_study()
        root = cls.root = study.root
        cls.bench, cls.dec = study.study.out, study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        pilot = root / "representation" / "pilot"
        pilot.mkdir(parents=True)
        gb.write_json(pilot / "fit_pilot_scaled_200.json",
                      {"fits": [{"peak_rss_bytes": 40 * 2 ** 20, "n_train": 80}]})
        cls.representation = root / "representation"
        cls.outdir = root / "model_family"
        cls.config_path = root / "model_family.json"
        cls.upstream_files = dict(mf.UPSTREAM_FILES)
        mf.UPSTREAM_FILES["generalisation_config"] = str(study.study.config_path)
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--benchmark", str(cls.bench), "--decomposition", str(cls.dec),
                      "--representation", str(cls.representation), "--population", str(cls.population),
                      "--baseline", str(cls.baseline)]
        cls.codes = {}
        with patch("sys.stdout"):
            cls.codes["freeze"] = mf.main(["freeze", *cls.common])
            config = json.loads(cls.config_path.read_text(encoding="utf-8"))
            cls.study_rho = {"unseen_mechanism_fraction": 0.0, "lineage_shift": 0.0}
            config["published_correlations"] = cls.study_rho
            gb.write_json(cls.config_path, config)
            with patch.object(mf, "PUBLISHED_RHO", cls.study_rho):
                cls.codes["check"] = mf.main(["check", *cls.common])
                with patch.object(mf, "ProcessPoolExecutor", InlinePool), \
                        patch.object(mf.rs, "_fit_only", lambda args: {
                            "task_id": args[0]["task_id"], "seconds": 1.0,
                            "peak_rss_bytes": 2 * 2 ** 20, "n_train": len(args[0]["train"])}):
                    cls.codes["pilot"] = mf.main(["pilot", *cls.common, "--largest", "1"])
                cls.codes["run_l1"] = mf.main(["run", *cls.common, "--family", "l1"])
                cls.codes["run_l2"] = mf.main(["run", *cls.common, "--family", "l2"])
                l1_fits = mf.family_paths(cls.outdir, "l1")["fits"]
                with patch.object(mf.gb, "run_tasks", stand_in_runner(l1_fits)):
                    cls.codes["run_lgbm"] = mf.main(["run", *cls.common, "--family", "lightgbm"])
                # the study's own correlations, learned with the gate switched off
                with patch.object(mf.ls, "check_published", lambda *a, **k: None):
                    mf.main(["report", *cls.common])
                cls.study_rho = {r["variable"]: float(r["rho"]) for r in
                                 pop.read_tsv(mf.paths(cls.outdir)["correlations"])
                                 if r["family"] == "l1" and r["rho"] != NA}
                cls.study_rho.setdefault("unseen_mechanism_fraction", 0.0)
                cls.study_rho.setdefault("lineage_shift", 0.0)
            config["published_correlations"] = cls.study_rho
            gb.write_json(cls.config_path, config)
            with patch.object(mf, "PUBLISHED_RHO", cls.study_rho):
                cls.codes["check_again"] = mf.main(["check", *cls.common])
                cls.codes["report"] = mf.main(["report", *cls.common])
        cls.config = json.loads(cls.config_path.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls):
        mf.UPSTREAM_FILES.clear()
        mf.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def read(self, key):
        return pop.read_tsv(mf.paths(self.outdir)[key])

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_the_scope_covers_the_frozen_common_cohort_tasks(self):
        manifest = json.loads(mf.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        rows = self.read("scope")
        self.assertEqual(manifest["tasks"], len(rows))
        self.assertEqual(manifest["n_train_min"], min(int(r["n_train"]) for r in rows))
        self.assertEqual(manifest["n_train_max"], max(int(r["n_train"]) for r in rows))
        self.assertEqual(set(manifest["tasks_by_strategy"]) - set(mf.STRATEGIES), set())

    def test_the_pilot_records_a_fit_for_every_family(self):
        record = json.loads(mf.paths(self.outdir)["pilot"].read_text(encoding="utf-8"))
        self.assertEqual({f["family"] for f in record["fits"]}, set(mf.ARMS))
        self.assertTrue(record["tasks"])

    def test_the_reproduction_gate_passes_for_the_refitted_published_family(self):
        """The L1 family is the published model block, so its refitted gaps must equal the published ones."""
        rows = [r for r in self.read("gaps") if r["family"] == "l1"]
        self.assertTrue(rows)
        compared = 0
        for r in rows:
            if r["published_delta_AUROC"] not in (NA, ""):
                self.assertAlmostEqual(float(r["delta_AUROC"]), float(r["published_delta_AUROC"]), places=6)
                self.assertEqual(float(r["difference_from_published"]), 0.0)
                compared += 1
        self.assertTrue(compared)

    def test_a_changed_refit_stops_the_report(self):
        with patch.object(mf, "PUBLISHED_RHO", self.study_rho), patch("sys.stdout"):
            with patch.object(mf.ls, "gap_table", lambda tasks, probs: {
                    ("ampicillin", "lineage"): gap(0.5)}):
                with self.assertRaises(mf.UpstreamError) as e:
                    mf.stage_report(self.config, self.config_path, self.outdir, self.bench, self.dec,
                                    self.population, self.baseline)
        self.assertIn("differs from the published", str(e.exception))

    def test_every_family_has_a_gap_row_and_a_selected_parameter(self):
        gaps = self.read("gaps")
        self.assertEqual({r["family"] for r in gaps}, set(mf.ARMS))
        selection = self.read("selection")
        self.assertEqual({r["family"] for r in selection}, set(mf.ARMS))
        self.assertTrue(all(r["selected_parameter"] != NA for r in selection))

    def test_the_comparison_names_the_family_with_the_widest_gap(self):
        compare = self.read("comparison")
        self.assertTrue(compare)
        for r in compare:
            if r["largest_gap_family"] == NA:
                continue
            deltas = {f: float(r[f + "_delta_AUROC"]) for f in mf.ARMS}
            self.assertEqual(r["largest_gap_family"], max(deltas, key=deltas.get))
            self.assertAlmostEqual(float(r["l2_minus_l1"]), deltas["l2"] - deltas["l1"], places=5)

    def test_the_summary_counts_the_pairs_and_the_contrast(self):
        summary = json.loads(mf.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(summary["missing_predictions"], {f: 0 for f in mf.ARMS})
        self.assertEqual(summary["pairs"], len(self.read("comparison")))
        self.assertEqual(set(summary["median_gap"]), set(mf.ARMS))
        self.assertEqual(set(summary["contrast_all_pairs"]), {"l2_minus_l1", "lightgbm_minus_l1"})
        contrast = self.read("contrast")
        self.assertTrue(any(r["scope"] == "all" for r in contrast))

    def test_a_family_with_a_task_unfitted_stops_the_report(self):
        victim = mf.family_paths(self.outdir, "l2")["fits"] / "tasks"
        path = sorted(victim.glob("*.tsv"))[0]
        kept = path.read_bytes()
        path.unlink()
        try:
            with patch.object(mf, "PUBLISHED_RHO", self.study_rho):
                with self.assertRaises(mf.ScopeError) as e:
                    mf.stage_report(self.config, self.config_path, self.outdir, self.bench, self.dec,
                                    self.population, self.baseline)
            self.assertIn("have no predictions", str(e.exception))
        finally:
            path.write_bytes(kept)

    def test_an_unknown_family_is_refused(self):
        with self.assertRaises(mf.ScopeError) as e:
            mf.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                         self.baseline, self.representation, "random_forest", 1, None, None)
        self.assertIn("unknown family", str(e.exception))

    def test_a_scope_that_no_longer_matches_stops_the_run(self):
        scope_path = mf.paths(self.outdir)["scope"]
        kept = scope_path.read_text(encoding="utf-8")
        rows = pop.read_tsv(scope_path)
        rows[0]["split_sha256"] = "0" * 64
        gb.write_tsv(scope_path, mf.SCOPE_FIELDS, rows)
        try:
            with self.assertRaises(mf.ScopeError) as e:
                mf.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                             self.baseline, self.representation, "l1", 1, None, None)
            self.assertIn("differ from the scope", str(e.exception))
        finally:
            scope_path.write_text(kept, encoding="utf-8")

    def test_the_packing_runner_is_used_when_a_memory_budget_is_given(self):
        seen = {}

        def fake(tasks, matrix, fits, config, workers, cap, rate, only):
            seen.update({"cap": cap, "rate": rate})
            return Counter({"reused": len(tasks)})

        with patch.object(mf.rs, "run_tasks_packed", fake):
            out = mf.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                               self.baseline, self.representation, "l1", 2, None, 8.0)
        self.assertAlmostEqual(seen["cap"], 0.75 * 8.0 * 2 ** 30)
        self.assertAlmostEqual(seen["rate"], 1.1 * 40 * 2 ** 20 / 80)
        self.assertEqual(out["family"], "l1")

    def test_the_run_record_holds_one_entry_per_fitted_task(self):
        for family in mf.ARMS:
            record = json.loads(mf.family_paths(self.outdir, family)["run_record"].read_text(
                encoding="utf-8"))
            self.assertEqual(record["family"], family)
            self.assertEqual(record["failed"], 0)
            self.assertEqual(len(record["per_fit"]), len(self.read("scope")))
            self.assertEqual({v["status"] for v in record["per_fit"].values()}, {"success"})
        # only a runner that fits in child processes records memory; the serial one records none
        stood_in = json.loads(mf.family_paths(self.outdir, "lightgbm")["run_record"].read_text(
            encoding="utf-8"))
        self.assertEqual(stood_in["peak_rss_bytes"], 1234)
        self.assertIsNone(json.loads(mf.family_paths(self.outdir, "l1")["run_record"].read_text(
            encoding="utf-8"))["peak_rss_bytes"])

    def test_a_config_changed_after_check_stops_the_later_stages(self):
        kept = self.config_path.read_text(encoding="utf-8")
        self.config_path.write_text(kept.replace('"cohort_id"', '"cohort_id2"'), encoding="utf-8")
        try:
            with self.assertRaises(ValueError) as e:
                mf.read_manifest(mf.paths(self.outdir), self.config_path)
            self.assertIn("start a new analysis version", str(e.exception))
        finally:
            self.config_path.write_text(kept, encoding="utf-8")

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            Path(tmp, "explain_generalisation_drop.tsv").write_text("x\n", encoding="utf-8")
            with self.assertRaises(mf.UpstreamError) as e:
                mf.check_upstream(self.config, self.bench, Path(tmp), self.representation, self.baseline)
            self.assertIn("explain_generalisation_drop_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(mf.UpstreamError) as e:
                mf.upstream_block(self.bench, Path(tmp), self.representation, self.baseline)
            self.assertIn("explain_generalisation_drop", str(e.exception))


class CommandLineTests(unittest.TestCase):
    def test_the_stages_that_need_an_outdir_or_a_family_say_so(self):
        base = ["--benchmark", "b", "--decomposition", "d", "--representation", "r",
                "--population", "p", "--baseline", "l"]
        with patch("sys.stderr"):
            with self.assertRaises(SystemExit):
                mf.main(["check", *base])
            with self.assertRaises(SystemExit):
                mf.main(["run", *base, "--outdir", "o"])


if __name__ == "__main__":
    unittest.main()
