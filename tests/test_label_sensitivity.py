"""Offline tests for the label and project sensitivity analysis (synthetic endpoints, tasks and predictions)."""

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
spec = importlib.util.spec_from_file_location("label_sensitivity", ROOT / "bin/label_sensitivity.py")
ls = importlib.util.module_from_spec(spec)
sys.modules["label_sensitivity"] = ls
spec.loader.exec_module(ls)
gb, ed, pop = ls.gb, ls.ed, ls.pop
NA = ls.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def endpoint(i, drug="ampicillin", phenotype="R", lineage="ST1", project="PRJ0", pr5=None):
    return {"isolate_id": f"PDT{i:09d}.1", "antimicrobial": drug, "phenotype": phenotype,
            "phenotype_endpoint": phenotype, "phenotype_pr5": phenotype if pr5 is None else pr5,
            "lineage_id": lineage, "project": project, "tier": "primary"}


def task(drug, strategy, fold, train, test):
    return gb.make_task(ls.COHORT, drug, strategy, fold, train, test)


def alternating(start, n, drug="ampicillin", lineage="ST1", project="PRJ0", pr5_flip=False):
    """n endpoints alternating R and S, optionally with the uncorrected label the other way round."""
    out = []
    for k in range(n):
        phenotype = "R" if k % 2 == 0 else "S"
        pr5 = ("S" if phenotype == "R" else "R") if pr5_flip else None
        out.append(endpoint(start + k, drug, phenotype, lineage, project, pr5))
    return out


class HelperTests(unittest.TestCase):
    def test_fnum_rounds_and_keeps_the_blank(self):
        self.assertEqual(ls.fnum(0.1234567), 0.123457)
        self.assertEqual(ls.fnum("0.5", 2), 0.5)
        self.assertEqual(ls.fnum(None), NA)

    def test_resolve_leaves_an_absolute_path_alone(self):
        self.assertEqual(ls.resolve("/tmp/x"), Path("/tmp/x"))
        self.assertEqual(ls.resolve("bin/label_sensitivity.py"), ROOT / "bin/label_sensitivity.py")

    def test_paths_and_arm_paths_sit_under_the_outdir(self):
        p = ls.paths(Path("/tmp/out"))
        self.assertEqual(p["arms"], Path("/tmp/out/arms"))
        a = ls.arm_paths(Path("/tmp/out"), "excluded")
        self.assertEqual(a["root"], Path("/tmp/out/arms/excluded"))
        self.assertEqual(a["fits"], Path("/tmp/out/arms/excluded/fits"))

    def test_check_published_only_complains_about_a_real_difference(self):
        ls.check_published("x", "gap", 0.5, NA)
        ls.check_published("x", "gap", None, 0.9)
        ls.check_published("x", "gap", 0.5, 0.5 + ls.ROUNDING / 2)
        with self.assertRaises(ls.UpstreamError) as e:
            ls.check_published("ampicillin lineage", "gap", 0.5, 0.9)
        self.assertIn("ampicillin lineage", str(e.exception))

    def test_spearman_drops_the_incomplete_pairs(self):
        pairs = [(float(i), float(i) * 2) for i in range(6)] + [(None, 1.0), (1.0, None)]
        out = ls.spearman(pairs)
        self.assertEqual(out["n"], 6)
        self.assertAlmostEqual(out["rho"], 1.0)

    def test_auroc_needs_both_classes_and_every_probability(self):
        rows = alternating(1, 6)
        probs = {r["isolate_id"]: 0.9 if r["phenotype"] == "R" else 0.1 for r in rows}
        self.assertEqual(ls.auroc_on(rows, probs), 1.0)
        self.assertIsNone(ls.auroc_on([], probs))
        self.assertIsNone(ls.auroc_on(rows, {k: v for k, v in list(probs.items())[:2]}))
        one_class = [r for r in rows if r["phenotype"] == "R"]
        self.assertIsNone(ls.auroc_on(one_class, probs))

    def test_read_fit_predictions_returns_nothing_for_a_task_not_fitted(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            self.assertEqual(ls.read_fit_predictions(d, "missing"), {})
            gb.write_tsv(d / "t1.tsv", ("isolate_id", "predicted_probability"),
                         [{"isolate_id": "A", "predicted_probability": "0.25"}])
            self.assertEqual(ls.read_fit_predictions(d, "t1"), {"A": 0.25})

    def test_frozen_predictions_keeps_the_common_cohort_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "predictions.tsv.gz"
            fields = ("cohort", "antimicrobial", "split_strategy", "fold_or_holdout_id", "isolate_id",
                      "phenotype", *ed.PRED_KEEP)
            rows = [dict(zip(fields, ("common", "ampicillin", "lineage", "ST1", "A", "R", "0.8", "R",
                                      "yes", "yes", "yes", "yes", "no"))),
                    dict(zip(fields, ("maximal", "ampicillin", "lineage", "ST1", "B", "S", "0.2", "S",
                                      "yes", "yes", "yes", "yes", "no")))]
            with gzip.open(path, "wt", newline="") as h:
                h.write("\t".join(fields) + "\n")
                for r in rows:
                    h.write("\t".join(r[f] for f in fields) + "\n")
            frozen = ls.frozen_predictions(path)
            self.assertEqual(list(frozen), [("ampicillin", "lineage", "ST1")])
            self.assertEqual(frozen[("ampicillin", "lineage", "ST1")], {"A": 0.8})

    def test_packing_rate_adds_a_tenth_to_the_worst_fit(self):
        with tempfile.TemporaryDirectory() as tmp:
            pilot = Path(tmp) / "pilot"
            pilot.mkdir()
            gb.write_json(pilot / "fit_pilot_scaled_200.json",
                          {"fits": [{"peak_rss_bytes": 1000, "n_train": 10},
                                    {"peak_rss_bytes": 4000, "n_train": 10}]})
            self.assertAlmostEqual(ls.packing_rate({}, Path(tmp)), 1.1 * 400)

    def test_read_manifest_refuses_a_config_changed_after_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            out, config_path = Path(tmp) / "out", Path(tmp) / "config.json"
            p = ls.paths(out)
            out.mkdir()
            config_path.write_text('{"a": 1}', encoding="utf-8")
            gb.write_json(p["manifest"], {"config_sha256": sha(config_path)})
            self.assertEqual(ls.read_manifest(p, config_path)["config_sha256"], sha(config_path))
            config_path.write_text('{"a": 2}', encoding="utf-8")
            with self.assertRaises(ValueError) as e:
                ls.read_manifest(p, config_path)
            self.assertIn("start a new analysis version", str(e.exception))


class ConfigTests(unittest.TestCase):
    def test_design_pins_the_arms_the_density_and_the_published_values(self):
        d = ls.design()
        self.assertEqual(tuple(a["id"] for a in d["arms"]), ls.ARMS)
        self.assertEqual(d["published_correlations"], dict(ls.PUBLISHED_RHO))
        self.assertEqual(d["features"]["scaled"], 200)
        self.assertEqual(d["novelty"]["min_training_carriers"], 5)
        self.assertEqual(tuple(d["scope"]["strategies"]), ls.STRATEGIES)
        self.assertIn(ls.PROJECT, d["description"])
        self.assertTrue(d["decision_record"].endswith("0017-ecoli-label-sensitivity.md"))

    def write_config(self, tmp, **changes):
        config = {**ls.design(), "upstream": {}}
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
            self.assertEqual(ls.load_config(self.write_config(tmp))["config_version"], ls.CONFIG_VERSION)

    def test_a_config_missing_a_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, novelty=None))
            self.assertIn("novelty", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, config_version="0.9.0"))
            self.assertIn(ls.ANALYSIS_VERSION, str(e.exception))

    def test_a_config_with_another_scope_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            scope = {**ls.design()["scope"], "strategies": ["random"]}
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, scope=scope))
            self.assertIn("scope is not the frozen one", str(e.exception))

    def test_a_config_with_other_arms_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, arms=[{"id": "something_else"}]))
            self.assertIn("arms are not the frozen ones", str(e.exception))

    def test_a_config_that_does_not_pin_the_published_values_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, published_correlations={"lineage_shift": 0.0}))
            self.assertIn("published correlations", str(e.exception))

    def test_a_config_at_another_density_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            features = {**ls.design()["features"], "scaled": 1000}
            with self.assertRaises(ValueError) as e:
                ls.load_config(self.write_config(tmp, features=features))
            self.assertIn("published density", str(e.exception))


class ArmTests(unittest.TestCase):
    def test_the_excluded_arm_drops_the_project_and_copies_the_rest(self):
        rows = alternating(1, 4) + alternating(10, 4, project=ls.PROJECT)
        out = ls.arm_endpoints(rows, "excluded", {})
        self.assertEqual(len(out), 4)
        self.assertEqual({e["project"] for e in out}, {"PRJ0"})
        out[0]["phenotype"] = "changed"
        self.assertEqual(rows[0]["phenotype"], "R")

    def test_the_original_labels_arm_puts_back_the_uncorrected_label(self):
        rows = alternating(1, 4, pr5_flip=True)
        out = ls.arm_endpoints(rows, "original_labels", {})
        self.assertEqual([e["phenotype"] for e in out], ["S", "R", "S", "R"])
        self.assertEqual([e["phenotype_endpoint"] for e in out], ["S", "R", "S", "R"])
        self.assertEqual([e["phenotype"] for e in rows], ["R", "S", "R", "S"])

    def test_an_endpoint_without_an_uncorrected_label_stops_the_arm(self):
        rows = alternating(1, 4)
        rows[2]["phenotype_pr5"] = NA
        with self.assertRaises(ls.ScopeError) as e:
            ls.arm_endpoints(rows, "original_labels", {})
        self.assertIn("uncorrected label", str(e.exception))

    def test_scope_tasks_keeps_the_common_cohort_in_task_order(self):
        tasks = [task("ampicillin", "lineage", "ST2", alternating(1, 4), alternating(10, 4)),
                 task("ampicillin", "random", "fold1", alternating(1, 4), alternating(10, 4)),
                 {**task("ampicillin", "lineage", "ST9", [], []), "cohort": "maximal"},
                 {**task("ampicillin", "season", "x", [], []), "strategy": "season"}]
        kept = ls.scope_tasks(tasks)
        self.assertEqual([t["strategy"] for t in kept], ["lineage", "random"])
        self.assertEqual([t["task_id"] for t in kept], sorted(t["task_id"] for t in kept))

    def test_scope_rows_count_the_classes_and_mark_the_published_tasks(self):
        t = task("ampicillin", "lineage", "ST2", alternating(1, 6), alternating(20, 4))
        rows = ls.scope_rows([t], {"ampicillin": {"tier": "primary"}}, {t["task_id"]})
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual((r["n_train"], r["train_R"], r["n_test"], r["test_R"]), (6, 3, 4, 2))
        self.assertEqual(r["in_published_run"], "true")
        self.assertEqual(r["split_sha256"], gb.task_digest(t))
        self.assertEqual(ls.scope_rows([t], {"ampicillin": {"tier": "primary"}}, set())[0]["in_published_run"],
                         "false")


class VariableTests(unittest.TestCase):
    def test_fold_variables_count_the_unseen_mechanisms_and_the_lineage_distance(self):
        train = alternating(1, 10, lineage="ST1")
        test = alternating(50, 4, lineage="ST5")
        t = task("ampicillin", "lineage", "ST5", train, test)
        # one training carrier of blaTEM-1 only, so the test carriers' mechanism counts as unseen
        dets = {(e["isolate_id"], e["antimicrobial"]): (["blaTEM-1"], []) for e in train[:1] + test}
        status = {(e["isolate_id"], e["antimicrobial"]): "positive" for e in train[:1] + test}
        rows = ls.fold_variables([t], dets, status, 5)
        self.assertEqual(len(rows), 1)
        r = rows[0]
        self.assertEqual((r["test_R"], r["test_R_determinant_positive"], r["test_R_mechanism_unseen"]), (2, 2, 2))
        self.assertAlmostEqual(r["lineage_tvd"], 1.0)
        seen = ls.fold_variables([t], dets, status, 1)
        self.assertEqual(seen[0]["test_R_mechanism_unseen"], 0)

    def test_fold_variables_skip_the_random_folds_and_the_unresolved_endpoints(self):
        rows = alternating(1, 8)
        self.assertEqual(ls.fold_variables([task("ampicillin", "random", "fold1", rows, rows)], {}, {}, 5), [])
        t = task("ampicillin", "country", "AU", rows, alternating(30, 4))
        out = ls.fold_variables([t], {}, {}, 5)
        self.assertEqual(out[0]["test_R_determinant_positive"], 0)

    def test_fold_table_rounds_only_the_distance(self):
        rows = [{"task_id": "t", "lineage_tvd": 0.123456789, "n_test": 4}]
        self.assertEqual(ls.fold_table(rows)[0]["lineage_tvd"], 0.123457)
        self.assertEqual(ls.fold_table([{"lineage_tvd": None}])[0]["lineage_tvd"], NA)

    def test_aggregate_pools_the_shares_and_weights_the_distance_by_test_size(self):
        folds = [{"antimicrobial": "amp", "split_strategy": "country", "n_test": 10, "test_R": 5,
                  "test_R_determinant_positive": 4, "test_R_mechanism_unseen": 1, "lineage_tvd": 0.2},
                 {"antimicrobial": "amp", "split_strategy": "country", "n_test": 30, "test_R": 5,
                  "test_R_determinant_positive": 6, "test_R_mechanism_unseen": 4, "lineage_tvd": 0.6}]
        out = ls.aggregate_variables(folds)[("amp", "country")]
        self.assertEqual((out["tasks"], out["test_N"]), (2, 40))
        self.assertAlmostEqual(out["unseen_mechanism_fraction"], 5 / 10)
        self.assertAlmostEqual(out["lineage_shift"], (0.2 * 10 + 0.6 * 30) / 40)

    def test_aggregate_leaves_a_share_undefined_without_a_positive_endpoint(self):
        folds = [{"antimicrobial": "amp", "split_strategy": "lineage", "n_test": 10, "test_R": 0,
                  "test_R_determinant_positive": 0, "test_R_mechanism_unseen": 0, "lineage_tvd": None}]
        out = ls.aggregate_variables(folds)[("amp", "lineage")]
        self.assertIsNone(out["unseen_mechanism_fraction"])
        self.assertIsNone(out["lineage_shift"])


class GapTableTests(unittest.TestCase):
    def setUp(self):
        self.train = alternating(1, 20)
        self.test_a = alternating(50, 6)
        self.test_b = alternating(60, 6)
        self.tasks = [task("ampicillin", "random", "fold1", self.train, self.test_a),
                      task("ampicillin", "random", "fold2", self.train, self.test_b),
                      task("ampicillin", "lineage", "ST5", self.train, self.test_a + self.test_b)]

    def probs(self, holdout_perfect=True):
        def of(drug, strategy, fold):
            rows = {"fold1": self.test_a, "fold2": self.test_b,
                    "ST5": self.test_a + self.test_b}[fold]
            if strategy == "random":
                return {r["isolate_id"]: 0.9 if r["phenotype"] == "R" else 0.1 for r in rows}
            if holdout_perfect:
                return {r["isolate_id"]: 0.9 if r["phenotype"] == "R" else 0.1 for r in rows}
            return {r["isolate_id"]: 0.5 for r in rows}
        return of

    def test_the_comparator_comes_from_the_random_folds_that_held_each_isolate_out(self):
        out = ls.gap_table(self.tasks, self.probs())
        self.assertEqual(list(out), [("ampicillin", "lineage")])
        row = out[("ampicillin", "lineage")]
        self.assertEqual((row["folds"], row["N"], row["N_R"]), (1, 12, 6))
        self.assertEqual((row["AUROC_holdout"], row["AUROC_comparator"], row["delta_AUROC"]), (1.0, 1.0, 0.0))

    def test_a_worse_holdout_model_gives_a_positive_gap(self):
        row = ls.gap_table(self.tasks, self.probs(holdout_perfect=False))[("ampicillin", "lineage")]
        self.assertEqual(row["AUROC_holdout"], 0.5)
        self.assertEqual(row["delta_AUROC"], 0.5)

    def test_without_a_random_fold_there_is_no_comparator_and_no_gap(self):
        holdout_only = [t for t in self.tasks if t["strategy"] == "lineage"]
        row = ls.gap_table(holdout_only, self.probs())[("ampicillin", "lineage")]
        self.assertIsNone(row["AUROC_comparator"])
        self.assertIsNone(row["delta_AUROC"])

    def test_a_holdout_fold_that_was_not_fitted_has_no_auroc(self):
        row = ls.gap_table(self.tasks, lambda d, s, f: {} if s == "lineage" else
                           {r["isolate_id"]: 0.5 for r in self.test_a + self.test_b}
                           )[("ampicillin", "lineage")]
        self.assertIsNone(row["AUROC_holdout"])
        self.assertIsNone(row["delta_AUROC"])


# ------------------------------------------------------------ end-to-end on the synthetic study

def flip_uncorrected_labels(baseline, every):
    """Give some endpoints an uncorrected label opposite to the corrected one, so the arm has work to do.

    Only phenotype_pr5 changes, which no frozen split or published prediction depends on.
    """
    path = Path(baseline) / "genotype_phenotype_endpoints.tsv"
    rows = pop.read_tsv(path)
    flipped = 0
    for j, r in enumerate(rows):
        if j % every == 0 and r["phenotype"] in ("R", "S"):
            r["phenotype_pr5"] = "S" if r["phenotype"] == "R" else "R"
            r["phenotype_correction"] = "PC0001"
            flipped += 1
    gb.write_tsv(path, tuple(rows[0]), rows)
    names = [line.split("  ")[1].strip() for line in (Path(baseline) / "SHA256SUMS").read_text().splitlines()]
    (Path(baseline) / "SHA256SUMS").write_text("".join(f"{sha(Path(baseline) / x)}  {x}\n" for x in names))
    return flipped


class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study, with one submitting project standing in for the
    corrected one and a quarter of the endpoints carrying a flipped uncorrected label."""

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_decomposition_study()
        root = cls.root = study.root
        cls.bench, cls.dec = study.study.out, study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        cls.flipped = flip_uncorrected_labels(cls.baseline, 4)
        # the stage 07 fit pilot, which only the memory-packing runner reads
        pilot = root / "representation" / "pilot"
        pilot.mkdir(parents=True)
        gb.write_json(pilot / "fit_pilot_scaled_200.json",
                      {"fits": [{"peak_rss_bytes": 50 * 2 ** 20, "n_train": 100}]})
        cls.representation = root / "representation"
        cls.outdir = root / "label_sensitivity"
        cls.config_path = root / "label_sensitivity.json"
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--benchmark", str(cls.bench), "--population", str(cls.population),
                      "--baseline", str(cls.baseline)]
        cls.extra = ["--decomposition", str(cls.dec), "--representation", str(cls.representation)]
        cls.codes = {}
        # the frozen block names the repository's own benchmark config; this study has its own
        cls.upstream_files = dict(ls.UPSTREAM_FILES)
        ls.UPSTREAM_FILES["generalisation_config"] = str(study.study.config_path)
        with patch.object(ls, "PROJECT", "PRJ3"), patch("sys.stdout"):
            cls.codes["freeze"] = ls.main(["freeze", *cls.common, *cls.extra])
            config = json.loads(cls.config_path.read_text(encoding="utf-8"))
            # the synthetic study has its own correlations; pin those instead of the published ones
            inputs, scope, _, rows, rho = cls.recompute(config)
            # a small study need not give both correlations a value; pin the ones it does
            cls.expected_rho = {k: round(float(v["rho"]), 6) for k, v in rho.items()
                                if v["rho"] is not None}
            cls.recomputed_n = {k: v["n"] for k, v in rho.items()}
            config["published_correlations"] = cls.expected_rho
            gb.write_json(cls.config_path, config)
            cls.config = config
            with patch.object(ls, "PUBLISHED_RHO", cls.expected_rho):
                cls.codes["check"] = ls.main(["check", *cls.common, *cls.extra])
                cls.codes["tasks"] = ls.main(["tasks", *cls.common])
                cls.codes["run_excluded"] = ls.main(["run", *cls.common, "--arm", "excluded"])
                cls.codes["run_original"] = ls.main(["run", *cls.common, "--arm", "original_labels"])
                cls.codes["report"] = ls.main(["report", *cls.common, "--decomposition", str(cls.dec)])

    @classmethod
    def recompute(cls, config):
        """The published gaps and variables, with the correlation check switched off, to learn this study's values."""
        with patch.object(ls, "PUBLISHED_RHO", {}):
            relaxed = {**config, "published_correlations": {}}
            return ls.published_variables(relaxed, cls.bench, cls.dec, cls.population, cls.baseline)

    @classmethod
    def tearDownClass(cls):
        ls.UPSTREAM_FILES.clear()
        ls.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})
        self.assertGreater(self.flipped, 10)

    def test_the_config_pins_every_upstream_file(self):
        up = self.config["upstream"]
        self.assertEqual(up["predictions_sha256"], sha(self.bench / "predictions.tsv.gz"))
        self.assertEqual(up["explain_generalisation_drop_sha256"],
                         sha(self.dec / "explain_generalisation_drop.tsv"))
        self.assertEqual(up["baseline_endpoints_sha256"],
                         sha(self.baseline / "genotype_phenotype_endpoints.tsv"))
        self.assertTrue(up["generalisation_config"])

    def test_check_reproduces_the_published_gaps_from_the_frozen_predictions(self):
        manifest = json.loads(ls.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        self.assertEqual({k: v for k, v in manifest["recomputed_correlations"].items() if v != NA},
                         self.expected_rho)
        self.assertEqual(set(manifest["recomputed_correlations"]),
                         {"unseen_mechanism_fraction", "lineage_shift"})
        self.assertGreater(manifest["published_tasks"], 0)
        rows = pop.read_tsv(ls.paths(self.outdir)["published"])
        self.assertEqual(len(rows), manifest["published_pairs"])
        for r in rows:
            if r["published_delta_AUROC"] != NA:
                self.assertAlmostEqual(float(r["delta_AUROC"]), float(r["published_delta_AUROC"]), places=5)

    def test_the_task_stage_writes_a_scope_for_each_arm(self):
        for arm in ls.ARMS:
            rows = pop.read_tsv(ls.arm_paths(self.outdir, arm)["scope"])
            self.assertTrue(rows)
            self.assertEqual(set(r["in_published_run"] for r in rows) - {"true", "false"}, set())
        plan = pop.read_tsv(ls.paths(self.outdir)["plan"])
        self.assertEqual({r["arm"] for r in plan}, set(ls.ARMS))

    def test_the_excluded_arm_holds_no_endpoint_of_the_dropped_project(self):
        with patch.object(ls, "PROJECT", "PRJ3"):
            allrows = ls.load_all_endpoints(self.config, self.bench, self.population, self.baseline)
            rows, _, tasks, _ = ls.arm_build(allrows, "excluded", self.config)
        self.assertNotIn("PRJ3", {e["project"] for e in rows})
        self.assertTrue(tasks)
        for t in tasks:
            self.assertNotIn("PRJ3", {e["project"] for e in t["train"] + t["test"]})

    def test_the_original_labels_arm_scores_against_the_uncorrected_labels(self):
        with patch.object(ls, "PROJECT", "PRJ3"):
            allrows = ls.load_all_endpoints(self.config, self.bench, self.population, self.baseline)
            rows, _, _, _ = ls.arm_build(allrows, "original_labels", self.config)
        self.assertTrue(any(e["phenotype"] != e["phenotype_endpoint"] for e in rows) is False)
        by_key = {(e["isolate_id"], e["antimicrobial"]): e for e in rows}
        source = {(r["isolate_id"], r["antimicrobial"]): r for r in
                  pop.read_tsv(self.baseline / "genotype_phenotype_endpoints.tsv")}
        changed = [k for k, e in by_key.items() if source[k]["phenotype"] != e["phenotype"]]
        self.assertTrue(changed)
        for k in changed:
            self.assertEqual(by_key[k]["phenotype"], source[k]["phenotype_pr5"])

    def test_both_arms_were_fitted_and_recorded(self):
        for arm in ls.ARMS:
            record = json.loads(ls.arm_paths(self.outdir, arm)["run_record"].read_text(encoding="utf-8"))
            self.assertEqual(record["arm"], arm)
            self.assertEqual(record["failed"], 0)
            self.assertGreater(record["completed"], 0)
            self.assertEqual(set(v["status"] for v in record["per_fit"].values()), {"success"})

    def test_the_packing_runner_is_used_when_a_memory_budget_is_given(self):
        """The packed runner belongs to the representation stage; here only the branch that reaches it is checked."""
        seen = {}

        def fake(tasks, matrix, fits, config, workers, cap, rate, only):
            seen.update({"tasks": len(tasks), "cap": cap, "rate": rate, "only": only})
            return Counter({"reused": len(tasks)})

        with patch.object(ls, "PROJECT", "PRJ3"), patch.object(ls.rs, "run_tasks_packed", fake):
            out = ls.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                               self.baseline, self.representation, "excluded", 2, None, 4.0)
        self.assertEqual(out["counts"], {"reused": seen["tasks"]})
        self.assertAlmostEqual(seen["cap"], 0.75 * 4.0 * 2 ** 30)
        self.assertAlmostEqual(seen["rate"], 1.1 * 50 * 2 ** 20 / 100)

    def test_the_report_compares_every_arm_with_the_published_run(self):
        gaps = pop.read_tsv(ls.paths(self.outdir)["gaps"])
        self.assertEqual({r["arm"] for r in gaps}, set(ls.ARMS))
        self.assertTrue(any(r["delta_of_delta"] != NA for r in gaps))
        corr = pop.read_tsv(ls.paths(self.outdir)["correlations"])
        self.assertEqual({r["variable"] for r in corr},
                         {"unseen_mechanism_fraction", "lineage_shift"})
        summary = json.loads(ls.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(set(summary["arms"]), set(ls.ARMS))
        for arm in ls.ARMS:
            self.assertGreater(summary["arms"][arm]["pairs"], 0)
            self.assertEqual(summary["arms"][arm]["pairs_in_published_run"],
                             sum(1 for r in gaps if r["arm"] == arm and r["in_published_run"] == "true"))
        for arm in ls.ARMS:
            folds = pop.read_tsv(ls.arm_paths(self.outdir, arm)["folds"])
            self.assertTrue(folds)

    def test_a_fit_from_another_split_stops_the_report(self):
        arm = "excluded"
        taskdir = ls.arm_paths(self.outdir, arm)["fits"] / "tasks"
        victim = sorted(taskdir.glob("*.json"))[0]
        original = victim.read_text(encoding="utf-8")
        state = json.loads(original)
        state["split_sha256"] = "0" * 64
        victim.write_text(json.dumps(state), encoding="utf-8")
        try:
            with patch.object(ls, "PROJECT", "PRJ3"), patch.object(ls, "PUBLISHED_RHO", self.expected_rho):
                with self.assertRaises(ls.ScopeError) as e:
                    ls.stage_report(self.config, self.config_path, self.outdir, self.bench, self.dec,
                                    self.population, self.baseline)
            self.assertIn("fitted on a different split", str(e.exception))
        finally:
            victim.write_text(original, encoding="utf-8")

    def test_a_scope_that_no_longer_matches_stops_the_run(self):
        arm = "excluded"
        scope_path = ls.arm_paths(self.outdir, arm)["scope"]
        original = scope_path.read_text(encoding="utf-8")
        rows = pop.read_tsv(scope_path)
        rows[0]["split_sha256"] = "0" * 64
        gb.write_tsv(scope_path, ls.SCOPE_FIELDS, rows)
        try:
            with patch.object(ls, "PROJECT", "PRJ3"):
                with self.assertRaises(ls.ScopeError) as e:
                    ls.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                                 self.baseline, self.representation, arm, 1, None, None)
            self.assertIn("differ from the scope", str(e.exception))
        finally:
            scope_path.write_text(original, encoding="utf-8")

    def test_an_unknown_arm_is_refused(self):
        with self.assertRaises(ls.ScopeError) as e:
            ls.stage_run(self.config, self.config_path, self.outdir, self.bench, self.population,
                         self.baseline, self.representation, "something_else", 1, None, None)
        self.assertIn("unknown arm", str(e.exception))

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / "explain_generalisation_drop.tsv"
            copy.write_text("antimicrobial\tholdout_strategy\n", encoding="utf-8")
            with self.assertRaises(ls.UpstreamError) as e:
                ls.check_upstream(self.config, self.bench, Path(tmp), self.representation, self.baseline)
            self.assertIn("explain_generalisation_drop_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ls.UpstreamError) as e:
                ls.upstream_block(self.bench, Path(tmp), self.representation, self.baseline)
            self.assertIn("explain_generalisation_drop", str(e.exception))

    def test_the_published_check_catches_a_changed_correlation(self):
        if not self.expected_rho:
            self.skipTest("this study gives neither variable a correlation")
        with patch.object(ls, "PUBLISHED_RHO", self.expected_rho):
            config = {**self.config, "published_correlations":
                      {k: v + 0.2 for k, v in self.expected_rho.items()}}
            with self.assertRaises(ls.UpstreamError) as e:
                ls.published_variables(config, self.bench, self.dec, self.population, self.baseline)
            self.assertIn("differs from the published", str(e.exception))


class CommandLineTests(unittest.TestCase):
    def test_run_needs_an_arm_and_packing_needs_the_pilot(self):
        base = ["--benchmark", "b", "--population", "p", "--baseline", "l", "--outdir", "o"]
        with patch("sys.stderr"):
            with self.assertRaises(SystemExit):
                ls.main(["run", *base])
            with self.assertRaises(SystemExit):
                ls.main(["run", *base, "--arm", "excluded", "--memory-gb", "4"])
            with self.assertRaises(SystemExit):
                ls.main(["report", *base])

    def test_freeze_needs_the_two_optional_directories(self):
        for missing in ("--decomposition", "--representation"):
            argv = ["freeze", "--benchmark", "b", "--population", "p", "--baseline", "l", "--outdir", "o",
                    "--decomposition", "d", "--representation", "r"]
            del argv[argv.index(missing) + 1]
            argv.remove(missing)
            with self.assertRaises(SystemExit):
                with patch("sys.stderr"):
                    ls.main(argv)


if __name__ == "__main__":
    unittest.main()
