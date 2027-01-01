"""Offline tests for the gap correlation structure analysis (synthetic drug and holdout pairs)."""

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
spec = importlib.util.spec_from_file_location("gap_correlation_structure",
                                              ROOT / "bin/gap_correlation_structure.py")
gcs = importlib.util.module_from_spec(spec)
sys.modules["gap_correlation_structure"] = gcs
spec.loader.exec_module(gcs)
NA = gcs.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


PAIR_FIELDS = ("antimicrobial", "holdout_strategy", "test_N", "test_R", gcs.RESPONSE, *gcs.PREDICTORS)


def pair(drug, design, gap, mechanism=None, lineage=None, **rest):
    """One row of explain_generalisation_drop.tsv. Unset predictors are NA, as the decomposition writes them."""
    row = {k: NA for k in PAIR_FIELDS}
    row.update({"antimicrobial": drug, "holdout_strategy": design, "test_N": "40", "test_R": "20",
                gcs.RESPONSE: f"{gap:.6f}"})
    if mechanism is not None:
        row["unseen_mechanism_fraction"] = f"{mechanism:.6f}"
    if lineage is not None:
        row["lineage_shift"] = f"{lineage:.6f}"
    row.update({k: (v if isinstance(v, str) else f"{v:.6f}") for k, v in rest.items()})
    return row


def monotone_pairs(n=12, design="lineage", drugs=None):
    """Pairs whose gap rises with the mechanism predictor and falls with the lineage one, so rho is +1 and -1."""
    drugs = drugs or [f"drug{i:02d}" for i in range(n)]
    return [pair(drugs[i], design, 0.01 * i, mechanism=0.05 * i, lineage=-0.02 * i) for i in range(n)]


def noisy_pairs(n=12, design="lineage"):
    """Pairs whose gap rises with the predictor but not monotonically, so resamples give different rho."""
    bumps = [0.0, 0.03, -0.02, 0.01, -0.04, 0.02, 0.0, -0.01, 0.03, -0.03, 0.01, 0.02]
    return [pair(f"drug{i:02d}", design, 0.01 * i + bumps[i % len(bumps)], mechanism=0.05 * i)
            for i in range(n)]


def write_upstream(root, pairs, drop_rows=None, fold_rows=None):
    """A benchmark and a decomposition directory holding only the five files the stage pins."""
    bench, dec = Path(root) / "benchmark", Path(root) / "decomposition"
    bench.mkdir(parents=True, exist_ok=True)
    dec.mkdir(parents=True, exist_ok=True)
    gcs.gb.write_json(bench / "benchmark_manifest.json", {"cohort_id": "ecoli_research_v1"})
    gcs.gb.write_json(dec / "error_decomposition_manifest.json", {"analysis_version": "error_decomposition_v1"})
    gcs.write_tsv(bench / "generalisation_drop.tsv", ("antimicrobial", "holdout_strategy", "delta_AUROC"),
                  drop_rows if drop_rows is not None
                  else [{k: r[k] for k in ("antimicrobial", "holdout_strategy", "delta_AUROC")} for r in pairs])
    gcs.write_tsv(bench / "fold_metrics.tsv", ("task_id", "AUROC"),
                  fold_rows if fold_rows is not None else [{"task_id": "t1", "AUROC": "0.9"}])
    gcs.write_tsv(dec / "explain_generalisation_drop.tsv", PAIR_FIELDS, pairs)
    return bench, dec


def frozen_config(root, pairs, **overrides):
    """A config frozen against the upstream in root, with the bootstrap cut down so the tests stay quick."""
    bench, dec = write_upstream(root, pairs)
    config_path = Path(root) / "config.json"
    gcs.stage_freeze(config_path, bench, dec)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    config["bootstrap"].update({"replicates": 25})
    config["permutation"].update({"replicates": 25})
    config.update(overrides)
    gcs.pop.write_json_atomic(config_path, config)
    return config, config_path, bench, dec


class PathsAndDesignTests(unittest.TestCase):
    def test_paths_are_under_the_outdir(self):
        p = gcs.paths(Path("/tmp/out"))
        self.assertEqual(p["root"], Path("/tmp/out"))
        for key in ("manifest", "pairs", "report", "summary"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))

    def test_design_records_the_frozen_choices(self):
        d = gcs.design("1.0.0")
        self.assertEqual(d["analysis_version"], gcs.ANALYSIS_VERSION)
        self.assertEqual(d["config_version"], "1.0.0")
        self.assertEqual(d["cohort"], "common")
        self.assertEqual(d["response"], "delta_AUROC")
        self.assertEqual(tuple(d["predictors"]), gcs.PREDICTORS)
        self.assertEqual(tuple(d["designs"]), gcs.DESIGNS)
        self.assertEqual(tuple(d["shrinking_training_designs"]), gcs.SHRINKING)
        self.assertEqual(d["published"], dict(gcs.PUBLISHED))
        self.assertEqual(d["bootstrap"]["primary_unit"], "antimicrobial")
        self.assertEqual(d["bootstrap"]["secondary_unit"], "pair")
        self.assertEqual(d["permutation"]["shuffled"], "delta_AUROC")
        self.assertTrue(d["decision_record"].endswith("0014-ecoli-gap-correlation-structure.md"))

    def test_the_subsets_cover_every_design_plus_the_three_pooled_ones(self):
        names = [name for name, _ in gcs.SUBSETS]
        self.assertEqual(names[:3], ["all", "lineage_removed", "shrinking_training"])
        self.assertEqual(names[3:], [f"design_{d}" for d in gcs.DESIGNS])

    def test_each_subset_filter_keeps_what_its_name_says(self):
        rows = [pair("a", d, 0.1) for d in gcs.DESIGNS]
        picked = {name: [r["holdout_strategy"] for r in rows if keep is None or keep(r)]
                  for name, keep in gcs.SUBSETS}
        self.assertEqual(picked["all"], list(gcs.DESIGNS))
        self.assertNotIn("lineage", picked["lineage_removed"])
        self.assertEqual(sorted(picked["shrinking_training"]), sorted(gcs.SHRINKING))
        for d in gcs.DESIGNS:
            self.assertEqual(picked[f"design_{d}"], [d])


class UpstreamTests(unittest.TestCase):
    def test_missing_input_names_the_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            bench, dec = write_upstream(tmp, monotone_pairs())
            (dec / "explain_generalisation_drop.tsv").unlink()
            with self.assertRaises(gcs.UpstreamError) as e:
                gcs.upstream_block(bench, dec)
            self.assertIn("explain_generalisation_drop", str(e.exception))

    def test_block_hashes_every_input(self):
        with tempfile.TemporaryDirectory() as tmp:
            bench, dec = write_upstream(tmp, monotone_pairs())
            block = gcs.upstream_block(bench, dec)
            self.assertEqual(block["explain_generalisation_drop_sha256"],
                             sha(dec / "explain_generalisation_drop.tsv"))
            self.assertEqual(len([k for k in block if k.endswith("_sha256")]), 5)

    def test_a_changed_input_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            config, config_path, bench, dec = frozen_config(tmp, monotone_pairs())
            self.assertEqual(gcs.check_upstream(config, bench, dec)["benchmark_manifest_sha256"],
                             sha(bench / "benchmark_manifest.json"))
            gcs.write_tsv(bench / "fold_metrics.tsv", ("task_id", "AUROC"), [{"task_id": "t2", "AUROC": "0.8"}])
            with self.assertRaises(gcs.UpstreamError) as e:
                gcs.check_upstream(config, bench, dec)
            self.assertIn("fold_metrics_sha256", str(e.exception))


class ScopeTests(unittest.TestCase):
    def test_a_missing_column_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            _, dec = write_upstream(tmp, monotone_pairs())
            fields = [f for f in PAIR_FIELDS if f != "mutation_shift"]
            rows = [{k: r[k] for k in fields} for r in monotone_pairs()]
            gcs.write_tsv(dec / "explain_generalisation_drop.tsv", fields, rows)
            with self.assertRaises(gcs.ScopeError) as e:
                gcs.load_pairs(dec)
            self.assertIn("mutation_shift", str(e.exception))

    def test_value_reads_numbers_and_treats_the_blanks_as_absent(self):
        row = {"a": "0.25", "b": NA, "c": "", "d": None}
        self.assertEqual(gcs.value(row, "a"), 0.25)
        for key in ("b", "c", "d", "missing"):
            self.assertIsNone(gcs.value(row, key))

    def test_scope_counts_pairs_by_design_and_by_drug(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(6) + [pair("drug00", "country", 0.2)]
            config, _, _, dec = frozen_config(tmp, pairs)
            scope = gcs.check_scope(config, gcs.load_pairs(dec))
            self.assertEqual(scope["pairs"], 7)
            self.assertEqual(scope["antimicrobials"], 6)
            self.assertEqual(scope["pairs_by_design"], {"country": 1, "lineage": 6})
            self.assertEqual(scope["pairs_per_drug"]["drug00"], 2)

    def test_an_unknown_design_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(5) + [pair("drugX", "season", 0.2)]
            config, _, _, dec = frozen_config(tmp, pairs)
            with self.assertRaises(gcs.ScopeError) as e:
                gcs.check_scope(config, gcs.load_pairs(dec))
            self.assertIn("season", str(e.exception))

    def test_a_pair_without_a_gap_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(5)
            pairs[2][gcs.RESPONSE] = NA
            config, _, _, dec = frozen_config(tmp, pairs)
            with self.assertRaises(gcs.ScopeError) as e:
                gcs.check_scope(config, gcs.load_pairs(dec))
            self.assertIn("drug02/lineage", str(e.exception))


class StatisticsTests(unittest.TestCase):
    def test_rho_is_one_and_minus_one_on_the_monotone_pairs(self):
        rows = monotone_pairs(10)
        n, rho = gcs.rho_of(rows, "unseen_mechanism_fraction")
        self.assertEqual(n, 10)
        self.assertAlmostEqual(rho, 1.0)
        n, rho = gcs.rho_of(rows, "lineage_shift")
        self.assertEqual(n, 10)
        self.assertAlmostEqual(rho, -1.0)

    def test_fewer_than_five_usable_pairs_gives_no_rho(self):
        rows = monotone_pairs(4)
        n, rho = gcs.rho_of(rows, "unseen_mechanism_fraction")
        self.assertEqual(n, 4)
        self.assertIsNone(rho)

    def test_a_predictor_the_decomposition_left_out_gives_no_rho(self):
        rows = monotone_pairs(10)
        n, rho = gcs.rho_of(rows, "mutation_shift")
        self.assertEqual((n, rho), (0, None))
        self.assertEqual(gcs.usable(rows, "mutation_shift"), [])

    def test_usable_drops_the_rows_without_the_predictor(self):
        rows = monotone_pairs(8)
        rows[3]["unseen_mechanism_fraction"] = NA
        use = gcs.usable(rows, "unseen_mechanism_fraction")
        self.assertEqual(len(use), 7)
        self.assertNotIn("drug03", [r["antimicrobial"] for r in use])

    def test_the_bootstrap_is_reproducible_and_differs_between_units(self):
        rows = noisy_pairs(12) + noisy_pairs(12, "country")
        by_drug = gcs.bootstrap_rho(rows, "unseen_mechanism_fraction", "antimicrobial", 30, 7)
        again = gcs.bootstrap_rho(rows, "unseen_mechanism_fraction", "antimicrobial", 30, 7)
        by_pair = gcs.bootstrap_rho(rows, "unseen_mechanism_fraction", "pair", 30, 7)
        self.assertEqual(by_drug, again)
        self.assertLessEqual(len(by_drug), 30)
        self.assertTrue(all(-1.0 <= v <= 1.0 for v in by_drug))
        self.assertNotEqual(by_drug, by_pair)
        self.assertGreater(len(set(by_drug)), 1)

    def test_the_bootstrap_draws_whole_drugs_when_asked_to(self):
        """Two pairs per drug: drawing drugs can only ever produce an even number of rows."""
        rows = [pair(f"drug{i:02d}", d, 0.01 * i, mechanism=0.05 * i)
                for i in range(8) for d in ("lineage", "country")]
        sizes = []
        with patch.object(gcs, "rho_of", side_effect=lambda s, p: sizes.append(len(s)) or (len(s), 0.5)):
            gcs.bootstrap_rho(rows, "unseen_mechanism_fraction", "antimicrobial", 5, 11)
        self.assertEqual(sizes, [16] * 5)

    def test_a_degenerate_resample_is_dropped_from_the_draws(self):
        """A resample of one drug has no spread, so it yields no rho and must not enter the interval."""
        rows = monotone_pairs(6)
        with patch.object(gcs, "rho_of", side_effect=[(6, None), (6, 0.5), (6, None), (6, 0.25), (6, 0.75)]):
            draws = gcs.bootstrap_rho(rows, "unseen_mechanism_fraction", "pair", 5, 3)
        self.assertEqual(draws, [0.5, 0.25, 0.75])

    def test_the_permutation_share_separates_a_real_correlation_from_a_flat_one(self):
        strong = gcs.permutation_share(monotone_pairs(12), "unseen_mechanism_fraction", 1.0, 200, 5)
        self.assertLess(strong, 0.05)
        weak = gcs.permutation_share(monotone_pairs(12), "unseen_mechanism_fraction", 0.0, 200, 5)
        self.assertEqual(weak, 1.0)

    def test_the_permutation_share_counts_a_shuffle_that_only_rounding_separates(self):
        rows = monotone_pairs(10)
        self.assertEqual(gcs.permutation_share(rows, "unseen_mechanism_fraction", 1.0 + gcs.ROUNDING / 2, 20, 2),
                         gcs.permutation_share(rows, "unseen_mechanism_fraction", 1.0, 20, 2))

    def test_the_permutation_share_ignores_a_shuffle_without_a_rho(self):
        rows = monotone_pairs(10)
        with patch.object(gcs, "rho_of", side_effect=[(10, None), (10, 1.0), (10, 0.0), (10, None)]):
            self.assertEqual(gcs.permutation_share(rows, "unseen_mechanism_fraction", 1.0, 4, 1), 0.25)

    def test_the_interval_needs_at_least_two_draws(self):
        self.assertEqual(gcs.interval([], 0.95), (None, None))
        self.assertEqual(gcs.interval([0.5], 0.95), (None, None))
        lo, hi = gcs.interval([0.0, 0.25, 0.5, 0.75, 1.0], 0.5)
        self.assertAlmostEqual(lo, 0.25)
        self.assertAlmostEqual(hi, 0.75)


class StageTests(unittest.TestCase):
    def test_freeze_writes_the_design_and_the_upstream_hashes(self):
        with tempfile.TemporaryDirectory() as tmp:
            bench, dec = write_upstream(tmp, monotone_pairs())
            config_path = Path(tmp) / "config.json"
            out = gcs.stage_freeze(config_path, bench, dec)
            self.assertEqual(out["config_sha256"], sha(config_path))
            config = json.loads(config_path.read_text(encoding="utf-8"))
            self.assertEqual(config["config_version"], gcs.CONFIG_VERSION)
            self.assertEqual(config["upstream"]["fold_metrics_sha256"], sha(bench / "fold_metrics.tsv"))

    def test_check_writes_the_pair_scope_and_the_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(6)
            config, config_path, bench, dec = frozen_config(tmp, pairs)
            outdir = Path(tmp) / "out"
            scope = gcs.stage_check(config, config_path, outdir, bench, dec)
            p = gcs.paths(outdir)
            self.assertEqual(scope["pairs"], 6)
            written = gcs.ed.read_tsv(p["pairs"])
            self.assertEqual(len(written), 6)
            self.assertEqual(list(written[0]), list(PAIR_FIELDS))
            manifest = json.loads(p["manifest"].read_text(encoding="utf-8"))
            self.assertEqual(manifest["builder_version"], gcs.VERSION)
            self.assertEqual(manifest["pair_scope_sha256"], sha(p["pairs"]))
            self.assertEqual(manifest["pairs"], 6)

    def test_report_covers_every_subset_and_predictor(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = (monotone_pairs(8, "lineage")
                     + monotone_pairs(8, "country", [f"c{i:02d}" for i in range(8)])
                     + monotone_pairs(6, "temporal", [f"t{i:02d}" for i in range(6)]))
            config, config_path, bench, dec = frozen_config(tmp, pairs)
            outdir = Path(tmp) / "out"
            published = {"unseen_mechanism_fraction": 1.0, "lineage_shift": -1.0}
            with patch.object(gcs, "PUBLISHED", published):
                out = gcs.stage_report(config, config_path, outdir, bench, dec)
            self.assertEqual(out["rows"], len(gcs.SUBSETS) * len(gcs.PREDICTORS))
            self.assertEqual(out["published_values_reproduced"], published)
            self.assertEqual(out["pairs_by_subset"]["all"], 22)
            self.assertEqual(out["pairs_by_subset"]["lineage_removed"], 14)
            self.assertEqual(out["pairs_by_subset"]["design_project"], 0)
            rows = {(r["subset"], r["predictor"]): r for r in gcs.ed.read_tsv(gcs.paths(outdir)["report"])}
            top = rows[("all", "unseen_mechanism_fraction")]
            self.assertAlmostEqual(float(top["rho"]), 1.0)
            self.assertAlmostEqual(float(top["published_rho"]), 1.0)
            self.assertEqual(top["status"], "complete")
            self.assertEqual(top["n_drugs"], "22")
            self.assertNotEqual(top["rho_ci_lower_by_drug"], NA)
            self.assertNotEqual(top["rho_ci_lower_by_pair"], NA)
            self.assertEqual(rows[("design_lineage", "unseen_mechanism_fraction")]["published_rho"], NA)
            empty = rows[("design_project", "unseen_mechanism_fraction")]
            self.assertEqual((empty["status"], empty["n_pairs"], empty["rho"]), ("too_few_pairs", "0", NA))
            absent = rows[("all", "mutation_shift")]
            self.assertEqual((absent["status"], absent["rho"]), ("too_few_pairs", NA))

    def test_report_stops_when_a_published_value_is_not_reproduced(self):
        with tempfile.TemporaryDirectory() as tmp:
            config, config_path, bench, dec = frozen_config(tmp, monotone_pairs(8))
            with patch.object(gcs, "PUBLISHED", {"unseen_mechanism_fraction": 0.5}):
                with self.assertRaises(gcs.ScopeError) as e:
                    gcs.stage_report(config, config_path, Path(tmp) / "out", bench, dec)
            self.assertIn("differs from the published 0.5", str(e.exception))

    def test_a_rho_that_only_rounding_separates_is_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            config, config_path, bench, dec = frozen_config(tmp, monotone_pairs(8))
            with patch.object(gcs, "PUBLISHED", {"unseen_mechanism_fraction": 1.0 - gcs.ROUNDING / 2}):
                out = gcs.stage_report(config, config_path, Path(tmp) / "out", bench, dec)
            self.assertIn("unseen_mechanism_fraction", out["published_values_reproduced"])


class CommandTests(unittest.TestCase):
    def run_stage(self, stage, config_path, outdir, bench, dec):
        return gcs.main([stage, "--benchmark", str(bench), "--decomposition", str(dec),
                         "--outdir", str(outdir), "--config", str(config_path)])

    def test_every_stage_runs_from_the_command_line(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(8)
            bench, dec = write_upstream(tmp, pairs)
            config_path, outdir = Path(tmp) / "config.json", Path(tmp) / "out"
            self.assertEqual(self.run_stage("freeze", config_path, outdir, bench, dec), 0)
            config = json.loads(config_path.read_text(encoding="utf-8"))
            config["bootstrap"]["replicates"] = 10
            config["permutation"]["replicates"] = 10
            gcs.pop.write_json_atomic(config_path, config)
            self.assertEqual(self.run_stage("check", config_path, outdir, bench, dec), 0)
            with patch.object(gcs, "PUBLISHED", {"unseen_mechanism_fraction": 1.0}):
                self.assertEqual(self.run_stage("report", config_path, outdir, bench, dec), 0)
            for key in ("manifest", "pairs", "report", "summary"):
                self.assertTrue(gcs.paths(outdir)[key].exists(), key)

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            pairs = monotone_pairs(8)
            config, config_path, bench, dec = frozen_config(tmp, pairs)
            config["config_version"] = "0.9.0"
            gcs.pop.write_json_atomic(config_path, config)
            with self.assertRaises(gcs.ScopeError) as e:
                self.run_stage("check", config_path, Path(tmp) / "out", bench, dec)
            self.assertIn("0.9.0", str(e.exception))


if __name__ == "__main__":
    unittest.main()
