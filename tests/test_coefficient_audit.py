"""Offline tests for the coefficient audit (synthetic columns and indicators, and the study for the stages)."""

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

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
sys.path.insert(0, str(ROOT / "tests"))
spec = importlib.util.spec_from_file_location("coefficient_audit", ROOT / "bin/coefficient_audit.py")
ca = importlib.util.module_from_spec(spec)
sys.modules["coefficient_audit"] = ca  # process-pool workers pickle its functions
spec.loader.exec_module(ca)
gb, ed, pop = ca.gb, ca.ed, ca.pop
NA = ca.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def vec(bits):
    return np.array([int(b) for b in bits], dtype=np.int8)


def column(coefficient, phi_det=0.0, phi_lin=0.0, dets=NA, positional_drug=False, cut=0.5):
    return {"column": 1, "coefficient": coefficient, "positional_determinants": dets,
            "positional_drug": positional_drug, "phi_determinant": phi_det,
            "phi_determinant_name": NA, "phi_lineage": phi_lin, "phi_lineage_st": NA,
            "feature_class": ca.classify(phi_det, phi_lin, cut)}


class PhiTests(unittest.TestCase):
    def test_a_column_that_matches_an_indicator_exactly_has_phi_one(self):
        a = vec("11110000")
        self.assertAlmostEqual(ca.phi(a, a), 1.0)
        self.assertAlmostEqual(ca.phi(a, vec("00001111")), -1.0)

    def test_a_constant_vector_has_no_association(self):
        a = vec("11110000")
        self.assertEqual(ca.phi(a, vec("11111111")), 0.0)
        self.assertEqual(ca.phi(a, vec("00000000")), 0.0)
        self.assertEqual(ca.phi(vec("11111111"), a), 0.0)

    def test_phi_matches_the_hand_computed_value(self):
        # 8 isolates, both present in 3, a present in 4, b present in 4
        a, b = vec("11110000"), vec("11100001")
        n, sa, sb, both = 8, 4, 4, 3
        want = (both * n - sa * sb) / ((sa * (n - sa) * sb * (n - sb)) ** 0.5)
        self.assertAlmostEqual(ca.phi(a, b), want)

    def test_phi_does_not_overflow_on_a_wide_co_occurrence(self):
        """An int8 dot product would wrap past 127 co-occurrences; this pair shares 200."""
        a = np.ones(300, dtype=np.int8)
        a[200:] = 0
        b = a.copy()
        self.assertAlmostEqual(ca.phi(a, b), 1.0)

    def test_best_phi_reports_the_strongest_indicator_by_name(self):
        a = vec("11110000")
        indicators = {"weak": vec("10100000"), "strong": vec("00001111")}
        value, name = ca.best_phi(a, indicators)
        self.assertAlmostEqual(value, 1.0)
        self.assertEqual(name, "strong")

    def test_best_phi_with_no_indicator_at_all(self):
        self.assertEqual(ca.best_phi(vec("1100"), {}), (0.0, NA))

    def test_classify_covers_the_four_cases(self):
        self.assertEqual(ca.classify(0.9, 0.9, 0.5), "both")
        self.assertEqual(ca.classify(0.9, 0.1, 0.5), "determinant_tracking")
        self.assertEqual(ca.classify(0.1, 0.9, 0.5), "lineage_tracking")
        self.assertEqual(ca.classify(0.1, 0.1, 0.5), "neither")
        self.assertEqual(ca.classify(0.5, 0.5, 0.5), "both")


class ShareTests(unittest.TestCase):
    def test_the_shares_split_the_absolute_weight_by_class(self):
        record = {"columns": [column(2.0, phi_det=0.9), column(-1.0, phi_lin=0.9),
                              column(1.0, phi_det=0.9, phi_lin=0.9), column(-2.0)]}
        s = ca.shares(record)
        self.assertEqual(s["abs_weight"], 6.0)
        self.assertEqual(s["positive_abs_weight"], 3.0)
        self.assertEqual(s["negative_abs_weight"], 3.0)
        # the shares are written to four decimals
        self.assertEqual(s["share_determinant_tracking"], round(2 / 6, 4))
        self.assertEqual(s["share_lineage_tracking"], round(1 / 6, 4))
        self.assertEqual(s["share_both"], round(1 / 6, 4))
        self.assertEqual(s["share_neither"], round(2 / 6, 4))
        self.assertEqual(s["share_determinant_tracking_positive"], round(2 / 3, 4))
        self.assertEqual(s["share_lineage_tracking_positive"], 0.0)

    def test_the_shares_count_the_positionally_attributed_columns(self):
        record = {"columns": [column(1.0, dets="blaTEM-1", positional_drug=True),
                              column(1.0, dets="acrF"), column(1.0)]}
        s = ca.shares(record)
        self.assertEqual((s["positional_any"], s["positional_drug"]), (2, 1))

    def test_a_fit_with_no_weight_at_all_leaves_the_shares_blank(self):
        s = ca.shares({"columns": []})
        self.assertEqual(s["abs_weight"], 0)
        for cls in ("determinant_tracking", "lineage_tracking", "both", "neither"):
            self.assertEqual(s[f"share_{cls}"], NA)
            self.assertEqual(s[f"share_{cls}_positive"], NA)

    def test_a_fit_with_only_negative_weight_has_no_positive_share(self):
        s = ca.shares({"columns": [column(-1.0, phi_det=0.9)]})
        self.assertEqual(s["share_determinant_tracking"], 1.0)
        self.assertEqual(s["share_determinant_tracking_positive"], NA)

    def test_the_drug_class_separates_the_quinolones(self):
        config = {"fluoroquinolones": list(ca.FLUOROQUINOLONES)}
        self.assertEqual(ca.drug_class("ciprofloxacin", config), "fluoroquinolone")
        self.assertEqual(ca.drug_class("ampicillin", config), "acquired_gene")


class InputTests(unittest.TestCase):
    def test_paths_sit_under_the_outdir(self):
        p = ca.paths(Path("/tmp/out"))
        for key in ("manifest", "scope", "fits", "run_record", "per_fit", "per_drug", "top", "summary"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))

    def test_design_pins_the_attribution_rule(self):
        d = ca.design("1.0.0")
        self.assertEqual(d["attribution"]["phi_cut"], ca.PHI_CUT)
        self.assertEqual(d["attribution"]["minimum_st_isolates"], ca.MIN_ST_ISOLATES)
        self.assertEqual(tuple(d["audited_strategies"]), ca.AUDITED_STRATEGIES)
        self.assertEqual(tuple(d["fluoroquinolones"]), ca.FLUOROQUINOLONES)
        self.assertEqual(d["top_features_per_fit"], ca.TOP_FEATURES)
        self.assertIn("vocabulary_sha256", d["refit_must_match"])
        self.assertTrue(d["decision_record"].endswith("0015-ecoli-coefficient-audit.md"))

    def test_resolve_leaves_an_absolute_path_alone(self):
        self.assertEqual(ca.resolve("/tmp/x"), Path("/tmp/x"))
        self.assertEqual(ca.resolve("bin"), ROOT / "bin")

    def test_audited_tasks_keep_the_audited_strategies_of_the_cohort(self):
        def task(cohort, strategy, fold):
            return {"task_id": f"{cohort}__amp__{strategy}__{fold}", "cohort": cohort,
                    "strategy": strategy, "antimicrobial": "amp", "fold": fold}
        tasks = [task("common", "country", "AU"), task("common", "random", "fold1"),
                 task("common", "lineage", "ST1"), task("maximal", "random", "fold1")]
        config = {"cohort": "common", "audited_strategies": list(ca.AUDITED_STRATEGIES)}
        out = ca.audited_tasks(config, tasks)
        self.assertEqual([t["strategy"] for t in out], ["country", "random"])

    def test_positional_columns_maps_columns_to_determinants_and_drugs(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            path = d / "determinant_capture.tsv.gz"
            with gzip.open(path, "wt", newline="") as h:
                h.write("isolate_id\tdeterminant\tcolumns\tstatus\n")
                h.write("A\tblaTEM-1\t3;7\tcaptured\n")
                h.write("B\tblaTEM-1\t7\tcaptured\n")
                h.write("C\tgyrA_S83L\tNA\tnot_encoded\n")
                h.write("D\tacrF\t\tnot_encoded\n")
            catalogue = d / "catalogue.tsv"
            gb.write_tsv(catalogue, ("antimicrobial", "determinant"),
                         [{"antimicrobial": "ampicillin", "determinant": "blaTEM-1"},
                          {"antimicrobial": "amoxicillin", "determinant": "blaTEM-1"}])
            by_column, drugs_of = ca.positional_columns(d, catalogue)
            self.assertEqual(by_column, {3: {"blaTEM-1"}, 7: {"blaTEM-1"}})
            self.assertEqual(drugs_of["blaTEM-1"], {"ampicillin", "amoxicillin"})

    def test_carriage_and_lineage_read_the_calls_and_the_sequence_types(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            gb.write_tsv(d / "genotype_phenotype_endpoints.tsv",
                         ("isolate_id", "antimicrobial", "determinant_ids", "mlst_st"),
                         [{"isolate_id": "A", "antimicrobial": "amp", "determinant_ids": "blaTEM-1;acrF",
                           "mlst_st": "131"},
                          {"isolate_id": "B", "antimicrobial": "amp", "determinant_ids": NA, "mlst_st": "10"},
                          {"isolate_id": "C", "antimicrobial": "amp", "determinant_ids": "", "mlst_st": NA}])
            carriage, st = ca.carriage_and_lineage(d)
            self.assertEqual(carriage, {("A", "amp"): {"blaTEM-1", "acrF"}})
            self.assertEqual(st, {"A": "131", "B": "10"})

    def test_frozen_task_records_keep_the_successful_fits(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "tasks"
            d.mkdir()
            gb.write_json(d / "a.json", {"task_id": "a", "status": "success", "C": 0.1})
            gb.write_json(d / "b.json", {"task_id": "b", "status": "failed"})
            out = ca.frozen_task_records(Path(tmp))
            self.assertEqual(list(out), ["a"])


# ------------------------------------------------------------ end-to-end on the synthetic study

def add_sequence_types(baseline, size=75):
    """Give the endpoints a sequence type, which this study's population build does not carry."""
    path = Path(baseline) / "genotype_phenotype_endpoints.tsv"
    rows = pop.read_tsv(path)
    isolates = sorted({r["isolate_id"] for r in rows})
    st_of = {iso: f"ST{1 + i // size}" for i, iso in enumerate(isolates)}
    for r in rows:
        r["mlst_st"] = st_of[r["isolate_id"]]
    gb.write_tsv(path, (*tuple(k for k in rows[0] if k != "mlst_st"), "mlst_st"), rows)
    names = [line.split("  ")[1].strip() for line in (Path(baseline) / "SHA256SUMS").read_text().splitlines()]
    (Path(baseline) / "SHA256SUMS").write_text("".join(f"{sha(Path(baseline) / x)}  {x}\n" for x in names))
    return st_of


class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study: each audited fit refitted and checked against its
    frozen record, then its non-zero columns attributed to determinants or to sequence types."""

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_decomposition_study()
        root = cls.root = study.root
        cls.bench, cls.dec = study.study.out, study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        cls.st_of = add_sequence_types(cls.baseline)
        cls.outdir = root / "coefficient_audit"
        cls.config_path = root / "coefficient_audit.json"
        cls.upstream_files = dict(ca.UPSTREAM_FILES)
        ca.UPSTREAM_FILES["generalisation_config"] = str(study.study.config_path)
        ca.UPSTREAM_FILES["mechanism_catalogue"] = str(root / "catalogue.tsv")
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--benchmark", str(cls.bench), "--decomposition", str(cls.dec),
                      "--population", str(cls.population), "--baseline", str(cls.baseline)]
        cls.codes = {}
        with patch("sys.stdout"):
            cls.codes["freeze"] = ca.main(["freeze", *cls.common])
            cls.codes["check"] = ca.main(["check", *cls.common])
            cls.codes["run"] = ca.main(["run", *cls.common])
            cls.codes["report"] = ca.main(["report", *cls.common])
        cls.config = json.loads(cls.config_path.read_text(encoding="utf-8"))

    @classmethod
    def tearDownClass(cls):
        ca.UPSTREAM_FILES.clear()
        ca.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def read(self, key):
        return pop.read_tsv(ca.paths(self.outdir)[key])

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_the_scope_is_the_audited_strategies_of_the_common_cohort(self):
        manifest = json.loads(ca.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        rows = self.read("scope")
        self.assertEqual(manifest["audited_fits"], len(rows))
        self.assertEqual(set(manifest["by_strategy"]), set(ca.AUDITED_STRATEGIES))
        self.assertEqual({r["split_strategy"] for r in rows}, set(ca.AUDITED_STRATEGIES))
        self.assertGreater(manifest["positionally_attributable_columns"], 0)
        self.assertGreater(manifest["determinants_with_columns"], 0)
        self.assertGreater(manifest["matrix_columns"], 0)

    def test_every_audited_fit_reproduced_its_frozen_record(self):
        record = json.loads(ca.paths(self.outdir)["run_record"].read_text(encoding="utf-8"))
        self.assertEqual(record["counts"].get("success", 0) + record["counts"].get("reused", 0),
                         record["audited_fits"])
        frozen = ca.frozen_task_records(self.bench)
        for path in sorted(ca.paths(self.outdir)["fits"].glob("*.json")):
            fit = json.loads(path.read_text(encoding="utf-8"))
            want = frozen[fit["task_id"]]
            for key in self.config["refit_must_match"]:
                self.assertEqual(fit[key], want[key], f"{fit['task_id']} {key}")

    def test_a_second_run_reuses_the_audited_fits(self):
        with patch("sys.stdout"):
            out = ca.stage_run(self.config, self.config_path, self.outdir, self.bench, self.dec,
                               self.population, self.baseline, 1, None, None)
        self.assertEqual(out["counts"], {"reused": out["audited_fits"]})

    def test_the_columns_carry_the_attribution_of_each_non_zero_weight(self):
        fits = [json.loads(p.read_text(encoding="utf-8"))
                for p in sorted(ca.paths(self.outdir)["fits"].glob("*.json"))]
        self.assertTrue(fits)
        classes = Counter(c["feature_class"] for f in fits for c in f["columns"])
        self.assertTrue(set(classes) <= {"determinant_tracking", "lineage_tracking", "both", "neither"})
        self.assertTrue(any(f["sequence_types_tested"] for f in fits))
        self.assertTrue(any(f["determinants_in_training"] for f in fits))
        for f in fits:
            self.assertEqual(len(f["columns"]), f["nonzero_coefficients"])

    def test_the_report_writes_a_row_per_fit_per_drug_and_per_largest_weight(self):
        per_fit = self.read("per_fit")
        self.assertEqual(len(per_fit), len(list(ca.paths(self.outdir)["fits"].glob("*.json"))))
        per_drug = self.read("per_drug")
        self.assertEqual({r["split_strategy"] for r in per_drug}, set(ca.AUDITED_STRATEGIES))
        self.assertTrue(all(r["drug_class"] in ("fluoroquinolone", "acquired_gene") for r in per_drug))
        top = self.read("top")
        self.assertTrue(top)
        for row in top:
            self.assertLessEqual(int(row["rank"]), ca.TOP_FEATURES)
        summary = json.loads(ca.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(summary["fits"], len(per_fit))
        self.assertTrue(summary["contrast"])

    def test_the_largest_weights_are_ranked_by_absolute_coefficient(self):
        top = self.read("top")
        groups = {}
        for row in top:
            key = (row["antimicrobial"], row["split_strategy"], row["fold_or_holdout_id"])
            groups.setdefault(key, []).append(row)
        for rows in groups.values():
            sizes = [abs(float(r["coefficient"])) for r in rows]
            self.assertEqual(sizes, sorted(sizes, reverse=True))

    def test_the_report_needs_the_run_first(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ca.ScopeError) as e:
                ca.stage_report(self.config, self.config_path, Path(tmp), self.bench, self.dec,
                                self.baseline)
            self.assertIn("run the run stage first", str(e.exception))

    def test_a_refit_that_does_not_match_its_frozen_record_stops_the_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            frozen = ca.frozen_task_records(self.bench)
            doctored = {k: {**v, "C": 99.0} for k, v in frozen.items()}
            with patch.object(ca, "frozen_task_records", lambda b: doctored), patch("sys.stdout"):
                with self.assertRaises(ca.RefitMismatch) as e:
                    ca.stage_run(self.config, self.config_path, out, self.bench, self.dec,
                                 self.population, self.baseline, 1, 1, None)
            self.assertIn("C refit", str(e.exception))

    def test_a_task_without_a_frozen_record_stops_the_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            with patch.object(ca, "frozen_task_records", lambda b: {}), patch("sys.stdout"):
                with self.assertRaises(ca.ScopeError) as e:
                    ca.stage_run(self.config, self.config_path, out, self.bench, self.dec,
                                 self.population, self.baseline, 1, 1, None)
            self.assertIn("no frozen task record", str(e.exception))

    def test_the_run_can_be_limited_and_filtered(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            with patch("sys.stdout"):
                limited = ca.stage_run(self.config, self.config_path, out, self.bench, self.dec,
                                       self.population, self.baseline, 1, 2, None)
            self.assertEqual(limited["audited_fits"], 2)
            with patch("sys.stdout"):
                filtered = ca.stage_run(self.config, self.config_path, Path(tmp) / "out2", self.bench,
                                        self.dec, self.population, self.baseline, 1, 1, "__country__")
            self.assertEqual(filtered["audited_fits"], 1)
            name = next(iter(json.loads((Path(tmp) / "out2" / "run_record.json").read_text(
                encoding="utf-8"))["counts"]))
            self.assertEqual(name, "success")

    def test_the_audit_runs_over_several_processes_as_well(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            with patch("sys.stdout"):
                parallel = ca.stage_run(self.config, self.config_path, out, self.bench, self.dec,
                                        self.population, self.baseline, 2, 2, None)
            self.assertEqual(parallel["counts"], {"success": 2})
            serial = {}
            for path in sorted((out / "fits").glob("*.json")):
                fit = json.loads(path.read_text(encoding="utf-8"))
                serial[fit["task_id"]] = [c["coefficient"] for c in fit["columns"]]
            here = {}
            for name in serial:
                fit = json.loads((ca.paths(self.outdir)["fits"] / f"{name}.json").read_text(
                    encoding="utf-8"))
                here[name] = [c["coefficient"] for c in fit["columns"]]
            self.assertEqual(serial, here)

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            with gzip.open(Path(tmp) / "determinant_capture.tsv.gz", "wt") as h:
                h.write("isolate_id\tdeterminant\tcolumns\n")
            with self.assertRaises(ca.UpstreamError) as e:
                ca.check_upstream(self.config, self.bench, Path(tmp), self.baseline)
            self.assertIn("determinant_capture_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ca.UpstreamError) as e:
                ca.upstream_block(self.bench, Path(tmp), self.baseline)
            self.assertIn("determinant_capture", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        kept = self.config_path.read_text(encoding="utf-8")
        config = json.loads(kept)
        config["config_version"] = "0.1.0"
        gb.write_json(self.config_path, config)
        try:
            with self.assertRaises(ca.ScopeError) as e:
                ca.main(["check", *self.common])
            self.assertIn("0.1.0", str(e.exception))
        finally:
            self.config_path.write_text(kept, encoding="utf-8")


if __name__ == "__main__":
    unittest.main()
