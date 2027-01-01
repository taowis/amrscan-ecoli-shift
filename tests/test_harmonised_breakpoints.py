"""Offline tests for the harmonised breakpoint analysis (synthetic endpoints, MIC census and predictions)."""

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
spec = importlib.util.spec_from_file_location("harmonised_breakpoints", ROOT / "bin/harmonised_breakpoints.py")
hb = importlib.util.module_from_spec(spec)
sys.modules["harmonised_breakpoints"] = hb
spec.loader.exec_module(hb)
ls, gb, pop = hb.ls, hb.gb, hb.pop
NA, INF = hb.NA, hb.INF

AMP = {"S": 8, "R": 32, "middle": "I", "source": hb.CLSI}
NAL = {"S": 16, "R": 32, "middle": None, "source": hb.CLSI}

OBS_FIELDS = ("source_record_id", "antimicrobial", "mic", "mic_operator", "mic_units",
              "breakpoint_standard")
CEN_FIELDS = ("isolate_id", "antimicrobial", "source_record_ids_json")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def observation(rid, drug="ampicillin", mic="4", operator="<=", units="mg/L", standard="CLSI"):
    return {"source_record_id": rid, "antimicrobial": drug, "mic": mic, "mic_operator": operator,
            "mic_units": units, "breakpoint_standard": standard}


def census_row(isolate, drug, rids):
    return {"isolate_id": isolate, "antimicrobial": drug, "source_record_ids_json": json.dumps(rids)}


def endpoint(i, drug="ampicillin", phenotype="R", lineage="ST1", project="PRJ0"):
    return {"isolate_id": f"PDT{i:09d}.1", "antimicrobial": drug, "phenotype": phenotype,
            "phenotype_endpoint": phenotype, "phenotype_pr5": phenotype, "lineage_id": lineage,
            "project": project, "tier": "primary"}


class IntervalTests(unittest.TestCase):
    def test_an_exact_value_is_a_point(self):
        self.assertEqual(hb.interval("=", 4), (4, True, 4, True))

    def test_at_or_below_is_closed_above_and_open_at_zero(self):
        self.assertEqual(hb.interval("<=", 4), (0.0, False, 4, True))

    def test_at_or_above_is_closed_below_and_unbounded(self):
        self.assertEqual(hb.interval(">=", 4), (4, True, INF, False))

    def test_the_series_reading_moves_the_strict_inequalities_one_dilution(self):
        self.assertEqual(hb.interval(">", 4), (8, True, INF, False))
        self.assertEqual(hb.interval("<", 4), (0.0, False, 2, True))

    def test_the_literal_reading_leaves_the_strict_inequalities_open(self):
        self.assertEqual(hb.interval(">", 4, series=False), (4, False, INF, False))
        self.assertEqual(hb.interval("<", 4, series=False), (0.0, False, 4, False))

    def test_an_operator_the_census_does_not_use_gives_nothing(self):
        self.assertIsNone(hb.interval("NA", 4))
        self.assertIsNone(hb.interval("", 4))


class IntersectTests(unittest.TestCase):
    def test_overlapping_intervals_give_the_tighter_bounds(self):
        self.assertEqual(hb.intersect((0.0, False, 8, True), (2, True, INF, False)), (2, True, 8, True))

    def test_the_tighter_bound_keeps_its_own_openness(self):
        self.assertEqual(hb.intersect((0.0, False, 8, False), (0.0, False, 8, True)), (0.0, False, 8, False))
        self.assertEqual(hb.intersect((4, False, INF, False), (4, True, INF, False)), (4, False, INF, False))

    def test_equal_bounds_keep_the_stricter_openness(self):
        self.assertEqual(hb.intersect((2, True, 8, True), (2, False, 8, True)), (2, False, 8, True))

    def test_disjoint_intervals_give_nothing(self):
        self.assertIsNone(hb.intersect((0.0, False, 2, True), (8, True, INF, False)))

    def test_bounds_that_touch_at_an_open_end_give_nothing(self):
        self.assertIsNone(hb.intersect((0.0, False, 4, False), (4, True, INF, False)))
        self.assertEqual(hb.intersect((0.0, False, 4, True), (4, True, INF, False)), (4, True, 4, True))

    def test_an_absent_interval_propagates(self):
        self.assertIsNone(hb.intersect(None, (2, True, 8, True)))
        self.assertIsNone(hb.intersect((2, True, 8, True), None))


class AdjudicateTests(unittest.TestCase):
    def test_a_value_at_or_below_the_susceptible_breakpoint_is_susceptible(self):
        self.assertEqual(hb.adjudicate((0.0, False, 8, True), AMP), "S")
        self.assertEqual(hb.adjudicate((8, True, 8, True), AMP), "S")

    def test_a_value_at_or_above_the_resistant_breakpoint_is_resistant(self):
        self.assertEqual(hb.adjudicate((32, True, INF, False), AMP), "R")
        self.assertEqual(hb.adjudicate((64, True, 64, True), AMP), "R")

    def test_a_value_strictly_between_them_is_the_middle_category(self):
        self.assertEqual(hb.adjudicate((16, True, 16, True), AMP), "I")

    def test_an_interval_that_straddles_a_breakpoint_resolves_to_nothing(self):
        self.assertIsNone(hb.adjudicate((0.0, False, 16, True), AMP))
        self.assertIsNone(hb.adjudicate((16, True, INF, False), AMP))

    def test_an_open_end_on_a_breakpoint_still_lands_in_the_middle(self):
        self.assertEqual(hb.adjudicate((8, False, 32, False), AMP), "I")
        self.assertIsNone(hb.adjudicate((8, True, 32, False), AMP))
        self.assertIsNone(hb.adjudicate((8, False, 32, True), AMP))

    def test_a_drug_without_a_middle_category_leaves_the_band_unresolved(self):
        self.assertEqual(hb.adjudicate((0.0, False, 16, True), NAL), "S")
        self.assertEqual(hb.adjudicate((32, True, INF, False), NAL), "R")
        self.assertIsNone(hb.adjudicate((24, True, 24, True), NAL))


class EndpointIntervalTests(unittest.TestCase):
    def build(self, observations):
        obs = {o["source_record_id"]: {"mic": o["mic"], "operator": o["mic_operator"],
                                       "units": o["mic_units"], "standard": o["breakpoint_standard"],
                                       "antimicrobial": o["antimicrobial"]} for o in observations}
        record = census_row("A", "ampicillin", [o["source_record_id"] for o in observations] + ["absent"])
        return hb.endpoint_interval(record, obs)

    def test_one_observation_gives_its_own_interval(self):
        iv, strict, used, seen, standards = self.build([observation("r1", mic="4", operator="<=")])
        self.assertEqual(iv, (0.0, False, 4, True))
        self.assertEqual(iv, strict)
        self.assertEqual((used, seen), (1, 1))
        self.assertEqual(dict(standards), {"CLSI": 1})

    def test_two_observations_are_intersected(self):
        iv, _, used, seen, _ = self.build([observation("r1", mic="16", operator="<="),
                                           observation("r2", mic="4", operator=">=")])
        self.assertEqual(iv, (4, True, 16, True))
        self.assertEqual((used, seen), (2, 2))

    def test_the_two_readings_can_differ(self):
        iv, strict, _, _, _ = self.build([observation("r1", mic="16", operator=">")])
        self.assertEqual(iv, (32, True, INF, False))
        self.assertEqual(strict, (16, False, INF, False))

    def test_contradictory_observations_empty_the_intersection(self):
        iv, _, used, _, _ = self.build([observation("r1", mic="2", operator="="),
                                        observation("r2", mic="64", operator="=")])
        self.assertIsNone(iv)
        self.assertEqual(used, 2)

    def test_an_observation_without_a_usable_mic_is_counted_but_not_used(self):
        for bad in (observation("r1", mic=NA), observation("r1", mic=""),
                    observation("r1", units="mcg/mL"), observation("r1", mic="not a number"),
                    observation("r1", operator="NA")):
            iv, _, used, seen, standards = self.build([bad])
            self.assertEqual(iv, (0.0, False, INF, False))
            self.assertEqual((used, seen), (0, 1))
            self.assertEqual(sum(standards.values()), 1)

    def test_a_record_id_the_census_does_not_hold_is_skipped(self):
        iv, _, used, seen, _ = self.build([])
        self.assertEqual((used, seen), (0, 0))
        self.assertEqual(iv, (0.0, False, INF, False))


class EndpointLabelTests(unittest.TestCase):
    def labels(self, rows, observations, census):
        obs = {o["source_record_id"]: {"mic": o["mic"], "operator": o["mic_operator"],
                                       "units": o["mic_units"], "standard": o["breakpoint_standard"],
                                       "antimicrobial": o["antimicrobial"]} for o in observations}
        with patch.dict(hb.BREAKPOINTS, {"ampicillin": AMP}, clear=True), \
             patch.dict(hb.NO_CRITERIA, {"streptomycin": "none"}, clear=True):
            return {(r["isolate_id"], r["antimicrobial"]): r
                    for r in hb.endpoint_labels(rows, census, obs)}

    def test_a_drug_without_criteria_is_marked_and_left_alone(self):
        rows = [endpoint(1, "streptomycin", "R")]
        out = self.labels(rows, [], {})[("PDT000000001.1", "streptomycin")]
        self.assertEqual(out["status"], "no_criteria")
        self.assertEqual((out["harmonised"], out["intermediate_resistant"]), (NA, NA))

    def test_an_endpoint_the_census_does_not_hold_is_marked(self):
        out = self.labels([endpoint(1)], [], {})[("PDT000000001.1", "ampicillin")]
        self.assertEqual(out["status"], "no_record")

    def test_an_agreeing_susceptible_call_fills_both_arms(self):
        rows = [endpoint(1, phenotype="S")]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        out = self.labels(rows, [observation("r1", mic="4")], census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual((out["status"], out["resolved_category"], out["agreement"]), ("resolved", "S", "agree"))
        self.assertEqual((out["harmonised"], out["intermediate_resistant"]), ("S", "S"))
        self.assertEqual((out["interval_low"], out["interval_high"]), (0.0, 4.0))

    def test_a_disagreeing_call_is_recorded_as_one(self):
        rows = [endpoint(1, phenotype="S")]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        out = self.labels(rows, [observation("r1", mic="64", operator="=")], census)
        row = out[("PDT000000001.1", "ampicillin")]
        self.assertEqual((row["resolved_category"], row["agreement"]), ("R", "disagree"))

    def test_the_middle_category_is_dropped_by_one_arm_and_called_resistant_by_the_other(self):
        rows = [endpoint(1, phenotype="R")]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        row = self.labels(rows, [observation("r1", mic="16", operator="=")],
                          census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual((row["resolved_category"], row["agreement"]), ("I", NA))
        self.assertEqual((row["harmonised"], row["intermediate_resistant"]), (NA, "R"))

    def test_an_unbounded_interval_leaves_the_high_end_blank(self):
        rows = [endpoint(1)]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        row = self.labels(rows, [observation("r1", mic="16", operator=">")],
                          census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual((row["interval_low"], row["interval_high"]), (32.0, NA))
        self.assertEqual(row["resolved_category"], "R")

    def test_the_literal_category_is_kept_beside_the_series_one(self):
        rows = [endpoint(1)]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        row = self.labels(rows, [observation("r1", mic="16", operator=">")],
                          census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual((row["resolved_category"], row["literal_category"]), ("R", NA))

    def test_a_record_without_a_usable_mic_is_marked(self):
        rows = [endpoint(1)]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1"])}
        row = self.labels(rows, [observation("r1", mic=NA)], census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual(row["status"], "no_mic")

    def test_contradictory_observations_are_marked_as_conflicting(self):
        rows = [endpoint(1)]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1", "r2"])}
        row = self.labels(rows, [observation("r1", mic="2", operator="="),
                                 observation("r2", mic="64", operator="=")],
                          census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual(row["status"], "conflicting")
        self.assertEqual(row["harmonised"], NA)

    def test_a_straddling_interval_is_unresolved_and_names_its_standards(self):
        rows = [endpoint(1)]
        census = {("PDT000000001.1", "ampicillin"): census_row("PDT000000001.1", "ampicillin", ["r1", "r2"])}
        row = self.labels(rows, [observation("r1", mic="16", operator="<="),
                                 observation("r2", mic="16", operator="<=", standard="EUCAST")],
                          census)[("PDT000000001.1", "ampicillin")]
        self.assertEqual(row["status"], "unresolved")
        self.assertEqual(row["breakpoint_standards"], "CLSI:1;EUCAST:1")


class ConcordanceTests(unittest.TestCase):
    def rows(self):
        base = {"antimicrobial": "ampicillin", "mic_observations": 1, "literal_category": "S",
                "breakpoint_standards": "CLSI:1"}
        return [
            {**base, "status": "resolved", "resolved_category": "S", "agreement": "agree"},
            {**base, "status": "resolved", "resolved_category": "R", "agreement": "disagree",
             "breakpoint_standards": "EUCAST:1"},
            {**base, "status": "resolved", "resolved_category": "I", "agreement": NA},
            {**base, "status": "unresolved", "resolved_category": NA, "agreement": NA,
             "literal_category": NA},
            {**base, "status": "conflicting", "resolved_category": NA, "agreement": NA,
             "literal_category": NA, "breakpoint_standards": NA},
            {**base, "status": "no_mic", "resolved_category": NA, "agreement": NA, "mic_observations": 0,
             "literal_category": NA},
        ]

    def test_every_status_is_counted(self):
        row = hb.concordance(self.rows(), {"ampicillin": "primary"}, {}, {})[0]
        self.assertEqual(row["endpoints"], 6)
        self.assertEqual(row["with_mic"], 5)
        self.assertEqual((row["resolved"], row["unresolved"], row["conflicting"], row["no_mic"]),
                         (3, 1, 1, 1))
        self.assertEqual((row["call_S"], row["call_R"], row["call_I"]), (1, 1, 1))
        self.assertEqual((row["agree"], row["disagree"]), (1, 1))
        self.assertEqual(row["resolved_literal"], 3)
        self.assertEqual(row["tier"], "primary")

    def test_the_standard_shares_come_from_the_endpoints_own_observations(self):
        row = hb.concordance(self.rows(), {}, {}, {})[0]
        self.assertAlmostEqual(row["clsi_fraction"], 4 / 5)
        self.assertAlmostEqual(row["eucast_fraction"], 1 / 5)
        self.assertEqual(row["tier"], NA)

    def test_a_drug_whose_endpoints_declare_nothing_leaves_the_shares_blank(self):
        rows = [{"antimicrobial": "streptomycin", "status": "no_criteria", "resolved_category": NA,
                 "agreement": NA, "mic_observations": 0, "literal_category": NA,
                 "breakpoint_standards": NA}]
        row = hb.concordance(rows, {}, {}, {})[0]
        self.assertEqual((row["clsi_fraction"], row["eucast_fraction"]), (NA, NA))
        self.assertEqual(row["no_criteria"], 1)
        self.assertEqual(row["resolved_fraction"], 0.0)


class CorrectionCheckTests(unittest.TestCase):
    def test_the_readjudicated_labels_are_set_against_both_versions(self):
        with tempfile.TemporaryDirectory() as tmp:
            baseline = Path(tmp)
            fields = ("isolate_id", "antimicrobial", "phenotype", "phenotype_pr5", "project")
            gb.write_tsv(baseline / "genotype_phenotype_endpoints.tsv", fields, [
                {"isolate_id": "A", "antimicrobial": "ampicillin", "phenotype": "R",
                 "phenotype_pr5": "S", "project": hb.PROJECT},
                {"isolate_id": "B", "antimicrobial": "ampicillin", "phenotype": "S",
                 "phenotype_pr5": "R", "project": hb.PROJECT},
                {"isolate_id": "C", "antimicrobial": "ampicillin", "phenotype": "R",
                 "phenotype_pr5": "R", "project": "PRJOTHER"},
            ])
            labels = [{"isolate_id": "A", "antimicrobial": "ampicillin", "harmonised": "R"},
                      {"isolate_id": "B", "antimicrobial": "ampicillin", "harmonised": "R"},
                      {"isolate_id": "C", "antimicrobial": "ampicillin", "harmonised": "R"},
                      {"isolate_id": "A", "antimicrobial": "tetracycline", "harmonised": NA}]
            out = hb.correction_check(labels, baseline)
            self.assertEqual(out["resolved"], 2)
            self.assertEqual(out["matches_corrected"], 1)
            self.assertEqual(out["matches_original"], 1)


class CensusReaderTests(unittest.TestCase):
    def test_only_the_drugs_in_scope_are_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            gb.write_tsv(c / "ast_observations.tsv", OBS_FIELDS,
                         [observation("r1"), observation("r2", drug="colistin")])
            gb.write_tsv(c / "isolate_drug_endpoints.tsv", CEN_FIELDS,
                         [census_row("A", "ampicillin", ["r1"]), census_row("A", "colistin", ["r2"])])
            obs = hb.read_observations(c, {"ampicillin"})
            self.assertEqual(list(obs), ["r1"])
            self.assertEqual(obs["r1"]["operator"], "<=")
            cen = hb.read_census_endpoints(c, {"ampicillin"})
            self.assertEqual(list(cen), [("A", "ampicillin")])


class ConfigTests(unittest.TestCase):
    def test_the_design_describes_the_frozen_analysis(self):
        d = hb.design()
        self.assertEqual(d["analysis_version"], hb.ANALYSIS_VERSION)
        self.assertEqual(tuple(a["id"] for a in d["arms"]), hb.ARMS)
        self.assertEqual(d["breakpoints"]["units"], "mg/L")
        self.assertEqual(set(d["breakpoints"]["criteria"]), set(hb.BREAKPOINTS))
        self.assertEqual(set(d["breakpoints"]["no_criteria"]), set(hb.NO_CRITERIA))

    def test_every_criterion_has_a_resistant_breakpoint_above_the_susceptible_one(self):
        for drug, c in hb.BREAKPOINTS.items():
            self.assertLess(c["S"], c["R"], drug)
            self.assertIn(c["middle"], ("I", "SDD", None), drug)
            self.assertIn(c["source"], (hb.CLSI, hb.FDA), drug)

    def write(self, tmp, **changes):
        path = Path(tmp) / "config.json"
        config = {**hb.design(), "upstream": {}, **changes}
        gb.write_json(path, config)
        return path

    def test_a_good_config_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(hb.load_config(self.write(tmp))["analysis_version"], hb.ANALYSIS_VERSION)

    def test_a_missing_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "config.json"
            config = {**hb.design(), "upstream": {}}
            config.pop("breakpoints")
            gb.write_json(path, config)
            with self.assertRaisesRegex(ValueError, "lacks breakpoints"):
                hb.load_config(path)

    def test_another_analysis_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "reads harmonised_breakpoints_v1"):
                hb.load_config(self.write(tmp, analysis_version="other"))
            with self.assertRaisesRegex(ValueError, "reads harmonised_breakpoints_v1"):
                hb.load_config(self.write(tmp, config_version="2.0.0"))

    def test_another_scope_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "scope is not the frozen one"):
                hb.load_config(self.write(tmp, scope={"cohort": "maximal",
                                                      "strategies": list(hb.STRATEGIES)}))
            with self.assertRaisesRegex(ValueError, "scope is not the frozen one"):
                hb.load_config(self.write(tmp, scope={"cohort": hb.COHORT, "strategies": ["random"]}))

    def test_other_arms_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "arms are not the frozen ones"):
                hb.load_config(self.write(tmp, arms=[{"id": "x"}]))

    def test_changed_breakpoints_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            block = json.loads(json.dumps(hb.design()["breakpoints"]))
            block["criteria"]["ampicillin"]["R"] = 64
            with self.assertRaisesRegex(ValueError, "breakpoints are not the ones"):
                hb.load_config(self.write(tmp, breakpoints=block))

    def test_other_units_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            block = json.loads(json.dumps(hb.design()["breakpoints"]))
            block["units"] = "mcg/mL"
            with self.assertRaisesRegex(ValueError, "must be in mg/L"):
                hb.load_config(self.write(tmp, breakpoints=block))

    def test_unpinned_correlations_and_another_density_are_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "pin the published correlations"):
                hb.load_config(self.write(tmp, published_correlations={}))
            with self.assertRaisesRegex(ValueError, "published density only"):
                hb.load_config(self.write(tmp, features={"scaled": 50}))

    def test_paths_and_arm_paths_sit_under_the_outdir(self):
        p = hb.paths(Path("/tmp/out"))
        self.assertEqual(p["labels"], Path("/tmp/out/endpoint_labels.tsv"))
        self.assertEqual(p["concordance"], Path("/tmp/out/label_concordance.tsv"))
        a = hb.arm_paths(Path("/tmp/out"), "harmonised")
        self.assertEqual(a["fits"], Path("/tmp/out/arms/harmonised/fits"))


class ArmTests(unittest.TestCase):
    def test_only_the_endpoints_an_arm_labels_survive(self):
        rows = [endpoint(1), endpoint(2, phenotype="S"), endpoint(3), endpoint(4)]
        labels = {
            ("PDT000000001.1", "ampicillin"): {"harmonised": "R", "intermediate_resistant": "R"},
            ("PDT000000002.1", "ampicillin"): {"harmonised": NA, "intermediate_resistant": "R"},
            ("PDT000000003.1", "ampicillin"): {"harmonised": NA, "intermediate_resistant": NA},
        }
        kept = hb.arm_endpoints(rows, "harmonised", labels)
        self.assertEqual([e["isolate_id"] for e in kept], ["PDT000000001.1"])
        wider = hb.arm_endpoints(rows, "intermediate_resistant", labels)
        self.assertEqual([e["isolate_id"] for e in wider], ["PDT000000001.1", "PDT000000002.1"])
        self.assertEqual(wider[1]["phenotype"], "R")
        self.assertEqual(wider[1]["phenotype_endpoint"], "R")

    def test_read_labels_keys_on_the_isolate_and_the_drug(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = hb.paths(Path(tmp))
            gb.write_tsv(p["labels"], ("isolate_id", "antimicrobial", "harmonised"),
                         [{"isolate_id": "A", "antimicrobial": "ampicillin", "harmonised": "R"}])
            self.assertEqual(hb.read_labels(p)[("A", "ampicillin")]["harmonised"], "R")


class RestoreLabelsTests(unittest.TestCase):
    def tasks(self):
        train = [endpoint(1), endpoint(2, phenotype="S")]
        test = [endpoint(3), endpoint(4, phenotype="S")]
        for e in train + test:  # the arm has already written its own label over the submitted one
            e["phenotype"] = e["phenotype_endpoint"] = "R"
        return [{"antimicrobial": "ampicillin", "strategy": "lineage", "fold": "ST1",
                 "train": train, "test": test}]

    def allrows(self):
        return {"endpoints": [endpoint(1), endpoint(2, phenotype="S"), endpoint(3),
                              endpoint(4, phenotype="S")]}

    def test_the_submitted_label_comes_back_on_both_sides(self):
        out = hb.restore_labels(self.tasks(), self.allrows())
        self.assertEqual([e["phenotype"] for e in out[0]["train"]], ["R", "S"])
        self.assertEqual([e["phenotype"] for e in out[0]["test"]], ["R", "S"])
        self.assertEqual([e["phenotype_endpoint"] for e in out[0]["test"]], ["R", "S"])

    def test_the_tasks_it_was_given_are_left_alone(self):
        tasks = self.tasks()
        hb.restore_labels(tasks, self.allrows())
        self.assertEqual({e["phenotype"] for e in tasks[0]["train"] + tasks[0]["test"]}, {"R"})

    def test_an_endpoint_the_study_does_not_hold_keeps_the_arm_label(self):
        tasks = self.tasks()
        tasks[0]["test"][0]["isolate_id"] = "PDT999999999.1"
        out = hb.restore_labels(tasks, self.allrows())
        self.assertEqual(out[0]["test"][0]["phenotype"], "R")
        self.assertEqual(out[0]["test"][1]["phenotype"], "S")

    def test_everything_else_about_a_task_is_carried_over(self):
        out = hb.restore_labels(self.tasks(), self.allrows())
        self.assertEqual(out[0]["antimicrobial"], "ampicillin")
        self.assertEqual((out[0]["strategy"], out[0]["fold"]), ("lineage", "ST1"))


class UpstreamTests(unittest.TestCase):
    def test_a_missing_census_table_stops_the_freeze(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(ls, "upstream_block", return_value={}):
                with self.assertRaisesRegex(hb.UpstreamError, "frozen input missing"):
                    hb.upstream_block(Path(tmp), Path(tmp), Path(tmp), Path(tmp), Path(tmp))

    def test_a_changed_census_table_stops_the_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            c = Path(tmp)
            gb.write_tsv(c / "ast_observations.tsv", OBS_FIELDS, [observation("r1")])
            gb.write_tsv(c / "isolate_drug_endpoints.tsv", CEN_FIELDS,
                         [census_row("A", "ampicillin", ["r1"])])
            with patch.object(ls, "upstream_block", return_value={}):
                got = hb.upstream_block(c, c, c, c, c)
                self.assertEqual(hb.check_upstream({"upstream": got}, c, c, c, c, c), got)
                stale = {**got, "ast_observations_sha256": "0" * 64}
                with self.assertRaisesRegex(hb.UpstreamError, "ast_observations_sha256"):
                    hb.check_upstream({"upstream": stale}, c, c, c, c, c)

    def test_a_config_edited_after_the_check_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = hb.paths(Path(tmp))
            path = Path(tmp) / "config.json"
            gb.write_json(path, {"a": 1})
            gb.write_json(p["manifest"], {"config_sha256": pop.sha256(path)})
            self.assertEqual(hb.read_manifest(p, path)["config_sha256"], pop.sha256(path))
            gb.write_json(path, {"a": 2})
            with self.assertRaisesRegex(ValueError, "changed after check"):
                hb.read_manifest(p, path)


# ------------------------------------------------------------ end-to-end on the synthetic study

SPECIAL = {0: "unresolved", 1: "unresolved", 2: "middle", 3: "disagree", 4: "conflicting", 5: "no_mic"}


def write_census(directory, endpoints, criteria):
    """A census whose MIC values reproduce each study label, with a handful of planned exceptions.

    The exceptions are placed by position in a sorted list, so the counts the tests assert are fixed.
    Endpoints of drugs outside the study panel are written too, as the real census holds them, and
    the readers are left to filter them out.
    """
    directory.mkdir(parents=True, exist_ok=True)
    observations, rows, plan = [], [], {}
    ordered = sorted(endpoints, key=lambda e: (e["antimicrobial"], e["isolate_id"]))
    seen = Counter()
    for e in ordered:
        drug = e["antimicrobial"]
        c = criteria.get(drug, AMP)
        k = seen[drug]
        seen[drug] += 1
        kind = SPECIAL.get(k, "agree")
        rid = f"{drug[:3]}{k:04d}"
        resistant = e["phenotype"] == "R"
        if kind == "disagree":
            resistant = not resistant
        if kind == "unresolved":
            mics = [(">=", c["S"])]
        elif kind == "middle":
            mics = [("=", (c["S"] + c["R"]) / 2)]
        elif kind == "conflicting":
            mics = [("=", c["S"]), ("=", c["R"])]
        elif kind == "no_mic":
            mics = [("NA", None)]
        else:
            mics = [("=", c["R"] * 2)] if resistant else [("<=", c["S"])]
        ids = []
        for j, (operator, mic) in enumerate(mics):
            rid_j = f"{rid}_{j}"
            ids.append(rid_j)
            observations.append(observation(rid_j, drug, NA if mic is None else str(mic), operator,
                                            "mg/L" if mic is not None else NA,
                                            "CLSI" if k % 3 else "EUCAST"))
        rows.append(census_row(e["isolate_id"], drug, ids))
        if drug in criteria:
            plan[(e["isolate_id"], drug)] = kind
    gb.write_tsv(directory / "ast_observations.tsv", OBS_FIELDS, observations)
    gb.write_tsv(directory / "isolate_drug_endpoints.tsv", CEN_FIELDS, rows)
    return plan


class EndToEndTests(unittest.TestCase):
    """Every command on the 150-isolate synthetic study, with a census built to match its labels."""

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
                      {"fits": [{"peak_rss_bytes": 50 * 2 ** 20, "n_train": 100}]})
        cls.representation = root / "representation"
        cls.census = root / "census"
        cls.outdir = root / "harmonised_breakpoints"
        cls.config_path = root / "harmonised_breakpoints.json"
        cls.criteria = {"ampicillin": dict(AMP), "tetracycline": {"S": 4, "R": 16, "middle": "I",
                                                                  "source": hb.CLSI}}
        rows = pop.read_tsv(cls.baseline / "genotype_phenotype_endpoints.tsv")
        cls.plan = write_census(cls.census, [r for r in rows if r["phenotype"] in ("R", "S")],
                                cls.criteria)
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--benchmark", str(cls.bench), "--population", str(cls.population),
                      "--baseline", str(cls.baseline)]
        cls.extra = ["--decomposition", str(cls.dec), "--representation", str(cls.representation),
                     "--census", str(cls.census)]
        cls.codes = {}
        cls.upstream_files = dict(ls.UPSTREAM_FILES)
        ls.UPSTREAM_FILES["generalisation_config"] = str(study.study.config_path)
        patches = (patch.dict(hb.BREAKPOINTS, cls.criteria, clear=True),
                   patch.dict(hb.NO_CRITERIA, {}, clear=True))
        for p in patches:
            p.start()
        cls.patches = patches
        try:
            with patch("sys.stdout"):
                cls.codes["freeze"] = hb.main(["freeze", *cls.common, *cls.extra])
                config = json.loads(cls.config_path.read_text(encoding="utf-8"))
                _, _, _, _, rho = cls.recompute(config)
                cls.expected_rho = {k: round(float(v["rho"]), 6) for k, v in rho.items()
                                    if v["rho"] is not None}
                config["published_correlations"] = cls.expected_rho
                gb.write_json(cls.config_path, config)
                cls.config = config
                with patch.object(hb, "PUBLISHED_RHO", cls.expected_rho), \
                     patch.object(ls, "PUBLISHED_RHO", cls.expected_rho):
                    cls.codes["check"] = hb.main(["check", *cls.common, *cls.extra])
                    cls.codes["adjudicate"] = hb.main(["adjudicate", *cls.common, "--census",
                                                       str(cls.census)])
                    cls.codes["tasks"] = hb.main(["tasks", *cls.common])
                    for arm in hb.ARMS:
                        cls.codes["run_" + arm] = hb.main(["run", *cls.common, "--arm", arm])
                    cls.codes["report"] = hb.main(["report", *cls.common])
            # the instance tests call the commands again, so the pinned correlations stay patched
            for p in (patch.object(hb, "PUBLISHED_RHO", cls.expected_rho),
                      patch.object(ls, "PUBLISHED_RHO", cls.expected_rho)):
                p.start()
                patches = patches + (p,)
            cls.patches = patches
        except Exception:
            cls.tearDownClass()
            raise

    @classmethod
    def recompute(cls, config):
        with patch.object(ls, "PUBLISHED_RHO", {}):
            relaxed = {**config, "published_correlations": {}}
            return ls.published_variables(relaxed, cls.bench, cls.dec, cls.population, cls.baseline)

    @classmethod
    def tearDownClass(cls):
        for p in getattr(cls, "patches", ()):
            p.stop()
        ls.UPSTREAM_FILES.clear()
        ls.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def paths(self):
        return hb.paths(self.outdir)

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_the_config_holds_the_criteria_it_adjudicated_with(self):
        self.assertEqual(self.config["breakpoints"]["criteria"], self.criteria)
        self.assertEqual(self.config["adjudication"]["intervals"][">"], "[2x, inf)")

    def test_the_manifest_reproduces_this_studys_published_values(self):
        manifest = json.loads(self.paths()["manifest"].read_text(encoding="utf-8"))
        recomputed = manifest["recomputed_correlations"]
        self.assertEqual(set(recomputed), {"unseen_mechanism_fraction", "lineage_shift"})
        for name, value in self.expected_rho.items():
            self.assertEqual(recomputed[name], value)
        for name in set(recomputed) - set(self.expected_rho):
            self.assertEqual(recomputed[name], NA)

    def test_the_label_table_covers_every_study_endpoint(self):
        labels = pop.read_tsv(self.paths()["labels"])
        self.assertEqual(len(labels), len(self.plan))
        self.assertEqual({(r["isolate_id"], r["antimicrobial"]) for r in labels}, set(self.plan))

    def test_each_planned_exception_landed_in_its_own_status(self):
        labels = {(r["isolate_id"], r["antimicrobial"]): r for r in pop.read_tsv(self.paths()["labels"])}
        wanted = {"unresolved": "unresolved", "conflicting": "conflicting", "no_mic": "no_mic",
                  "middle": "resolved", "disagree": "resolved", "agree": "resolved"}
        for key, kind in self.plan.items():
            self.assertEqual(labels[key]["status"], wanted[kind], (key, kind))
        self.assertEqual(Counter(self.plan.values())["unresolved"], 4)

    def test_the_planned_disagreements_are_the_only_ones(self):
        labels = {(r["isolate_id"], r["antimicrobial"]): r for r in pop.read_tsv(self.paths()["labels"])}
        disagreed = {k for k, r in labels.items() if r["agreement"] == "disagree"}
        self.assertEqual(disagreed, {k for k, v in self.plan.items() if v == "disagree"})

    def test_the_middle_endpoints_separate_the_two_arms(self):
        labels = {(r["isolate_id"], r["antimicrobial"]): r for r in pop.read_tsv(self.paths()["labels"])}
        middle = [k for k, v in self.plan.items() if v == "middle"]
        for key in middle:
            self.assertEqual(labels[key]["harmonised"], NA)
            self.assertEqual(labels[key]["intermediate_resistant"], "R")

    def test_the_concordance_table_has_one_row_per_drug(self):
        rows = {r["antimicrobial"]: r for r in pop.read_tsv(self.paths()["concordance"])}
        self.assertEqual(set(rows), set(self.criteria))
        for drug, row in rows.items():
            counted = sum(int(row[k]) for k in ("resolved", "unresolved", "conflicting", "no_mic",
                                                "no_criteria"))
            self.assertEqual(counted, int(row["endpoints"]), drug)

    def adjudicate_with(self, criteria):
        """Adjudicate against another criteria table, with the config repinned to it so only the panel check fires."""
        manifest_path = self.paths()["manifest"]
        original, original_manifest = self.config_path.read_bytes(), manifest_path.read_bytes()
        config = json.loads(original)
        config["breakpoints"] = {**config["breakpoints"], "criteria": criteria}
        gb.write_json(self.config_path, config)
        manifest = json.loads(original_manifest)
        manifest["config_sha256"] = pop.sha256(self.config_path)
        gb.write_json(manifest_path, manifest)
        try:
            with patch.dict(hb.BREAKPOINTS, criteria, clear=True), patch("sys.stdout"):
                return hb.main(["adjudicate", *self.common, "--census", str(self.census)])
        finally:
            self.config_path.write_bytes(original)
            manifest_path.write_bytes(original_manifest)

    def test_a_study_drug_without_criteria_stops_the_adjudication(self):
        with self.assertRaisesRegex(hb.AdjudicationError, "missing criteria"):
            self.adjudicate_with({"ampicillin": AMP})

    def test_criteria_for_a_drug_the_study_does_not_use_stop_the_adjudication(self):
        with self.assertRaisesRegex(hb.AdjudicationError, "non-study drugs"):
            self.adjudicate_with({**self.criteria, "colistin": AMP})

    def test_each_arm_froze_a_scope_and_fitted_every_task_in_it(self):
        for arm in hb.ARMS:
            a = hb.arm_paths(self.outdir, arm)
            scope = pop.read_tsv(a["scope"])
            self.assertTrue(scope)
            record = json.loads(a["run_record"].read_text(encoding="utf-8"))
            self.assertEqual(record["failed"], 0, arm)
            self.assertEqual(record["completed"], len(scope), arm)
            self.assertEqual(record["task_scope_sha256"], pop.sha256(a["scope"]))

    def test_the_wider_arm_keeps_at_least_as_many_endpoints(self):
        labels = pop.read_tsv(self.paths()["labels"])
        narrow = sum(1 for r in labels if r["harmonised"] in ("R", "S"))
        wide = sum(1 for r in labels if r["intermediate_resistant"] in ("R", "S"))
        self.assertGreater(wide, narrow)

    def test_the_run_refuses_a_scope_that_no_longer_matches(self):
        a = hb.arm_paths(self.outdir, "harmonised")
        rows = pop.read_tsv(a["scope"])
        original = a["scope"].read_bytes()
        rows[0]["split_sha256"] = "0" * 64
        gb.write_tsv(a["scope"], tuple(rows[0]), rows)
        try:
            with patch("sys.stdout"), self.assertRaisesRegex(hb.ScopeError, "differ from the scope"):
                hb.main(["run", *self.common, "--arm", "harmonised"])
        finally:
            a["scope"].write_bytes(original)

    def test_an_unknown_arm_is_refused(self):
        with patch("sys.stderr"), self.assertRaises(SystemExit):
            hb.main(["run", *self.common, "--arm", "nonsense"])

    def test_run_without_an_arm_is_refused(self):
        with patch("sys.stderr"), self.assertRaises(SystemExit):
            hb.main(["run", *self.common])

    def test_freeze_and_check_need_the_census(self):
        for command in ("freeze", "check"):
            with patch("sys.stderr"), self.assertRaises(SystemExit):
                hb.main([command, *self.common, "--decomposition", str(self.dec),
                         "--representation", str(self.representation)])

    def test_adjudicate_needs_the_census(self):
        with patch("sys.stderr"), self.assertRaises(SystemExit):
            hb.main(["adjudicate", *self.common])

    def test_packing_needs_the_fit_pilot(self):
        with patch("sys.stderr"), self.assertRaises(SystemExit):
            hb.main(["run", *self.common, "--arm", "harmonised", "--memory-gb", "16"])

    def test_the_gap_table_names_both_arms_and_the_published_pairs(self):
        rows = pop.read_tsv(self.paths()["gaps"])
        self.assertEqual({r["arm"] for r in rows}, set(hb.ARMS))
        self.assertTrue(any(r["in_published_run"] == "true" for r in rows))

    def test_the_correlation_table_covers_both_variables_in_both_arms(self):
        rows = pop.read_tsv(self.paths()["correlations"])
        self.assertEqual({(r["arm"], r["variable"]) for r in rows},
                         {(a, v) for a in hb.ARMS
                          for v in ("unseen_mechanism_fraction", "lineage_shift")})

    def test_the_three_effects_add_up_to_the_move_in_the_gap(self):
        rows = [r for r in pop.read_tsv(self.paths()["gaps"]) if r["scope_effect"] != NA]
        self.assertTrue(rows)
        for r in rows:
            parts = sum(float(r[k]) for k in ("scope_effect", "label_effect", "refit_effect"))
            self.assertAlmostEqual(parts, float(r["delta_of_delta"]), places=5,
                                   msg=(r["arm"], r["antimicrobial"], r["holdout_strategy"]))

    def test_the_published_model_is_scored_on_the_arms_endpoints_twice(self):
        rows = [r for r in pop.read_tsv(self.paths()["gaps"]) if r["relabelled_delta_AUROC"] != NA]
        self.assertTrue(rows)
        for r in rows:
            self.assertNotEqual(r["scope_delta_AUROC"], NA)
            self.assertNotEqual(r["relabelled_AUROC_comparator"], NA)
            self.assertNotEqual(r["relabelled_AUROC_holdout"], NA)
            self.assertEqual(r["relabelled_folds"], r["folds"])

    def test_a_pair_the_published_run_did_not_predict_has_no_decomposition(self):
        """With the published predictions emptied, every relabelled value and effect is blank."""
        with patch.object(ls, "frozen_predictions", return_value={}), patch("sys.stdout"):
            hb.main(["report", *self.common])
        try:
            rows = pop.read_tsv(self.paths()["gaps"])
            self.assertTrue(rows)
            for r in rows:
                self.assertEqual(r["relabelled_delta_AUROC"], NA)
                self.assertEqual(r["scope_effect"], NA)
                self.assertEqual(r["label_effect"], NA)
                self.assertEqual(r["refit_effect"], NA)
                self.assertNotEqual(r["arm_delta_AUROC"], NA)
        finally:
            with patch("sys.stdout"):
                hb.main(["report", *self.common])

    def test_the_summary_records_a_gap_shift_for_each_arm(self):
        summary = json.loads(self.paths()["summary"].read_text(encoding="utf-8"))
        self.assertEqual(set(summary["arms"]), set(hb.ARMS))
        for arm in hb.ARMS:
            self.assertIn("pairs", summary["arms"][arm])

    def test_the_report_refuses_a_fit_made_on_another_split(self):
        a = hb.arm_paths(self.outdir, "harmonised")
        path = next((a["fits"] / "tasks").glob("*.json"))
        original = path.read_bytes()
        state = json.loads(original)
        state["split_sha256"] = "0" * 64
        gb.write_json(path, state)
        try:
            with patch("sys.stdout"), self.assertRaisesRegex(hb.ScopeError, "fitted on a different split"):
                hb.main(["report", *self.common])
        finally:
            path.write_bytes(original)


if __name__ == "__main__":
    unittest.main()
