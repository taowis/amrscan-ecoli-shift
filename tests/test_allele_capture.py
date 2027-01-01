"""Offline tests for the allele capture stage.

The reference database here is a small synthetic one: four families of a few alleles each, with a pair
that share every 31-mer and a pair that differ at one position, and feature spaces built so that a
density keeps all, half or none of the sampled hashes. That is enough to drive every branch of the
separability measure without the 4,600-allele AMRFinderPlus file.
"""

from collections import Counter
import csv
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
spec = importlib.util.spec_from_file_location("allele_capture", ROOT / "bin/allele_capture.py")
acap = importlib.util.module_from_spec(spec)
sys.modules["allele_capture"] = acap
spec.loader.exec_module(acap)
gb, pop = acap.gb, acap.pop
NA = acap.NA


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dna(rng, length):
    return "".join(rng.choice(list("ACGT"), size=length))


PRODUCTS = {"blaTEM": ("extended-spectrum class A beta-lactamase", "inhibitor-resistant beta-lactamase",
                       "class A beta-lactamase"),
            "blaCTX-M": ("extended-spectrum class A beta-lactamase",) * 3,
            "blaCMY": ("AmpC family cephalosporinase", "AmpC family cephalosporinase",
                       "carbapenem-hydrolysing beta-lactamase"),
            "blaSHV": ("extended-spectrum class A beta-lactamase", "broad-spectrum beta-lactamase",
                       "class A beta-lactamase")}


def write_database(db: Path, length=4000):
    """Three alleles per family: -1 and -2 differ at one base, -3 is a copy of -1 under another name."""
    db.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261228)
    records = []
    for family, products in PRODUCTS.items():
        base = dna(rng, length)
        cut = length // 2
        variant = base[:cut] + ("A" if base[cut] != "A" else "C") + base[cut + 1:]
        if family == "blaSHV":  # one sequence carries an ambiguity code, as the real file does
            variant = variant[:40] + "N" + variant[41:]
        for i, (seq, product) in enumerate(zip((base, variant, base), products), start=1):
            records.append((f"{family}-{i}", family, product, seq))
    with (db / "AMR_CDS.fa").open("w", encoding="utf-8") as handle:
        for allele, family, product, seq in records:
            handle.write(f">ref|0|0|0|{allele}|{family}|{product}\n")
            for j in range(0, len(seq), 60):
                handle.write(seq[j:j + 60].lower() + "\n")
    gb.write_tsv(db / "fam.tsv", ("family", "parent"), [{"family": f, "parent": "beta-lactamase"}
                                                        for f in PRODUCTS])
    return db


def write_spaces(representation: Path, db: Path, keep={200: 0.0, 100: 0.5, 50: 1.0, 20: 1.0}):
    """Feature spaces over the alleles' own hashes: a density keeps the given share of what it samples."""
    import sourmash
    pilot = Path(representation) / "pilot"
    pilot.mkdir(parents=True, exist_ok=True)
    refs = acap.read_references(db, acap.FAMILIES)
    mh = sourmash.MinHash(n=0, ksize=acap.KSIZE, scaled=1, seed=acap.HASH_SEED)
    every = np.unique(np.concatenate([acap.allele_hashes(r["sequence"], mh)
                                      for fam in refs.values() for r in fam.values()]))
    for scaled, share in keep.items():
        sampled = every[every < np.uint64(gb.max_hash(scaled))]
        kept = np.sort(sampled[:int(round(sampled.size * share))])
        np.save(pilot / f"scaled_{scaled}_feature_hashes.npy", kept.astype(np.uint64))
        np.save(pilot / f"scaled_{scaled}_feature_pattern.npy", np.arange(kept.size, dtype=np.int64))
    return representation


def write_calls(decomposition: Path, isolates: list):
    decomposition.mkdir(parents=True, exist_ok=True)
    fields = ("isolate_id", "element_symbol", "element_subtype", "method", "identity",
              "closest_reference")
    rows = []
    for i, iso in enumerate(isolates):
        rows.append((iso, "blaTEM-1", "AMR", "EXACTX", "100.00", "ref1"))
        if i % 2:
            rows.append((iso, "blaCTX-M", "AMR", "BLASTX", "98.00", "ref2"))      # family level only
        if i % 3 == 0:
            rows.append((iso, "blaTEM-999", "AMR", "BLASTX", "95.00", "ref3"))    # not in the reference
        rows.append((iso, "gyrA_S83L", "POINT", "POINTX", "100.00", "ref4"))      # out of scope
        rows.append((iso, "aph(3'')-Ib", "AMR", "EXACTX", "100.00", "ref5"))      # another family
    with gzip.open(decomposition / "amr_calls.tsv.gz", "wt", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)
    gb.write_tsv(decomposition / "determinant_capture_summary.tsv", ("determinant", "captured"),
                 [{"determinant": "blaTEM-1", "captured": "yes"}])
    return decomposition


RESCUE_ROWS = [{"antimicrobial": "cefazolin", "representation": "R1", "holdout_strategy": "country",
                "gap_rescue": "0.195"},
               {"antimicrobial": "cefepime", "representation": "R1", "holdout_strategy": "temporal",
                "gap_rescue": "0.064"},
               {"antimicrobial": "cefazolin", "representation": "R0", "holdout_strategy": "country",
                "gap_rescue": "0.000"},
               {"antimicrobial": "nalidixic acid", "representation": "R1", "holdout_strategy": "country",
                "gap_rescue": "0.210"}]


def write_rescue(representation: Path):
    tables = Path(representation) / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    gb.write_tsv(tables / "generalisation_gap_rescue.tsv",
                 ("antimicrobial", "representation", "holdout_strategy", "gap_rescue"), RESCUE_ROWS)
    return tables / "generalisation_gap_rescue.tsv"


class ConfigTests(unittest.TestCase):
    def config(self, tmp, **changes):
        config = {**acap.design(), "upstream": {}}
        config.update({k: v for k, v in changes.items() if v is not None})
        for key, value in changes.items():
            if value is None:
                config.pop(key)
        path = Path(tmp) / "config.json"
        gb.write_json(path, config)
        return path

    def test_the_frozen_design_loads(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = acap.load_config(self.config(tmp))
            self.assertEqual(tuple(config["families"]), acap.FAMILIES)
            self.assertEqual(tuple(config["densities"]), acap.DENSITIES)
            self.assertEqual(config["features"]["ksize"], 31)
            self.assertEqual(config["features"]["hash_seed"], 42)
            self.assertEqual(tuple(config["rescue_drugs"]), acap.RESCUE_DRUGS)
            self.assertTrue(config["decision_record"].endswith("0019-ecoli-allele-capture.md"))

    def test_a_config_missing_a_key_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                acap.load_config(self.config(tmp, families=None))
            self.assertIn("families", str(e.exception))

    def test_a_config_from_another_version_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as e:
                acap.load_config(self.config(tmp, config_version="9.9.9"))
            self.assertIn(acap.ANALYSIS_VERSION, str(e.exception))

    def test_a_config_with_other_families_or_densities_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            for change in ({"families": ["blaTEM"]}, {"densities": [200, 100]}):
                with self.assertRaises(ValueError) as e:
                    acap.load_config(self.config(tmp, **change))
                self.assertIn("not the frozen ones", str(e.exception))

    def test_a_config_that_does_not_pin_the_kmer_parameters_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            features = {**acap.design()["features"], "ksize": 21}
            with self.assertRaises(ValueError) as e:
                acap.load_config(self.config(tmp, features=features))
            self.assertIn("published k-mer parameters", str(e.exception))

    def test_paths_sit_under_the_outdir(self):
        p = acap.paths(Path("/tmp/out"))
        for key in ("manifest", "alleles", "resolution", "separability", "unseparated", "spectrum",
                    "calls", "rescue", "summary", "kmers"):
            self.assertEqual(p[key].parent, Path("/tmp/out"))

    def test_resolve_and_fnum(self):
        self.assertEqual(acap.resolve("/tmp/x"), Path("/tmp/x"))
        self.assertEqual(acap.resolve("bin"), ROOT / "bin")
        self.assertEqual(acap.fnum(None), NA)
        self.assertEqual(acap.fnum(1 / 3), 0.333333)
        self.assertEqual(acap.fnum(1 / 3, 1), 0.3)

    def test_the_space_files_are_named_per_density(self):
        files = acap.space_files(Path("/tmp/rep"))
        self.assertEqual(set(files), set(acap.DENSITIES))
        self.assertEqual(files[200][0].name, "scaled_200_feature_hashes.npy")
        self.assertEqual(files[200][1].name, "scaled_200_feature_pattern.npy")


class SpectrumTests(unittest.TestCase):
    def test_the_spectrum_class_comes_from_the_product_name(self):
        self.assertEqual(acap.spectrum_class("Extended-spectrum class A beta-lactamase"),
                         "extended-spectrum")
        self.assertEqual(acap.spectrum_class("broad-spectrum beta-lactamase"), "broad-spectrum")
        self.assertEqual(acap.spectrum_class("inhibitor-resistant TEM"), "inhibitor-resistant")
        self.assertEqual(acap.spectrum_class("carbapenem-hydrolysing class D"), "carbapenemase")
        self.assertEqual(acap.spectrum_class("cephalosporinase"), "cephalosporinase")
        self.assertEqual(acap.spectrum_class("AmpC beta-lactamase"), "cephalosporinase")
        self.assertEqual(acap.spectrum_class("class A beta-lactamase"), "unqualified")

    def test_the_first_matching_word_wins(self):
        self.assertEqual(acap.spectrum_class("extended-spectrum cephalosporinase"), "extended-spectrum")


class ReferenceTests(unittest.TestCase):
    def test_the_reference_index_keeps_the_families_in_scope(self):
        with tempfile.TemporaryDirectory() as tmp:
            db = write_database(Path(tmp) / "db", length=200)
            refs = acap.read_references(db, acap.FAMILIES)
            self.assertEqual(set(refs), set(acap.FAMILIES))
            self.assertEqual(sorted(refs["blaTEM"]), ["blaTEM-1", "blaTEM-2", "blaTEM-3"])
            rec = refs["blaTEM"]["blaTEM-1"]
            self.assertEqual(rec["spectrum"], "extended-spectrum")
            self.assertEqual(rec["sequence"], rec["sequence"].upper())
            self.assertEqual(len(rec["sequence"]), 200)

    def test_a_family_with_no_reference_allele_stops_the_stage(self):
        with tempfile.TemporaryDirectory() as tmp:
            db = Path(tmp) / "db"
            db.mkdir()
            (db / "AMR_CDS.fa").write_text(">ref|0|0|0|blaTEM-1|blaTEM|product\nACGT\n", encoding="utf-8")
            with self.assertRaises(acap.UpstreamError) as e:
                acap.read_references(db, acap.FAMILIES)
            self.assertIn("no reference alleles", str(e.exception))

    def test_a_record_of_another_family_is_skipped(self):
        with tempfile.TemporaryDirectory() as tmp:
            db = write_database(Path(tmp) / "db", length=200)
            with (db / "AMR_CDS.fa").open("a", encoding="utf-8") as handle:
                handle.write(">ref|0|0|0|aph(3'')-Ib|aph(3'')|aminoglycoside\nACGTACGT\n")
            refs = acap.read_references(db, acap.FAMILIES)
            self.assertNotIn("aph(3'')", refs)

    def test_the_hashes_of_a_short_sequence_are_empty(self):
        import sourmash
        mh = sourmash.MinHash(n=0, ksize=acap.KSIZE, scaled=1, seed=acap.HASH_SEED)
        self.assertEqual(acap.allele_hashes("ACGT", mh).size, 0)
        h = acap.allele_hashes("ACGT" * 20, mh)
        self.assertEqual(h.dtype, np.uint64)
        self.assertTrue(np.all(h[:-1] <= h[1:]))

    def test_a_kmer_with_an_ambiguity_code_is_not_a_valid_kmer(self):
        self.assertEqual(acap.valid_kmers("A" * 31), 1)
        self.assertEqual(acap.valid_kmers("A" * 30), 0)
        self.assertEqual(acap.valid_kmers("A" * 31 + "N"), 1)
        self.assertEqual(acap.valid_kmers("N" + "A" * 31), 1)

    def test_the_kept_mask_is_a_lookup_into_the_sorted_space(self):
        space = np.array([10, 20, 30], dtype=np.uint64)
        got = acap.kept_mask(np.array([5, 10, 25, 30], dtype=np.uint64), space)
        self.assertEqual(got.tolist(), [False, True, False, True])
        self.assertEqual(acap.kept_mask(np.zeros(0, dtype=np.uint64), space).size, 0)
        self.assertEqual(acap.kept_mask(np.array([10], dtype=np.uint64),
                                        np.zeros(0, dtype=np.uint64)).tolist(), [False])


class SeparabilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import sourmash
        cls.tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls.tmp.name)
        cls.db = write_database(tmp / "db")
        cls.representation = write_spaces(tmp / "rep", cls.db)
        cls.refs = acap.read_references(cls.db, acap.FAMILIES)
        mh = sourmash.MinHash(n=0, ksize=acap.KSIZE, scaled=1, seed=acap.HASH_SEED)
        cls.hashes = {f: {a: acap.allele_hashes(r["sequence"], mh) for a, r in cls.refs[f].items()}
                      for f in acap.FAMILIES}
        cls.spaces = {s: np.load(h) for s, (h, _) in acap.space_files(cls.representation).items()}

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_two_alleles_with_the_same_kmers_are_never_separable(self):
        rows, unsep, _ = acap.separability(self.refs, self.hashes, self.spaces, "blaTEM", 50)
        pair = [u for u in unsep if {u["allele"], u["other_allele"]} == {"blaTEM-1", "blaTEM-3"}]
        self.assertEqual(len(pair), 2)  # both directions
        for u in pair:
            self.assertEqual(u["reason"], "identical_kmer_sets")
            self.assertEqual(u["distinguishing_kmers"], 0)
        by_allele = {r["allele"]: r for r in rows}
        self.assertEqual(by_allele["blaTEM-1"]["pairs_with_no_distinguishing_kmer"], 1)

    def test_a_space_that_keeps_nothing_separates_nothing(self):
        rows, unsep, kept = acap.separability(self.refs, self.hashes, self.spaces, "blaTEM", 200)
        self.assertTrue(all(r["separable"] == 0 for r in rows))
        self.assertTrue(all(v.size == 0 for v in kept.values()))
        reasons = Counter(u["reason"] for u in unsep)
        self.assertTrue(reasons["sampled_but_no_column"])
        self.assertTrue(all(r["min_kept_distinguishing"] == 0 for r in rows))

    def test_a_space_that_keeps_every_sampled_hash_separates_the_differing_pair(self):
        rows, unsep, kept = acap.separability(self.refs, self.hashes, self.spaces, "blaTEM", 20)
        by_allele = {r["allele"]: r for r in rows}
        self.assertEqual(by_allele["blaTEM-2"]["separable"], 2)
        self.assertEqual(by_allele["blaTEM-1"]["separable"], 1)  # separable from -2, not from its copy
        self.assertEqual(by_allele["blaTEM-1"]["not_separable"], 1)
        self.assertAlmostEqual(float(by_allele["blaTEM-1"]["separable_fraction"]), 0.5)
        self.assertTrue(all(v.size > 0 for v in kept.values()))
        self.assertFalse([u for u in unsep if {u["allele"], u["other_allele"]} == {"blaTEM-1", "blaTEM-2"}])

    def test_every_allele_is_measured_against_every_other_in_both_directions(self):
        rows, _, _ = acap.separability(self.refs, self.hashes, self.spaces, "blaCMY", 50)
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(r["family_members"] == 2 for r in rows))
        self.assertTrue(all(r["separable"] + r["not_separable"] == 2 for r in rows))
        self.assertTrue(all(float(r["distinguishing_kmers_median"]) >= 0 for r in rows))

    def test_the_spectrum_rows_name_the_class_an_allele_is_not_separable_from(self):
        rows, unsep, _ = acap.separability(self.refs, self.hashes, self.spaces, "blaTEM", 200)
        spec = acap.spectrum_rows(self.refs, unsep, rows, "blaTEM", 200)
        by_allele = {r["allele"]: r for r in spec}
        # blaTEM-1 is extended-spectrum; -2 is inhibitor-resistant and -3 unqualified
        self.assertEqual(by_allele["blaTEM-1"]["other_class_alleles"], 2)
        self.assertEqual(by_allele["blaTEM-1"]["separable_from_every_other_class"], "no")
        self.assertEqual(sorted(by_allele["blaTEM-1"]["nearest_unseparated_class"].split(",")),
                         ["inhibitor-resistant", "unqualified"])
        self.assertEqual(by_allele["blaTEM-1"]["not_separable_from_other_class"], 2)

    def test_an_allele_separable_from_every_other_class_says_so(self):
        rows, unsep, _ = acap.separability(self.refs, self.hashes, self.spaces, "blaTEM", 20)
        spec = acap.spectrum_rows(self.refs, unsep, rows, "blaTEM", 20)
        by_allele = {r["allele"]: r for r in spec}
        self.assertEqual(by_allele["blaTEM-2"]["separable_from_every_other_class"], "yes")
        self.assertEqual(by_allele["blaTEM-2"]["nearest_unseparated_class"], NA)
        self.assertEqual(float(by_allele["blaTEM-2"]["separable_fraction_other_class"]), 1.0)


class CallTests(unittest.TestCase):
    def calls(self, isolates=("I1", "I2", "I3")):
        with tempfile.TemporaryDirectory() as tmp:
            d = write_calls(Path(tmp) / "dec", list(isolates))
            return acap.read_calls(d, acap.FAMILIES)

    def test_only_the_acquired_calls_of_the_families_in_scope_are_read(self):
        calls = self.calls()
        self.assertTrue(calls)
        self.assertEqual({c["family"] for c in calls}, {"blaTEM", "blaCTX-M"})
        self.assertNotIn("gyrA_S83L", {c["symbol"] for c in calls})
        self.assertEqual({c["level"] for c in calls}, {"allele", "family"})

    def test_a_call_of_the_family_symbol_itself_is_a_family_level_call(self):
        calls = self.calls()
        family_level = [c for c in calls if c["level"] == "family"]
        self.assertTrue(family_level)
        self.assertTrue(all(c["symbol"] == c["family"] for c in family_level))

    def test_the_resolution_table_counts_the_calls_and_the_isolates(self):
        calls = self.calls()
        rows = acap.resolution_table(calls, {"I1"})
        scopes = {r["scope"] for r in rows}
        self.assertEqual(scopes, {"all_calls", "study_isolates"})
        study = [r for r in rows if r["scope"] == "study_isolates"]
        self.assertTrue(all(r["isolates"] == 1 for r in study))
        every = [r for r in rows if r["scope"] == "all_calls" and r["family"] == "blaTEM"
                 and r["level"] == "allele"]
        self.assertEqual(sum(r["calls"] for r in every), sum(1 for c in calls if c["family"] == "blaTEM"
                                                             and c["level"] == "allele"))

    def test_the_call_summary_joins_the_calls_to_the_separability(self):
        calls = self.calls()
        sep_by = {("blaTEM", s, "blaTEM-1"): {"not_separable": 0 if s == 20 else 1, "separable": 2}
                  for s in acap.DENSITIES}
        spec_by = {("blaTEM", s, "blaTEM-1"): "yes" if s == 20 else "no" for s in acap.DENSITIES}
        refs = {f: {} for f in acap.FAMILIES}
        refs["blaTEM"] = {"blaTEM-1": {}}
        rows = acap.call_summary(calls, sep_by, spec_by, {"I1"}, refs)
        self.assertEqual(len(rows), 2 * len(acap.FAMILIES) * len(acap.DENSITIES))
        tem = {(r["scaled"], r["scope"]): r for r in rows if r["family"] == "blaTEM"}
        self.assertEqual(tem[(20, "all_calls")]["calls_allele_fully_separable"], 3)
        self.assertEqual(tem[(200, "all_calls")]["calls_allele_fully_separable"], 0)
        self.assertEqual(tem[(20, "all_calls")]["calls_spectrum_separable"], 3)
        self.assertEqual(tem[(20, "study_isolates")]["calls"], 2)
        self.assertIn("blaTEM-999", tem[(20, "all_calls")]["alleles_not_in_reference"])

    def test_a_family_outside_the_spectrum_scope_leaves_those_columns_blank(self):
        calls = self.calls()
        rows = acap.call_summary(calls, {}, {}, set(), {f: {} for f in acap.FAMILIES})
        ctx = [r for r in rows if r["family"] == "blaCTX-M"]
        self.assertTrue(ctx)
        self.assertTrue(all(r["calls_spectrum_separable"] == NA for r in ctx))
        self.assertTrue(all(r["calls_spectrum_not_separable"] == NA for r in ctx))

    def test_a_family_with_no_calls_reports_no_fraction(self):
        rows = acap.call_summary([], {}, {}, set(), {f: {} for f in acap.FAMILIES})
        self.assertTrue(all(r["allele_level_fraction"] == NA for r in rows))
        self.assertTrue(all(r["calls"] == 0 for r in rows))


class RescueTests(unittest.TestCase):
    def test_the_bridge_reports_the_families_of_each_rescue_drug_resistant_isolates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_rescue(Path(tmp) / "rep")
            calls = [{"isolate_id": "I1", "family": "blaTEM", "symbol": "blaTEM-1", "level": "allele"},
                     {"isolate_id": "I1", "family": "blaCMY", "symbol": "blaCMY-2", "level": "family"},
                     {"isolate_id": "I2", "family": "blaTEM", "symbol": "blaTEM-1", "level": "allele"}]
            sep_by = {("blaTEM", 200, "blaTEM-1"): {"separable": 1, "not_separable": 1},
                      ("blaTEM", 50, "blaTEM-1"): {"separable": 2, "not_separable": 0}}
            rows, n = acap.rescue_bridge(calls, sep_by, path, {"cefazolin": {"I1", "I2"},
                                                               "cefepime": {"I1"}})
            self.assertEqual(n, 2)  # only the two R1 rows of the rescue drugs
            self.assertEqual({r["antimicrobial"] for r in rows}, set(acap.RESCUE_DRUGS))
            tem = [r for r in rows if r["antimicrobial"] == "cefazolin" and r["family"] == "blaTEM"][0]
            self.assertEqual(tem["resistant_isolates_with_family"], 2)
            self.assertEqual(tem["allele_level"], 2)
            self.assertEqual(tem["isolates_gaining_full_separability"], 2)
            self.assertAlmostEqual(float(tem["mean_separable_fraction_200"]), 0.5)
            self.assertAlmostEqual(float(tem["mean_separable_fraction_50"]), 1.0)
            self.assertAlmostEqual(float(tem["gap_rescue_scaled_50"]), 0.195)

    def test_a_family_level_call_carries_no_separability(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_rescue(Path(tmp) / "rep")
            calls = [{"isolate_id": "I1", "family": "blaCMY", "symbol": "blaCMY", "level": "family"}]
            rows, _ = acap.rescue_bridge(calls, {}, path, {"cefazolin": {"I1"}})
            cmy = [r for r in rows if r["family"] == "blaCMY"][0]
            self.assertEqual((cmy["allele_level"], cmy["family_level"]), (0, 1))
            self.assertEqual(cmy["mean_separable_fraction_200"], NA)
            self.assertEqual(cmy["isolates_gaining_full_separability"], 0)

    def test_a_drug_with_no_resistant_carrier_has_no_row(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write_rescue(Path(tmp) / "rep")
            rows, _ = acap.rescue_bridge([], {}, path, {})
            self.assertEqual(rows, [])


# ------------------------------------------------------------ end-to-end

class EndToEndTests(unittest.TestCase):
    """Every command over the synthetic reference database, with the 150-isolate study supplying the
    common cohort the calls are scoped to."""

    @classmethod
    def setUpClass(cls):
        import synthetic_study
        cls.study = study = synthetic_study.load_benchmark_study()
        root = cls.root = study.root
        cls.bench = study.out
        cls.population, cls.baseline = root / "population", root / "baseline"
        cls.db = write_database(root / "amrfinder_db")
        cls.representation = write_spaces(root / "representation_ac", cls.db)
        write_rescue(cls.representation)
        isolates = sorted({r["isolate_id"] for r in
                           pop.read_tsv(cls.baseline / "genotype_phenotype_endpoints.tsv")})
        cls.isolates = isolates
        cls.dec = write_calls(root / "decomposition_ac", isolates[:20] + ["PDTNOTINSTUDY.1"])
        cls.upstream_files = dict(acap.UPSTREAM_FILES)
        acap.UPSTREAM_FILES["generalisation_config"] = str(study.config_path)
        cls.outdir = root / "allele_capture"
        cls.config_path = root / "allele_capture.json"
        cls.common = ["--config", str(cls.config_path), "--outdir", str(cls.outdir),
                      "--decomposition", str(cls.dec), "--representation", str(cls.representation),
                      "--database", str(cls.db), "--benchmark", str(cls.bench),
                      "--population", str(cls.population), "--baseline", str(cls.baseline)]
        cls.codes = {}
        with patch("sys.stdout"):
            cls.codes["freeze"] = acap.main(["freeze", *cls.common])
            cls.codes["check"] = acap.main(["check", *cls.common])
            cls.codes["run"] = acap.main(["run", *cls.common])
            cls.codes["report"] = acap.main(["report", *cls.common])
        cls.config = acap.load_config(cls.config_path)

    @classmethod
    def tearDownClass(cls):
        acap.UPSTREAM_FILES.clear()
        acap.UPSTREAM_FILES.update(cls.upstream_files)
        cls.study.tearDownClass()

    def read(self, key):
        return pop.read_tsv(acap.paths(self.outdir)[key])

    def test_every_command_succeeded(self):
        self.assertEqual(set(self.codes.values()), {0})

    def test_the_manifest_counts_the_reference_alleles_and_their_classes(self):
        manifest = json.loads(acap.paths(self.outdir)["manifest"].read_text(encoding="utf-8"))
        self.assertEqual(manifest["reference_alleles"], {f: 3 for f in acap.FAMILIES})
        self.assertEqual(manifest["spectrum_classes"]["blaCTX-M"], {"extended-spectrum": 3})
        self.assertIn("inhibitor-resistant", manifest["spectrum_classes"]["blaTEM"])

    def test_the_allele_index_counts_the_sampled_and_the_kept_kmers(self):
        rows = self.read("alleles")
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertGreaterEqual(int(row["kmers"]), int(row["valid_kmers"]))
            self.assertGreaterEqual(int(row["unique_hashes"]), int(row["sampled_scaled_20"]))
            self.assertGreaterEqual(int(row["sampled_scaled_20"]), int(row["sampled_scaled_200"]))
            for s in acap.DENSITIES:
                self.assertGreaterEqual(int(row[f"sampled_scaled_{s}"]), int(row[f"kept_scaled_{s}"]))
            self.assertEqual(int(row["kept_scaled_200"]), 0)  # this space keeps nothing
        shv = [r for r in rows if r["allele"] == "blaSHV-2"][0]
        self.assertLess(int(shv["valid_kmers"]), int(shv["kmers"]))  # the ambiguity code

    def test_the_separability_table_covers_every_allele_at_every_density(self):
        rows = self.read("separability")
        self.assertEqual(len(rows), 12 * len(acap.DENSITIES))
        self.assertEqual({int(r["scaled"]) for r in rows}, set(acap.DENSITIES))
        at_200 = [r for r in rows if int(r["scaled"]) == 200]
        self.assertTrue(all(int(r["separable"]) == 0 for r in at_200))
        # a one-base difference gives about thirty distinguishing k-mers, and at scaled 20 a family can
        # still sample none of them, so the differing allele is separable in some families and not all
        at_20 = [r for r in rows if int(r["scaled"]) == 20 and r["allele"].endswith("-2")]
        self.assertTrue(any(int(r["separable"]) == 2 for r in at_20))
        self.assertTrue(all(int(r["separable"]) + int(r["not_separable"]) == 2 for r in at_20))

    def test_the_unseparated_pairs_carry_a_reason(self):
        rows = self.read("unseparated")
        reasons = Counter(r["reason"] for r in rows)
        self.assertTrue(reasons["identical_kmer_sets"])
        self.assertTrue(reasons["sampled_but_no_column"])
        self.assertTrue(set(reasons) <= {"identical_kmer_sets", "sampled_but_no_column", "none_sampled"})

    def test_the_spectrum_table_is_written_for_the_families_the_database_contrasts(self):
        rows = self.read("spectrum")
        self.assertEqual({r["family"] for r in rows}, set(acap.SPECTRUM_FAMILIES))
        self.assertNotIn("blaCTX-M", {r["family"] for r in rows})
        self.assertEqual(len(rows), 3 * 3 * len(acap.DENSITIES))

    def test_the_resolution_table_separates_the_study_isolates(self):
        rows = self.read("resolution")
        every = sum(int(r["calls"]) for r in rows if r["scope"] == "all_calls")
        study = sum(int(r["calls"]) for r in rows if r["scope"] == "study_isolates")
        self.assertGreater(every, study)  # the isolate outside the cohort is dropped
        self.assertTrue(all(int(r["isolates"]) <= int(r["calls"]) for r in rows))

    def test_the_call_summary_reports_the_allele_level_share(self):
        rows = self.read("calls")
        self.assertEqual(len(rows), 2 * len(acap.FAMILIES) * len(acap.DENSITIES))
        tem = [r for r in rows if r["family"] == "blaTEM" and int(r["scaled"]) == 20
               and r["scope"] == "all_calls"][0]
        self.assertGreater(int(tem["allele_level_calls"]), 0)
        self.assertIn("blaTEM-999", tem["alleles_not_in_reference"])
        ctx = [r for r in rows if r["family"] == "blaCTX-M" and r["scope"] == "all_calls"][0]
        self.assertEqual(int(ctx["allele_level_calls"]), 0)
        self.assertEqual(float(ctx["allele_level_fraction"]), 0.0)

    def test_the_summary_reports_the_cohort_and_the_separable_counts(self):
        summary = json.loads(acap.paths(self.outdir)["summary"].read_text(encoding="utf-8"))
        self.assertEqual(summary["reference_alleles"], {f: 3 for f in acap.FAMILIES})
        self.assertEqual(summary["rescue_rows_read"], 2)
        self.assertGreater(summary["study_isolates"], 0)
        self.assertLessEqual(summary["study_isolates"], len(self.isolates))
        self.assertEqual(summary["separable_from_every_other_allele"]["blaTEM"]["200"], 0)
        self.assertEqual(summary["separable_from_every_other_allele"]["blaTEM"]["20"], 1)
        self.assertEqual(set(summary["resistant_isolates"]), set(acap.RESCUE_DRUGS))

    def test_the_run_stage_refuses_an_unsorted_feature_space(self):
        path = self.representation / "pilot" / "scaled_50_feature_hashes.npy"
        kept = np.load(path)
        np.save(path, kept[::-1].copy())
        try:
            with self.assertRaises(acap.UpstreamError) as e:
                with patch("sys.stdout"):
                    acap.stage_run(self.config, self.config_path, self.outdir, self.representation,
                                   self.db)
            self.assertIn("not sorted", str(e.exception))
        finally:
            np.save(path, kept)

    def test_a_changed_upstream_file_stops_the_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            db = write_database(Path(tmp) / "db", length=500)
            with self.assertRaises(acap.UpstreamError) as e:
                acap.check_upstream(self.config, self.dec, self.representation, db)
            self.assertIn("reference_cds_sha256", str(e.exception))

    def test_a_missing_upstream_file_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(acap.UpstreamError) as e:
                acap.upstream_block(self.dec, self.representation, Path(tmp))
            self.assertIn("reference_cds", str(e.exception))

    def test_the_manifest_is_read_against_the_config_it_was_written_for(self):
        p = acap.paths(self.outdir)
        acap.read_manifest(p, self.config_path)
        with tempfile.TemporaryDirectory() as tmp:
            other = Path(tmp) / "other.json"
            other.write_text('{"x": 1}', encoding="utf-8")
            with self.assertRaises(ValueError) as e:
                acap.read_manifest(p, other)
            self.assertIn("changed after check", str(e.exception))

    def test_the_commands_that_need_more_directories_say_so(self):
        with patch("sys.stderr"):
            with self.assertRaises(SystemExit):
                acap.main(["check", "--config", str(self.config_path), "--decomposition", str(self.dec),
                           "--representation", str(self.representation), "--database", str(self.db)])
            with self.assertRaises(SystemExit):
                acap.main(["report", "--config", str(self.config_path), "--outdir", str(self.outdir),
                           "--decomposition", str(self.dec), "--representation", str(self.representation),
                           "--database", str(self.db)])


if __name__ == "__main__":
    unittest.main()
