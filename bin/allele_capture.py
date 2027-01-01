#!/usr/bin/env python3
"""Allele-level capture in the beta-lactamase families (allele_capture_v1).

The capture definition used in the published tables calls a gene captured as
soon as one of its 31-mers falls in a kept column, so a beta-lactamase can be
reported as captured while the k-mers that tell a narrow-spectrum allele from an
extended-spectrum one are missing. This stage measures that directly, on the
reference sequences, and reports it beside the resolution of the caller itself,
which names only the family for a large share of calls. Design: decision 0019.

Commands, run in this order:
  freeze   write the analysis config with the upstream hashes; nothing is built
  check    verify the frozen inputs and the reference index, write the manifest
  run      k-mer sets per allele, pairwise and spectrum separability per density
  report   join to the calls, bridge to the stage 07 rescues, write the tables

Nothing here refits a model and nothing here touches the published tables.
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

VERSION = "1.0.0"
CONFIG_VERSION = "1.0.0"
ANALYSIS_VERSION = "allele_capture_v1"
NA = "NA"
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / "benchmark/cohorts/ecoli_research_v1/allele_capture_v1.json"
FAMILIES = ("blaTEM", "blaCTX-M", "blaCMY", "blaSHV")
DENSITIES = (200, 100, 50, 20)
REFERENCE_DENSITY = 200
SPECTRUM_FAMILIES = ("blaTEM", "blaSHV", "blaCMY")
RESCUE_DRUGS = ("cefazolin", "cefepime")
KSIZE = 31
HASH_SEED = 42
REQUIRED_KEYS = ("analysis_version", "config_version", "cohort_id", "description", "decision_record",
                 "families", "densities", "spectrum", "features", "upstream")

write_tsv, now = gb.write_tsv, gb.now


class UpstreamError(ValueError):
    pass


def resolve(path: str) -> Path:
    p = Path(path)
    return p if p.is_absolute() else ROOT / p


def fnum(v, digits: int = 6):
    return NA if v is None else round(float(v), digits)


# ---------------------------------------------------------------- config

def design() -> dict:
    return {
        "analysis_version": ANALYSIS_VERSION,
        "config_version": CONFIG_VERSION,
        "cohort_id": "ecoli_research_v1",
        "description": ("Whether the FracMinHash feature spaces retain k-mers that separate one "
                        "beta-lactamase allele from another, at four densities, with the caller's own "
                        "allele resolution reported alongside."),
        "decision_record": "docs/decisions/0019-ecoli-allele-capture.md",
        "families": list(FAMILIES),
        "densities": list(DENSITIES),
        "spectrum": {
            "source": "the product name of each AMRFinderPlus reference CDS record",
            "classes": ["extended-spectrum", "broad-spectrum", "inhibitor-resistant", "carbapenemase",
                        "cephalosporinase", "unqualified"],
            "families": list(SPECTRUM_FAMILIES),
            "note": ("blaCTX-M is reported under the pairwise measure only: 265 of its 267 references are "
                     "annotated extended-spectrum, so the database supplies no spectrum contrast inside "
                     "the family"),
        },
        "features": {"ksize": KSIZE, "hash_seed": HASH_SEED, "reference_density": REFERENCE_DENSITY,
                     "note": ("the feature spaces built by representation_sensitivity_v1, used as they "
                              "stand; a k-mer counts as sampled when its hash falls below the density's "
                              "threshold and as kept when it also carries a column of that space")},
        "rescue_drugs": list(RESCUE_DRUGS),
    }


def load_config(path: Path) -> dict:
    config = json.loads(Path(path).read_text(encoding="utf-8"))
    for key in REQUIRED_KEYS:
        if key not in config:
            raise ValueError(f"analysis config lacks {key}")
    if config["analysis_version"] != ANALYSIS_VERSION or config["config_version"] != CONFIG_VERSION:
        raise ValueError(f"this builder reads {ANALYSIS_VERSION} config {CONFIG_VERSION} only")
    if tuple(config["families"]) != FAMILIES or tuple(config["densities"]) != DENSITIES:
        raise ValueError("the config's families or densities are not the frozen ones")
    if config["features"]["ksize"] != KSIZE or config["features"]["hash_seed"] != HASH_SEED:
        raise ValueError("the config does not pin the published k-mer parameters")
    return config


def paths(outdir: Path) -> dict:
    o = Path(outdir)
    return {"root": o, "manifest": o / "allele_capture_manifest.json",
            "alleles": o / "allele_index.tsv", "resolution": o / "catalogue_resolution.tsv",
            "separability": o / "allele_separability.tsv", "unseparated": o / "unseparated_pairs.tsv",
            "spectrum": o / "spectrum_separability.tsv", "calls": o / "called_allele_summary.tsv",
            "rescue": o / "rescue_bridge.tsv", "summary": o / "summary.json",
            "kmers": o / "allele_kmers.npz"}


# ---------------------------------------------------------------- upstream

UPSTREAM_FILES = {
    "generalisation_config": "benchmark/cohorts/ecoli_research_v1/generalisation_v1.json",
    "error_decomposition_config": "benchmark/cohorts/ecoli_research_v1/error_decomposition_v1.json",
    "representation_config": "benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1.json",
}


def space_files(representation_dir: Path) -> dict:
    pilot = Path(representation_dir) / "pilot"
    return {s: (pilot / f"scaled_{s}_feature_hashes.npy", pilot / f"scaled_{s}_feature_pattern.npy")
            for s in DENSITIES}


def upstream_block(decomposition_dir: Path, representation_dir: Path, db: Path) -> dict:
    files = {name: resolve(path) for name, path in UPSTREAM_FILES.items()}
    files["reference_cds"] = Path(db) / "AMR_CDS.fa"
    files["family_hierarchy"] = Path(db) / "fam.tsv"
    files["amr_calls"] = Path(decomposition_dir) / "amr_calls.tsv.gz"
    files["determinant_capture_summary"] = Path(decomposition_dir) / "determinant_capture_summary.tsv"
    files["gap_rescue"] = Path(representation_dir) / "tables" / "generalisation_gap_rescue.tsv"
    for s, (h, p) in space_files(representation_dir).items():
        files[f"feature_hashes_scaled_{s}"] = h
        files[f"feature_pattern_scaled_{s}"] = p
    missing = sorted(name for name, path in files.items() if not path.exists())
    if missing:
        raise UpstreamError(f"frozen input missing: {missing}")
    out = {}
    for name, path in sorted(files.items()):
        if name in UPSTREAM_FILES:
            out[name] = str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)
        out[f"{name}_sha256"] = pop.sha256(path)
    return out


def check_upstream(config: dict, decomposition_dir: Path, representation_dir: Path, db: Path) -> dict:
    got = upstream_block(decomposition_dir, representation_dir, db)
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


# ---------------------------------------------------------------- the reference index

SPECTRUM_WORDS = (("extended-spectrum", "extended-spectrum"), ("broad-spectrum", "broad-spectrum"),
                  ("inhibitor-resistant", "inhibitor-resistant"), ("carbapenem", "carbapenemase"),
                  ("cephalosporin", "cephalosporinase"), ("ampc", "cephalosporinase"))


def spectrum_class(product: str) -> str:
    low = product.lower()
    for word, name in SPECTRUM_WORDS:
        if word in low:
            return name
    return "unqualified"


def read_references(db: Path, families: tuple) -> dict:
    """Allele records of the families in scope, keyed by allele symbol.

    The reference CDS file is lower case and carries IUPAC ambiguity codes, so sequences are upper
    cased here and k-mers holding a code other than ACGT are dropped where the hashes are taken."""
    want = set(families)
    out, name, product, seq = {}, None, None, []
    def flush():
        if name is None:
            return
        allele, family = name
        out.setdefault(family, {})[allele] = {"allele": allele, "family": family,
                                              "spectrum": spectrum_class(product),
                                              "sequence": "".join(seq).upper(), "product": product}
    with (Path(db) / "AMR_CDS.fa").open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                fields = line[1:].split(" ")[0].split("|")
                name, product, seq = None, None, []
                if len(fields) >= 7 and fields[5] in want:
                    name, product = (fields[4], fields[5]), fields[6]
            elif name is not None:
                seq.append(line.strip())
        flush()
    for family in families:
        if family not in out or not out[family]:
            raise UpstreamError(f"no reference alleles for {family}")
    return out


def allele_hashes(sequence: str, mh) -> np.ndarray:
    """Every canonical 31-mer hash of a reference allele, sorted and unique.

    sourmash skips a k-mer holding a character other than ACGT when force is set, which is how the
    published capture code treats the ambiguity codes in this file."""
    if len(sequence) < KSIZE:
        return np.zeros(0, dtype=np.uint64)
    return np.unique(np.asarray(mh.seq_to_hashes(sequence, force=True), dtype=np.uint64))


def valid_kmers(sequence: str) -> int:
    return sum(1 for j in range(len(sequence) - KSIZE + 1)
               if not set(sequence[j:j + KSIZE]) - set("ACGT"))


ALLELE_FIELDS = ("family", "allele", "spectrum", "length", "kmers", "valid_kmers", "unique_hashes",
                 "sampled_scaled_200", "sampled_scaled_100", "sampled_scaled_50", "sampled_scaled_20",
                 "kept_scaled_200", "kept_scaled_100", "kept_scaled_50", "kept_scaled_20", "product")


# ---------------------------------------------------------------- separability

def kept_mask(hashes: np.ndarray, space_hashes: np.ndarray) -> np.ndarray:
    """Which of `hashes` carry a column of the space, by lookup into its sorted kept-hash array."""
    if hashes.size == 0 or space_hashes.size == 0:
        return np.zeros(hashes.size, dtype=bool)
    i = np.clip(np.searchsorted(space_hashes, hashes), 0, space_hashes.size - 1)
    return space_hashes[i] == hashes


SEP_FIELDS = ("family", "scaled", "allele", "spectrum", "family_members", "separable", "not_separable",
              "separable_fraction", "min_kept_distinguishing", "median_kept_distinguishing",
              "pairs_with_no_distinguishing_kmer", "pairs_sampled_none", "distinguishing_kmers_median")

UNSEP_FIELDS = ("family", "scaled", "allele", "other_allele", "spectrum", "other_spectrum",
                "distinguishing_kmers", "sampled", "kept", "reason")

SPECTRUM_FIELDS = ("family", "scaled", "allele", "spectrum", "other_class_alleles",
                   "separable_from_other_class", "not_separable_from_other_class",
                   "separable_fraction_other_class", "separable_from_every_other_class",
                   "nearest_unseparated_class")


def separability(refs: dict, hashes: dict, spaces: dict, family: str, scaled: int):
    """Per allele of one family at one density: which other alleles of the family it is separable from.

    A is separable from B when at least one 31-mer occurring in A and not in B carries a column of the
    space. Both directions are measured, because the k-mers of A that B lacks are not the k-mers of B
    that A lacks."""
    alleles = sorted(refs[family])
    space_hashes, max_hash = spaces[scaled], gb.max_hash(scaled)
    hv = {a: hashes[family][a] for a in alleles}
    kept = {}
    for a in alleles:
        h = hv[a]
        s = h[h < np.uint64(max_hash)]
        kept[a] = s[kept_mask(s, space_hashes)]
    rows, unsep = [], []
    for a in alleles:
        n_sep, n_not = 0, 0
        kept_counts, dist_counts, no_dist, no_sampled = [], [], 0, 0
        for b in alleles:
            if a == b:
                continue
            diff = np.setdiff1d(hv[a], hv[b], assume_unique=True)
            dist_counts.append(int(diff.size))
            if diff.size == 0:
                no_dist += 1
                n_not += 1
                unsep.append({"family": family, "scaled": scaled, "allele": a, "other_allele": b,
                              "spectrum": refs[family][a]["spectrum"],
                              "other_spectrum": refs[family][b]["spectrum"],
                              "distinguishing_kmers": 0, "sampled": 0, "kept": 0,
                              "reason": "identical_kmer_sets"})
                continue
            sampled = diff[diff < np.uint64(max_hash)]
            if sampled.size == 0:
                no_sampled += 1
                n_not += 1
                unsep.append({"family": family, "scaled": scaled, "allele": a, "other_allele": b,
                              "spectrum": refs[family][a]["spectrum"],
                              "other_spectrum": refs[family][b]["spectrum"],
                              "distinguishing_kmers": int(diff.size), "sampled": 0, "kept": 0,
                              "reason": "none_sampled"})
                continue
            k = int(np.count_nonzero(kept_mask(sampled, space_hashes)))
            kept_counts.append(k)
            if k:
                n_sep += 1
            else:
                n_not += 1
                unsep.append({"family": family, "scaled": scaled, "allele": a, "other_allele": b,
                              "spectrum": refs[family][a]["spectrum"],
                              "other_spectrum": refs[family][b]["spectrum"],
                              "distinguishing_kmers": int(diff.size), "sampled": int(sampled.size),
                              "kept": 0, "reason": "sampled_but_no_column"})
        total = n_sep + n_not
        rows.append({"family": family, "scaled": scaled, "allele": a,
                     "spectrum": refs[family][a]["spectrum"], "family_members": total,
                     "separable": n_sep, "not_separable": n_not,
                     "separable_fraction": fnum(n_sep / total if total else None),
                     "min_kept_distinguishing": min(kept_counts) if kept_counts else 0,
                     "median_kept_distinguishing": fnum(float(np.median(kept_counts)) if kept_counts else None, 1),
                     "pairs_with_no_distinguishing_kmer": no_dist, "pairs_sampled_none": no_sampled,
                     "distinguishing_kmers_median": fnum(float(np.median(dist_counts)) if dist_counts else None, 1)})
    return rows, unsep, kept


def spectrum_rows(refs: dict, unsep: list, sep: list, family: str, scaled: int) -> list:
    """Whether each allele is separable from every reference allele of a different spectrum class."""
    by_class = defaultdict(list)
    for a, rec in refs[family].items():
        by_class[rec["spectrum"]].append(a)
    failed = defaultdict(set)
    for u in unsep:
        if u["family"] == family and u["scaled"] == scaled and u["other_spectrum"] != u["spectrum"]:
            failed[u["allele"]].add(u["other_spectrum"])
    rows = []
    for a in sorted(refs[family]):
        cls = refs[family][a]["spectrum"]
        others = sum(len(v) for k, v in by_class.items() if k != cls)
        bad = failed.get(a, set())
        n_bad = sum(1 for u in unsep if u["family"] == family and u["scaled"] == scaled
                    and u["allele"] == a and u["other_spectrum"] != cls)
        rows.append({"family": family, "scaled": scaled, "allele": a, "spectrum": cls,
                     "other_class_alleles": others, "separable_from_other_class": others - n_bad,
                     "not_separable_from_other_class": n_bad,
                     # the primary quantity: the strict column below is almost always "no", because a
                     # family holds more than a hundred alleles of other classes and one failure sets it
                     "separable_fraction_other_class": fnum((others - n_bad) / others if others else None),
                     "separable_from_every_other_class": "no" if bad else "yes",
                     "nearest_unseparated_class": ",".join(sorted(bad)) if bad else NA})
    return rows


# ---------------------------------------------------------------- the calls

RESOLUTION_FIELDS = ("family", "scope", "level", "method", "calls", "isolates")


def read_calls(decomposition_dir: Path, families: tuple) -> list:
    rows = []
    want = set(families)
    with gzip.open(Path(decomposition_dir) / "amr_calls.tsv.gz", "rt", encoding="utf-8") as handle:
        import csv
        csv.field_size_limit(10 ** 9)
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["element_subtype"] != "AMR":
                continue
            sym = r["element_symbol"]
            family = sym if sym in want else next((f for f in want if sym.startswith(f + "-")), None)
            if family is None:
                continue
            rows.append({"isolate_id": r["isolate_id"], "family": family, "symbol": sym,
                         "level": "family" if sym == family else "allele", "method": r["method"],
                         "identity": r["identity"], "closest_reference": r["closest_reference"]})
    return rows


def resolution_table(calls: list, cohort_isolates: set) -> list:
    out = []
    for scope, keep in (("all_calls", None), ("study_isolates", cohort_isolates)):
        agg = defaultdict(lambda: [0, set()])
        for c in calls:
            if keep is not None and c["isolate_id"] not in keep:
                continue
            key = (c["family"], c["level"], c["method"])
            agg[key][0] += 1
            agg[key][1].add(c["isolate_id"])
        for (family, level, method), (n, iso) in sorted(agg.items()):
            out.append({"family": family, "scope": scope, "level": level, "method": method,
                        "calls": n, "isolates": len(iso)})
    return out


CALL_FIELDS = ("family", "scaled", "scope", "calls", "allele_level_calls", "family_level_calls",
               "allele_level_fraction", "calls_allele_fully_separable", "calls_allele_not_separable",
               "calls_spectrum_separable", "calls_spectrum_not_separable", "alleles_called",
               "alleles_not_in_reference")


def call_summary(calls: list, sep_by: dict, spec_by: dict, cohort_isolates: set, refs: dict) -> list:
    out = []
    for scope, keep in (("all_calls", None), ("study_isolates", cohort_isolates)):
        rows = [c for c in calls if keep is None or c["isolate_id"] in keep]
        for family in FAMILIES:
            fam_rows = [c for c in rows if c["family"] == family]
            allele_rows = [c for c in fam_rows if c["level"] == "allele"]
            missing = sorted({c["symbol"] for c in allele_rows if c["symbol"] not in refs[family]})
            for scaled in DENSITIES:
                full = sum(1 for c in allele_rows
                           if sep_by.get((family, scaled, c["symbol"]), {}).get("not_separable") == 0)
                notsep = len(allele_rows) - full - sum(
                    1 for c in allele_rows if (family, scaled, c["symbol"]) not in sep_by)
                spec_ok = sum(1 for c in allele_rows
                              if spec_by.get((family, scaled, c["symbol"])) == "yes")
                spec_no = sum(1 for c in allele_rows
                              if spec_by.get((family, scaled, c["symbol"])) == "no")
                out.append({"family": family, "scaled": scaled, "scope": scope, "calls": len(fam_rows),
                            "allele_level_calls": len(allele_rows),
                            "family_level_calls": len(fam_rows) - len(allele_rows),
                            "allele_level_fraction": fnum(len(allele_rows) / len(fam_rows)
                                                          if fam_rows else None),
                            "calls_allele_fully_separable": full,
                            "calls_allele_not_separable": notsep,
                            "calls_spectrum_separable": spec_ok if family in SPECTRUM_FAMILIES else NA,
                            "calls_spectrum_not_separable": spec_no if family in SPECTRUM_FAMILIES else NA,
                            "alleles_called": len({c["symbol"] for c in allele_rows}),
                            "alleles_not_in_reference": ",".join(missing) if missing else NA})
    return out


RESCUE_FIELDS = ("antimicrobial", "holdout_strategy", "gap_rescue_scaled_50", "family",
                 "resistant_isolates_with_family", "allele_level", "family_level",
                 "mean_separable_fraction_200", "mean_separable_fraction_50",
                 "isolates_gaining_full_separability")


def rescue_bridge(calls: list, sep_by: dict, rescue_path: Path, resistant: dict) -> tuple:
    """For the drugs the denser run rescued, the beta-lactamases of their resistant isolates.

    Scoped to the resistant common-cohort endpoints of each rescue drug, which is the set whose calls
    the rescue could have come from. This is an association and not a test: the rescue is measured per
    drug and holdout, not per endpoint, so the table says which families carry the drug's resistance and
    whether their alleles gained separability, and nothing stronger."""
    rescue = [r for r in pop.read_tsv(rescue_path)
              if r.get("antimicrobial") in RESCUE_DRUGS and r.get("representation") == "R1"]
    by_isolate = defaultdict(list)
    for c in calls:
        by_isolate[c["isolate_id"]].append(c)
    rows = []
    for r in rescue:
        drug = r["antimicrobial"]
        isolates = resistant.get(drug, set())
        for family in FAMILIES:
            carriers = [i for i in isolates if any(c["family"] == family for c in by_isolate.get(i, []))]
            if not carriers:
                continue
            allele_level = [c for i in carriers for c in by_isolate[i]
                            if c["family"] == family and c["level"] == "allele"]
            fam_level = sum(1 for i in carriers for c in by_isolate[i]
                            if c["family"] == family and c["level"] == "family")
            f200, f50, gained = [], [], 0
            for c in allele_level:
                a2 = sep_by.get((family, 200, c["symbol"]))
                a5 = sep_by.get((family, 50, c["symbol"]))
                if a2 is None or a5 is None:
                    continue
                f200.append(a2["separable"] / (a2["separable"] + a2["not_separable"]))
                f50.append(a5["separable"] / (a5["separable"] + a5["not_separable"]))
                gained += (a2["not_separable"] > 0) and (a5["not_separable"] == 0)
            rows.append({"antimicrobial": drug, "holdout_strategy": r["holdout_strategy"],
                         "gap_rescue_scaled_50": fnum(float(r["gap_rescue"])),
                         "family": family, "resistant_isolates_with_family": len(carriers),
                         "allele_level": len(allele_level), "family_level": fam_level,
                         "mean_separable_fraction_200": fnum(float(np.mean(f200)) if f200 else None),
                         "mean_separable_fraction_50": fnum(float(np.mean(f50)) if f50 else None),
                         "isolates_gaining_full_separability": gained})
    return rows, len(rescue)


# ---------------------------------------------------------------- stages

def stage_freeze(config_path: Path, decomposition_dir: Path, representation_dir: Path, db: Path) -> dict:
    config = design()
    config["upstream"] = upstream_block(decomposition_dir, representation_dir, db)
    gb.write_json(Path(config_path), config)
    return {"config": str(config_path), "config_sha256": pop.sha256(Path(config_path)),
            "families": list(FAMILIES), "densities": list(DENSITIES)}


def stage_check(config: dict, config_path: Path, outdir: Path, decomposition_dir: Path,
                representation_dir: Path, db: Path) -> dict:
    p = paths(outdir)
    p["root"].mkdir(parents=True, exist_ok=True)
    up = check_upstream(config, decomposition_dir, representation_dir, db)
    refs = read_references(db, FAMILIES)
    counts = {f: len(refs[f]) for f in FAMILIES}
    spectra = {f: dict(Counter(r["spectrum"] for r in refs[f].values())) for f in FAMILIES}
    manifest = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
                "config_sha256": pop.sha256(config_path), "upstream": up,
                "reference_alleles": counts, "spectrum_classes": spectra, "written_at": now()}
    gb.write_json(p["manifest"], manifest)
    return {"reference_alleles": counts, "spectrum_classes": spectra}


def stage_run(config: dict, config_path: Path, outdir: Path, representation_dir: Path, db: Path) -> dict:
    import sourmash
    p = paths(outdir)
    read_manifest(p, config_path)
    refs = read_references(db, FAMILIES)
    mh = sourmash.MinHash(n=0, ksize=KSIZE, scaled=1, seed=HASH_SEED)
    hashes = {f: {a: allele_hashes(r["sequence"], mh) for a, r in refs[f].items()} for f in FAMILIES}
    spaces = {s: np.load(h) for s, (h, _) in space_files(representation_dir).items()}
    for s, arr in spaces.items():
        if arr.size and not np.all(arr[:-1] <= arr[1:]):
            raise UpstreamError(f"the kept-hash array of scaled {s} is not sorted")
    sep_rows, unsep_rows, spec_rows, allele_rows = [], [], [], []
    kept_counts = {}
    for family in FAMILIES:
        fam_unsep = []
        for scaled in DENSITIES:
            rows, unsep, kept = separability(refs, hashes, spaces, family, scaled)
            sep_rows.extend(rows)
            unsep_rows.extend(unsep)
            fam_unsep.extend(unsep)
            kept_counts[(family, scaled)] = {a: int(v.size) for a, v in kept.items()}
            print(f"{now()} {family} scaled {scaled}: "
                  f"{sum(1 for r in rows if r['not_separable'] == 0)}/{len(rows)} alleles separable "
                  f"from every other", flush=True)
        if family in SPECTRUM_FAMILIES:
            for scaled in DENSITIES:
                spec_rows.extend(spectrum_rows(refs, fam_unsep, sep_rows, family, scaled))
    for family in FAMILIES:
        for a, rec in sorted(refs[family].items()):
            h = hashes[family][a]
            row = {"family": family, "allele": a, "spectrum": rec["spectrum"],
                   "length": len(rec["sequence"]),
                   "kmers": max(len(rec["sequence"]) - KSIZE + 1, 0),
                   "valid_kmers": valid_kmers(rec["sequence"]), "unique_hashes": int(h.size),
                   "product": rec["product"]}
            for s in DENSITIES:
                row[f"sampled_scaled_{s}"] = int(np.count_nonzero(h < np.uint64(gb.max_hash(s))))
                row[f"kept_scaled_{s}"] = kept_counts[(family, s)][a]
            allele_rows.append(row)
    write_tsv(p["alleles"], ALLELE_FIELDS, allele_rows)
    write_tsv(p["separability"], SEP_FIELDS, sep_rows)
    write_tsv(p["unseparated"], UNSEP_FIELDS, unsep_rows)
    write_tsv(p["spectrum"], SPECTRUM_FIELDS, spec_rows)
    return {"alleles": len(allele_rows), "separability_rows": len(sep_rows),
            "unseparated_pairs": len(unsep_rows), "spectrum_rows": len(spec_rows)}


def common_cohort(config: dict, benchmark_dir: Path, population: Path, baseline: Path) -> tuple:
    """The isolates carrying a common-cohort endpoint, and the resistant isolates of each rescue drug.

    Built from the published benchmark config through the published loader, so the cohort here is the
    one the models were fitted on and not the wider set of verified genomes."""
    gpath = resolve(config["upstream"]["generalisation_config"])
    inputs = gb.load_inputs(gpath, population, baseline, Path(benchmark_dir) / "genome_verification.tsv")
    isolates, resistant = set(), defaultdict(set)
    for drug in sorted({e["antimicrobial"] for e in inputs["endpoints"]}):
        de = [e for e in inputs["endpoints"] if e["antimicrobial"] == drug]
        members, _ = gb.cohort_members(de, "common", "random")
        for e in members:
            isolates.add(e["isolate_id"])
            if e["phenotype"] == "R":
                resistant[drug].add(e["isolate_id"])
    return isolates, resistant


def stage_report(config: dict, config_path: Path, outdir: Path, decomposition_dir: Path,
                 representation_dir: Path, db: Path, benchmark_dir: Path, population: Path,
                 baseline: Path) -> dict:
    p = paths(outdir)
    read_manifest(p, config_path)
    refs = read_references(db, FAMILIES)
    calls = read_calls(decomposition_dir, FAMILIES)
    cohort, resistant = common_cohort(config, benchmark_dir, population, baseline)
    sep_by = {(r["family"], int(r["scaled"]), r["allele"]):
              {"not_separable": int(r["not_separable"]), "separable": int(r["separable"])}
              for r in pop.read_tsv(p["separability"])}
    spec_by = {(r["family"], int(r["scaled"]), r["allele"]): r["separable_from_every_other_class"]
               for r in pop.read_tsv(p["spectrum"])}
    write_tsv(p["resolution"], RESOLUTION_FIELDS, resolution_table(calls, cohort))
    call_rows = call_summary(calls, sep_by, spec_by, cohort, refs)
    write_tsv(p["calls"], CALL_FIELDS, call_rows)
    rescue_path = Path(representation_dir) / "tables" / "generalisation_gap_rescue.tsv"
    rescue_rows, n_rescue = rescue_bridge(calls, sep_by, rescue_path, resistant)
    write_tsv(p["rescue"], RESCUE_FIELDS, rescue_rows)
    summary = {"analysis_version": config["analysis_version"], "builder_version": VERSION,
               "config_sha256": pop.sha256(config_path),
               "calls": {f: sum(1 for c in calls if c["family"] == f) for f in FAMILIES},
               "allele_level": {f: sum(1 for c in calls if c["family"] == f and c["level"] == "allele")
                                for f in FAMILIES},
               "separable_from_every_other_allele":
                   {f: {s: sum(1 for k, v in sep_by.items()
                               if k[0] == f and k[1] == s and v["not_separable"] == 0)
                        for s in DENSITIES} for f in FAMILIES},
               "reference_alleles": {f: len(refs[f]) for f in FAMILIES},
               "study_isolates": len(cohort),
               "resistant_isolates": {d: len(resistant.get(d, set())) for d in RESCUE_DRUGS},
               "rescue_rows_read": n_rescue, "finished_at": now()}
    gb.write_json(p["summary"], summary)
    return summary


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("command", choices=("freeze", "check", "run", "report"))
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    ap.add_argument("--outdir", type=Path, required=False)
    ap.add_argument("--decomposition", type=Path, required=True)
    ap.add_argument("--representation", type=Path, required=True)
    ap.add_argument("--benchmark", type=Path)
    ap.add_argument("--population", type=Path)
    ap.add_argument("--baseline", type=Path)
    ap.add_argument("--database", type=Path, required=True)
    a = ap.parse_args(argv)
    if a.command == "freeze":
        out = stage_freeze(a.config, a.decomposition, a.representation, a.database)
    else:
        if a.outdir is None:
            ap.error("--outdir is required")
        config = load_config(a.config)
        if a.command == "check":
            out = stage_check(config, a.config, a.outdir, a.decomposition, a.representation, a.database)
        elif a.command == "run":
            out = stage_run(config, a.config, a.outdir, a.representation, a.database)
        else:
            if a.benchmark is None or a.population is None or a.baseline is None:
                ap.error("--benchmark, --population and --baseline are required for report")
            out = stage_report(config, a.config, a.outdir, a.decomposition, a.representation,
                               a.database, a.benchmark, a.population, a.baseline)
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
