#!/usr/bin/env python3
"""Compare a rebuilt stage directory with the committed copy of that stage.

Every file listed in the committed SHA256SUMS (or, without one, every file in
the committed directory) is looked up under the rebuilt directory and compared
by content: gzip files after decompression, JSON files after dropping
timestamp, code-commit and builder-hash fields, everything else byte for byte. A file listed in SHA256SUMS
but not committed (the large tables of the baseline builds) is checked against
its listed SHA-256 instead. The rebuilt directory may keep a file under a
different subdirectory (representation_sensitivity_v1 writes R1/ where the
committed copy has R1_benchmark/, and top-level tables under tables/); a file
is then matched by name when exactly one rebuilt file has that name. Run
records, job logs (the committed copies have the project code replaced) and
files that were never rebuilt are reported as "not rebuilt" and
do not count as a failure.

    python3 scripts/runbook/compare_outputs.py \
        benchmark/cohorts/ecoli_research_v1/generalisation_v1 \
        datasets/ecoli_research_v1/generalisation_v1

Exit code 0 if no compared file differs, 1 otherwise.
"""
import argparse
import gzip
import hashlib
import json
import sys
from pathlib import Path

# Fields that change on every run (times) or identify the code that wrote the
# file: the commit hash differs between amrscan-dev and this repository, and
# the builder hash changed when the import path of the AMRScan modules was
# added after the move.
TIME_KEYS = {"generated_at", "created_at", "started", "finished", "started_at",
             "finished_at", "started_utc", "finished_utc", "timestamp", "built_at",
             "code_commit", "code_head", "builder_sha256"}
RECORD_ONLY = {"run_record.json", "build_run.json", "call_run.json", "SHA256SUMS"}


def strip_times(value):
    if isinstance(value, dict):
        return {k: strip_times(v) for k, v in value.items() if k not in TIME_KEYS}
    if isinstance(value, list):
        return [strip_times(v) for v in value]
    return value


def content(path: Path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
        name = path.stem
    else:
        name = path.name
    if name.endswith(".json"):
        return strip_times(json.loads(data))
    return data


def listed(committed: Path):
    sums = committed / "SHA256SUMS"
    if sums.is_file():
        for line in sums.read_text().splitlines():
            if line.strip():
                digest, rel = line.split(maxsplit=1)
                yield rel.lstrip("*").removeprefix("./"), digest
    else:
        for p in sorted(committed.rglob("*")):
            if p.is_file():
                yield str(p.relative_to(committed)), None


def find(rebuilt: Path, rel: str):
    for name in (rel, rel.removesuffix(".gz")):
        if (rebuilt / name).is_file():
            return rebuilt / name
    for name in (Path(rel).name, Path(rel).name.removesuffix(".gz")):
        hits = [p for p in rebuilt.rglob(name) if p.is_file()]
        if len(hits) == 1:
            return hits[0]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("committed", type=Path)
    ap.add_argument("rebuilt", type=Path)
    args = ap.parse_args()
    counts = {"same": 0, "DIFFERENT": 0, "not rebuilt": 0}
    for rel, digest in listed(args.committed):
        a = args.committed / rel
        record = Path(rel).name in RECORD_ONLY or rel.startswith("logs/")
        b = None if record else find(args.rebuilt, rel)
        if b is None:
            status = "not rebuilt"
        elif a.is_file():
            status = "same" if content(a) == content(b) else "DIFFERENT"
        else:
            status = "same" if hashlib.sha256(b.read_bytes()).hexdigest() == digest else "DIFFERENT"
        counts[status] += 1
        if status != "same":
            print(f"{status}\t{rel}")
    print(f"{args.committed}: " + ", ".join(f"{v} {k}" for k, v in counts.items()))
    return 1 if counts["DIFFERENT"] else 0


if __name__ == "__main__":
    sys.exit(main())
