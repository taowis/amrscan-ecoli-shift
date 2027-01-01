# 03 AMRFinderPlus database, control and determinant mappings

The pinned AMRFinderPlus database, the caller controls, and the
determinant-to-antimicrobial mappings v1 (primary) and v2 (exploratory).
Decisions: [0002](../decisions/0002-ecoli-determinant-mapping-v1.md),
[0003](../decisions/0003-ecoli-determinant-mapping-v2.md). Caller validation:
`vendor/amrscan/docs/amrfinder-validation.md`.

Env: `$REPO/.conda/amrfinder` (AMRFinderPlus 4.2.7, from
`environment/locks/amrfinderplus-4.2.7-osx-arm64.explicit.txt`); `.venv`.

### 3.1 Download the AMRFinderPlus database 2026-08-07.1

Reconstructed from `datasets/amrfinderplus-db/PROVENANCE.txt` and the AMRScan
script header.

```bash
cd "$REPO"
export PATH="$REPO/.conda/amrfinder/bin:$PATH"
vendor/amrscan/scripts/fetch_amrfinder_db.sh 2026-08-07.1 datasets/amrfinderplus-db
(cd datasets/amrfinderplus-db/2026-08-07.1 && shasum -a 256 -c ../2026-08-07.1.SHA256SUMS | grep -vc ': OK$')
amrfinder --database datasets/amrfinderplus-db/2026-08-07.1 --database_version
```

Source: https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/4.2/2026-08-07.1/.
Check: all 162 files pass (the `grep -vc` prints 0); the hash list itself has
SHA-256 `a310c4dab376a0bd83f956dcb92efeb3ee013c54718afc94dcbb66eef2dbe361`;
the database fingerprint recorded by every call is
`sha256:748425a026512fda44008b9d106a4546518cc57dac59eb6432232eb3ac2c978b`.

### 3.2 Software control (NCBI installation test)

Reconstructed from `vendor/amrscan/docs/amrfinder-validation.md`.

```bash
control_dir=datasets/amrfinderplus-control-4.2.7-db2026-08-07.1
mkdir -p "$control_dir"
for name in test_dna.fa test_prot.fa test_prot.gff test_both.expected; do
  curl -fLsS "https://raw.githubusercontent.com/ncbi/amr/amrfinder_v4.2.7/$name" -o "$control_dir/$name"
done
(cd "$control_dir" && shasum -a 256 test_dna.fa test_prot.fa test_prot.gff test_both.expected > SHA256SUMS)
amrfinder --database datasets/amrfinderplus-db/2026-08-07.1 --plus -n "$control_dir/test_dna.fa" \
  -p "$control_dir/test_prot.fa" -g "$control_dir/test_prot.gff" \
  -O Escherichia --print_node -o "$control_dir/test_both.actual"
diff -u "$control_dir/test_both.expected" "$control_dir/test_both.actual"
```

Expected result: 25 of 26 rows match. The one difference is the closest
reference for `blaEC` (expected `WP_063610930.1`, observed
`WP_498365732.1`), with the same symbol and class. This is a known partial
match, not a failure.

### 3.3 Isolate control PDT000041778.1

The AMRScan validation run (amrscan-dev PR #4) called isolate
`PDT000041778.1`; its raw report is kept in
`datasets/ecoli_validation/calls/PDT000041778.1.amrfinder.tsv`. Stage 04 calls
the same isolate again; check after 4.4:

```bash
cmp datasets/ecoli_validation/calls/PDT000041778.1.amrfinder.tsv \
    datasets/ecoli_research_v1/amrfinder_calls_4.2.7_db2026-08-07.1/PDT000041778.1/amrfinder.tsv
```

Prints nothing: the two reports are identical byte for byte.

### 3.4 Mapping v1

Code: amrscan-dev PR #7 (here `46418df` for the v1 freeze). Sources:
ResFinder and PointFinder databases at tag `resfinder-4.7.2`.

```bash
git clone https://bitbucket.org/genomicepidemiology/resfinder_db.git datasets/mapping_sources/resfinder_db-4.7.2
git -C datasets/mapping_sources/resfinder_db-4.7.2 checkout 852f367c4900530e797a48f3eedf010e6455ae16
git clone https://bitbucket.org/genomicepidemiology/pointfinder_db.git datasets/mapping_sources/pointfinder_db-4.7.2
git -C datasets/mapping_sources/pointfinder_db-4.7.2 checkout 694919f59a38980204009e7ade76bf319cb7df0b

.venv/bin/python scripts/ecoli_research_v1/build_amrfinder_drug_mapping.py \
  --amrfinder-db datasets/amrfinderplus-db/2026-08-07.1 \
  --resfinder-db datasets/mapping_sources/resfinder_db-4.7.2 \
  --pointfinder-db datasets/mapping_sources/pointfinder_db-4.7.2 \
  --evaluation-plan datasets/ecoli_research_v1/population_20261015/evaluation_plan.tsv \
  --outdir benchmark/mappings --fixed-on 2026-10-18 --revision 1
git status --short benchmark/mappings
```

`--fixed-on` is the date the mapping version was frozen; it is written into
the mapping and must be given as above to reproduce it. The script reads no
caller output and no phenotype.
Output: `benchmark/mappings/ecoli_amrfinder_drug_mapping_v1.{tsv,json}`,
46,701 rules, rules SHA-256
`67f0eb67585fabafad5c00fd53dd6b4839767e4af94d67732c8299034ac6795a`;
catalogue coverage 2,372 exact, 3,363 family, 2,149 none (printed by the
script).
Check: `git status` prints nothing; the rerun gives the committed files byte
for byte.

### 3.5 Mapping v2 (exploratory)

Code: here `b11d6cf`.

```bash
.venv/bin/python scripts/ecoli_research_v1/build_amrfinder_drug_mapping.py \
  --amrfinder-db datasets/amrfinderplus-db/2026-08-07.1 \
  --resfinder-db datasets/mapping_sources/resfinder_db-4.7.2 \
  --pointfinder-db datasets/mapping_sources/pointfinder_db-4.7.2 \
  --evaluation-plan datasets/ecoli_research_v1/population_20261015/evaluation_plan.tsv \
  --outdir benchmark/mappings --fixed-on 2026-10-18 --revision 2
git status --short benchmark/mappings
```

Output: `benchmark/mappings/ecoli_amrfinder_drug_mapping_v2.{tsv,json}`.
Check: as for v1, no change to the committed files.
