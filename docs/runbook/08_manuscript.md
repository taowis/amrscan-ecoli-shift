# 08 Manuscript

Descriptive checks for the manuscript, the figures, the Word files with
EndNote citations, the supplementary material and the preprint PDF.

The manuscript sources are kept outside this repository while the paper is
under review, so the commands of this stage cannot be run here. The stage is
recorded in full because the checks in 8.1 read the result tables under
`benchmark/`, and because the order of the steps is part of the record.

Code: amrscan-dev PRs #23 to #47 (here `5140bcd` to `9189f85`). Envs: `.venv`
with `environment/manuscript.txt`; pandoc 3.x; Microsoft Word and EndNote 21
on macOS for the steps marked manual.

```bash
cd "$REPO"
MS=manuscript/microbial_genomics
```

### 8.1 Descriptive checks

```bash
.venv/bin/python scripts/ecoli_research_v1/manuscript_audit.py \
  --out benchmark/cohorts/ecoli_research_v1/manuscript_audit_v1
```

Reads the committed results of stages 05 to 07 and, for the tables that need
prediction-level data, the predictions, splits and error context under
`datasets/`. No model is fitted. Output: the checks behind Tables S5, S6,
S8, S9 and S10 and `cohort_flow.json` for Fig. S1. These checks were added
while revising the manuscript, after the results had been read, and are
reported as such.

### 8.2 Figures

```bash
.venv/bin/python $MS/figures/make_figures.py prepare
.venv/bin/python $MS/figures/make_figures.py draw
```

`prepare` reads the population and endpoint tables under `datasets/` and
writes the small summaries in `$MS/figures/data/` (committed); it is needed
only when those tables change. `draw` reads committed files only and writes
Figures 1 to 4 and Fig. S1 as PDF, 600 dpi TIFF and 300 dpi PNG.

### 8.3 Word file with EndNote temporary citations

```bash
(cd $MS && python3 build.py)
```

Writes `Lai_Ecoli_AMR_domain_shift_v<VERSION>_<build date>.docx` with line
numbers, `references.ris` and `references.xml`; references are numbered in
order of first citation. `VERSION` is set in `build.py` (3 for the submitted
version).

### 8.4 Format citations in EndNote (manual)

1. Create a new, empty EndNote library and import `$MS/references.xml`
   (File > Import > File, Import Option "EndNote generated XML"), or
   `references.ris` with Import Option "Reference Manager (RIS)" and Text
   Translation "Unicode (UTF-8)".
2. Open the Word file from 8.3, choose the Microbial Genomics style (numbers
   in square brackets in order of citation) and run Update Citations and
   Bibliography.
3. Save it as the submission copy,
   `Lai_Ecoli_AMR_domain_shift_v3_20261031.docx` for version 3 (committed).

Running `build.py` again for the same version replaces the formatted copy
with an unformatted one.

### 8.5 Supplementary material

```bash
(cd $MS && ../../.venv/bin/python build_supplementary.py prepare)
(cd $MS && ../../.venv/bin/python build_supplementary.py)
```

`prepare` writes Table S1 from `datasets/` and is needed only when the
cohort tables change. The second command builds the supplementary workbook,
the Word file and the PDF; the PDF is converted by Word through AppleScript
(close the document in Word before the next build). Output:
`$MS/supplementary/Lai_Ecoli_AMR_domain_shift_v3_20261031_Supplementary_Material.pdf`
(4 pages: Supplementary Methods, Fig. S1 and the legends of Tables S1 to
S10) and `Lai_Ecoli_AMR_domain_shift_v3_20261031_Supplementary_Tables.xlsx` with
Tables S1 to S10.

### 8.6 Preprint PDF

```bash
(cd $MS && python3 make_preprint_pdf.py Lai_Ecoli_AMR_domain_shift_v3_20261031.docx)
```

Takes the EndNote-formatted copy from 8.4, removes the line numbers, places
each table and figure after the paragraph that first cites it and saves a PDF
with Word. Output: `$MS/Lai_Ecoli_AMR_domain_shift_v3_20261031_bioRxiv.pdf`
(31 pages); the intermediate Word file stays in `$MS/build/`. No preprint was
posted, so the PDFs of 8.6 and 8.7 are not kept in the repository; rerun these
steps to rebuild them from the manuscript.

### 8.7 One PDF with the supplementary material

`Lai_Ecoli_AMR_domain_shift_v3_20261031_arXiv.pdf` is the same file as the
bioRxiv PDF from 8.6 (identical SHA-256), under the name used for arXiv:

```bash
(cd $MS && cp Lai_Ecoli_AMR_domain_shift_v3_20261031_bioRxiv.pdf Lai_Ecoli_AMR_domain_shift_v3_20261031_arXiv.pdf)
```

```bash
(cd $MS && pdfunite Lai_Ecoli_AMR_domain_shift_v3_20261031_arXiv.pdf \
  supplementary/Lai_Ecoli_AMR_domain_shift_v3_20261031_Supplementary_Material.pdf \
  Lai_Ecoli_AMR_domain_shift_v3_20261031_arXiv_with_Supplementary.pdf)
pdfinfo $MS/Lai_Ecoli_AMR_domain_shift_v3_20261031_arXiv_with_Supplementary.pdf | grep Pages
```

`pdfunite` is from poppler. Check: 35 pages (31 + 4); page 32 starts the
supplementary material. Tables S1 to S10 are in
`supplementary/Lai_Ecoli_AMR_domain_shift_v3_20261031_Supplementary_Tables.xlsx`,
not in the PDF. The arXiv copy and the merged PDF are not committed.

### 8.8 Revision round 1: version 4

`VERSION` is raised to 4 in `build.py` and in `build_supplementary.py` before
the first build of the round. The results of stages 10 to 14 are written into
the main text, and their published tables become Tables S11 to S15.

```bash
(cd $MS && python3 build.py)
(cd $MS && python3 build_supplementary.py build)
```

Output: `Lai_Ecoli_AMR_domain_shift_v4_<build date>.docx`,
`supplementary/..._Supplementary_Tables.xlsx` with Tables S1 to S15 and
`supplementary/..._Supplementary_Material.docx` with the Supplementary
Methods, Fig. S1 and the legends of Tables S1 to S15. The citation order is
unchanged, because the sentences added in this round cite references that were
already cited earlier in the text.

Check the workbook before the Word files, so that a missing column stops the
build rather than a sheet:

```bash
(cd $MS && python3 -c "
import build_supplementary as b
for s in b.sheets():
    for title, rows, cols in s['blocks']:
        missing = [c for c, _, _ in cols if rows and c not in rows[0]]
        print(s['id'], title or '-', len(rows), 'rows', 'MISSING: ' + str(missing) if missing else 'ok')
")
```

The supplementary PDF is converted by Word through AppleScript. The script
activates Word, opens the file, waits two seconds and then addresses the
document by name: with the start gallery on screen Word has no active document,
and right after `open` the active document can still be the previous one, which
writes a one-page PDF of whatever window Word was showing. Check the page count
before the PDF is used:

```bash
pdfinfo $MS/supplementary/Lai_Ecoli_AMR_domain_shift_v4_<build date>_Supplementary_Material.pdf | grep Pages
```
