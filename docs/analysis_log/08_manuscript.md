# 08 Manuscript

## 8.1 Descriptive checks

The checks behind Tables S5, S6, S8, S9 and S10 and the cohort flow of Fig.
S1 were added while revising the manuscript, after the results had been
read. They fit no model, change no frozen table and are reported as
post hoc.

## 8.2 to 8.5 Figures, Word files and supplementary material

Figures 1 to 4 and Fig. S1 are drawn from committed tables only; Figure 1
uses a cohort summary of the 8,202 isolates with a binary phenotype. The
references were verified against PubMed, Crossref or the publisher page and
numbered in order of first citation, with EndNote temporary citations
matching the RIS and XML libraries. The submission copy of version 3 was
formatted in EndNote 21 with the Microbial Genomics style; the two group
authors are entered with a trailing comma so EndNote keeps them whole.
`build.py` has `VERSION = 3`; the manuscript README said it still had 2 and
was corrected. The supplementary PDF holds the Supplementary
Methods, Fig. S1 and the legends of Tables S1 to S10; the tables are in the
Excel workbook, as the journal allows.

## 8.6 and 8.7 Preprint PDF

The preprint PDF (31 pages) has no line numbers and places tables and
figures after the paragraph that first cites them. The copy named for arXiv
is the same file. Merged with the supplementary PDF it gives one 35-page PDF,
with the supplementary material from page 32; Tables S1 to S10 still have to
go with it separately as the workbook.

In the end no preprint was posted, for this study or under the arXiv name, so
these PDFs were taken out of the repository. The manuscript, the supplementary
material and the figures they are built from are all still here, and the two
steps rebuild them.

## 8.8 Revision round 1

The results of stages 10 to 14 were written into the main text. Five Methods
subsections describe the size-matched controls, the correlation structure by
holdout design, the coefficient audit, the refits without the cohort-wide
feature steps and the two label-sensitivity arms; four Results subsections
report them; the Discussion was changed where the submitted version named two
of them as missing. Two limitations were resolved rather than restated: the
size-matched random control and the refits without the relabelled project.

Three numbers were corrected while checking the draft against the published
tables. The range of the determinant-tracking share for the acquired-gene
drugs is over the random folds, where it runs from 0.07 for ertapenem to 0.90
for chloramphenicol; over the country holdouts streptomycin reaches 0.93, so
the sentence now says which set of fits the range covers. Ertapenem carries
the third largest lineage-holdout gap, not the fourth. Under the original
labels 53 of the 84 shared pairs move up, 27 do not move and four move down,
so "almost every shift was upwards" was replaced by the counts; 22 of the 23
shifts above 0.05 are upwards.

The project's share of each drug's resistant endpoints was recomputed on the
common cohort rather than on all eligible endpoints, which is the difference
between 25% and 31% for piperacillin-tazobactam. The common-cohort figures are
the ones in the text.

`VERSION` is 4 in both build scripts. Tables S11 to S15 were added to the
workbook and their legends to the supplementary Word file, and the phrase
"added during manuscript revision" was taken out of the legends of Tables S5,
S6, S8 and S9, where it had survived the earlier pass over the main text.

The supplementary PDF did not convert at first. The step wrote a one-page file
of 7.8 kB against the four pages of the previous version, and a second attempt
wrote nothing at all. The cause was in how the document was addressed, not in
Word being unavailable: the script took the active document, and Word had none
while its start gallery was on screen, so with no document open the save went
to whatever window Word was showing, and with the gallery up the script failed
outright. Addressing the document by name after `activate` and a two-second
delay fixes it. The step now also closes the document and deletes the lock file
Word leaves beside the Word file, which had blocked the document-property
check.

The supplementary material of version 4 is five pages, one more than version 3,
which is the five new table legends. All fifteen legends are in it, the
Supplementary Methods and Fig. S1 are intact, and both Word files pass the
document-property check.
