# Stanford yeast deletion-project reference gene lists

Two newline-separated SGD ORF lists, extracted from
`code/modelTests/essentialGenes.m`'s hardcoded `inviableORFs` /
`verifiedORFs` local functions so that both the MATLAB and Python
implementations of the essential-gene benchmark can read from a single
source.

## Files

- **`inviable_orfs.txt`** — 1191 entries (1122 unique). Essential ORFs
  from the Stanford yeast deletion project (14 aug 2011 snapshot).
  Original source:
  http://www-sequence.stanford.edu/group/yeast_deletion_project/downloads.html
- **`verified_orfs.txt`** — 5061 unique ORFs. The verified set from SGD
  (27 August 2013).
  Original source:
  http://www.yeastgenome.org/cgi-bin/search/featureSearch?featuretype=ORF&qualifier=Verified

Duplicates in `inviable_orfs.txt` come from the original list and are
preserved verbatim; both languages deduplicate at use time so the
benchmark counts match.

## Why curated, not regenerated each run

The Stanford collection was screened in complex media supplemented
with the auxotrophic markers required by the deletion strains; the
list is an imperfect-but-stable reference used here for comparative
benchmarking of model versions. Keep the file frozen unless deliberately
updating against a newer Stanford snapshot.

## Anaerobic deletion phenotypes

`anaerobic_deletion_phenotypes.tsv` holds the growth phenotype of deletion
strains in anaerobic cultures, one row per strain (a single deleted gene or a combination of genes).

| Column | Content |
|---|---|
| `strain` | Short name of the deleted genes, for example `gpd1 gpd2` |
| `genes` | Systematic names of the deleted genes, separated by spaces |
| `phenotype` | `normal`, `impaired` (grows, at a lower rate than the wild type) or `none` (no growth) |
| `studies` | Short references of the studies, separated by `;` |
| `dois` | DOIs of the studies, in the same order, separated by `;` |
| `observations` | What each study reported: the study, the phenotype in square brackets and the statement of the study, separated by `;` |

The `phenotype` of a strain is the best one reported by any study (normal over
impaired over none), so one study in which a strain grows normally outweighs
a study in which it does not. A test checks that `phenotype` equals the best of
the phenotypes in `observations`. Statements that describe the rescue of growth
(by oxygen, an electron acceptor or a medium component) are not listed.
Attenuated promoter alleles are not deletions and are not listed.

The test `yeastgem.model_tests.anaerobic_deletions` compares the file with the
growth predicted by the model with the anaerobic condition applied and glucose
uptake fixed at 20 mmol/gDW/h. The ratio of the growth rate of the deletion
strain to that of the wild type is below 0.05 for none, below 0.9 for impaired
and 0.9 or above for normal. A strain counts as positive when it has a growth
defect (impaired or none). The analysis of the anaerobic study
(`analysis/anaerobic/r2_major1_deletions/deletion_comparison.py`) reads the
same file.

For a new study, add its observation to the row of the strain (or add a row),
and update `studies`, `dois` and `phenotype`. The `observations` column keeps
the wording of the source, so the classification can be checked.

