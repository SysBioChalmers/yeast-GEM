# Annotation checks

Two scripts check the cross-references in `model/reactions.tsv` and `model/metabolites.tsv` against [MetaNetX](https://www.metanetx.org). Both download the MetaNetX reference tables once, to `$MNX_CACHE` (default `data/databases/.metanetx`, about 200 MB), and reuse them. Run them from the root of the repository; they need cobrapy and [RDKit](https://www.rdkit.org) (`pip install cobra rdkit`).

## verify_annotations.py

Compares each identifier with the identifiers that MetaNetX matches to the structure: metabolites by their `smiles`, reactions by the structures of their participants. Each identifier is `confirmed`, `wrong` (it refers to a different compound or reaction), `missing` (a matching identifier is not yet in the table) or `drift` (a MetaNetX identifier is deprecated and a current one exists).

```
python code/python/annotation/verify_annotations.py --all
python code/python/annotation/verify_annotations.py --mets s_0001,s_0002
python code/python/annotation/verify_annotations.py --rxns r_0001 --fix
```

- Limit the check to the metabolites and reactions that you changed with `--mets` and `--rxns`.
- `--fix` adds `missing` identifiers and replaces `drift` identifiers in the tables. It never changes a `wrong` identifier. It rewrites the whole file with `\n` line endings, so `git diff` may show every row as changed: compare the content, for example with `git diff --ignore-cr-at-eol`, before you commit.
- A `wrong` finding needs a decision. A ring and an open-chain form of a sugar, or an ion and its neutral atom, differ in structure without being a curation mistake. The report gives the MetaNetX name, formula and charge of each finding to compare.
- `wrong` findings are split into isolated ones, with a correction of their own, and recurring ones, where three or more entities share the same suggested correction. Recurring findings often come from a polymer or a generic compound drawn as a simple molecule; check the pattern once.
- Each run writes `annotation_report.md`, with every finding, and `annotation_metrics.tsv`, a summary, to `--out` (default `data/testResults`).

`model-qc.yml` runs it with `--all` on every pull request and reports the result in its comment, compared with the summary committed on the target branch. It never fails a pull request. [data/testResults/README.md](../../../data/testResults/README.md#annotation-verification-metanetx) describes the report.

## verify_annotation_consistency.py

Checks whether the columns of one entity, such as `chebi` and `kegg.compound`, refer to the same compound in MetaNetX, independent of the structure. Where the structure match or a majority of the other columns settles a conflict, it suggests a correction; otherwise it gives the MetaNetX name and formula behind each column to compare.

```
python code/python/annotation/verify_annotation_consistency.py --all
python code/python/annotation/verify_annotation_consistency.py --mets s_0001
```

Most of what it finds predates any one pull request, so it is not run in CI. Run it after curating a batch of annotations, or before a release, and work through the report in `--out` (default `data/annotation`) by hand. It has no `--fix`: a correction can touch several columns at once.
