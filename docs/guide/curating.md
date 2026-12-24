# Curating the model

<!-- docs-site: concept-page -->

A change to the model is made by editing a loaded model in MATLAB or Python, saving it, and opening a pull request against `develop`. The [contribution guidelines](https://github.com/SysBioChalmers/yeast-GEM/blob/develop/.github/CONTRIBUTING.md) are the complete reference; this page gives the sequence.

## Sequence

1. Open an issue that describes the change, or comment on an existing one.
2. Fork the repository, and create a branch from `develop` with a name such as `fix/descriptive-name`.
3. Load the model, edit it and save it:

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = loadYeastYaml();
% edit the model
saveYeastYaml(model);
```
:::
:::{tab-item} 🐍 Python
:sync: python

<!-- run-examples: skip -->
```python
from yeastgem import load_yeast_yaml, save_yeast_yaml

model = load_yeast_yaml()
# edit the model
save_yeast_yaml(model)
```
:::
::::

4. Add a row to `reactions.tsv`, `metabolites.tsv` or `genes.tsv` for each new entity, and an entry in `data/deprecatedIdentifiers` for each removed reaction or metabolite.
5. If the change is computed, from a data file or as one rule applied to many entities, save the code as a curation script in `code/modelCuration`, named after the issue. Call the functions of RAVEN and `yeastgem` for the biomass, maintenance and SBO terms, not the functions in `code/deprecated`, see [Functions](functions.md).
6. Add a line that describes the change under the heading `Unreleased` of `history.md`.
7. Open a pull request against `develop`, and describe what changed and the evidence for it.

`saveYeastYaml` and `save_yeast_yaml` apply the canonical medium, add SBO terms, check aerobic and anaerobic growth, and write `model/yeast-GEM.yml`. The save blocks above change files of the repository, so they are not run by the examples workflow.

## The record of a change

The pull request is the record of a change: its description lists the changes and their evidence, and its diff shows them in `model/yeast-GEM.yml` and the annotation tables. A curation script, written in MATLAB or Python, lets reviewers repeat a computed change: run on the model of the target branch, it gives the model of the pull request.

## Checks on a pull request

The workflow `model-qc.yml` compares the branch with `develop` and reports in a comment, as described in [Validation](../model/index.md#validation). A pull request fails when the model cannot grow, when the tables and the YAML file disagree about the identifiers or names, when a retired identifier is reused, or when the YAML file is malformed. The workflow commits its results to the branch of the pull request. For a pull request from a fork it posts no comment and commits nothing; the results are in the workflow run.

## Conventions

- Names of reactions and metabolites avoid unconventional characters such as Greek letters.
- New genes use the systematic names of the *Saccharomyces* Genome Database as identifiers.
- Generic scripts go in the matching folder of `code`, and data as TSV files in `data`. Binary files are not committed.
- Commit messages and pull request titles have the form `type: description`, for example `fix: restore the directions of 89 proton symport reactions`.
