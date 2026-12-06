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

4. Record the change in the consolidated curation script `code/modelCuration/v<version>.m`, which is created from `TEMPLATEcuration.m` after a release.
5. Add a row to `reactions.tsv`, `metabolites.tsv` or `genes.tsv` for each new entity, and an entry in `data/deprecatedIdentifiers` for each removed reaction or metabolite.
6. Describe the change in `history.md`.
7. Open a pull request against `develop`.

`saveYeastYaml` and `save_yeast_yaml` apply the canonical medium, add SBO terms, check aerobic and anaerobic growth, and write `model/yeast-GEM.yml`. The save blocks above change files of the repository, so they are not run by the examples workflow.

## Checks on a pull request

The workflow `model-qc.yml` compares the branch with `develop` and reports in a comment, as described in [Validation](../model/validation.md). A pull request fails when the model cannot grow, when the tables and the YAML file disagree about the identifiers or names, or when a retired identifier is reused.

## Conventions

- Names of reactions and metabolites avoid unconventional characters such as Greek letters.
- New genes use the systematic names of the *Saccharomyces* Genome Database as identifiers.
- Generic scripts go in the matching folder of `code`, and data as TSV files in `data`. Binary files are not committed.
- Commit messages follow the form `action-object: description`, for example `fix-rxn.prop: complex V stoichiometry`.
