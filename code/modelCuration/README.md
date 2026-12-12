## Model curation

Curation scripts, and functions that help to curate the model.

A curation script records a change to the model that is computed rather than typed: derived from a data file or a database, or one rule applied to many reactions, metabolites or genes. It is named after the issue that it resolves, or the pull request if there is no issue, such as `issue434_proton_symport_bounds.m`, and is written in MATLAB or Python from [TEMPLATEcuration.m](TEMPLATEcuration.m) or [TEMPLATEcuration.py](TEMPLATEcuration.py). Run on `model/yeast-GEM.yml` of the branch that its pull request targets, it gives `model/yeast-GEM.yml` of the pull request. Data that only one script reads are in a folder of the same name in [data/modelCuration](../../data/modelCuration). See "Record the change" in [CONTRIBUTING.md](../../.github/CONTRIBUTING.md) for when a script is needed.

Until release 9.1.1, the curations between two releases were collected in one script per release, such as `v9_1_1.m`, which converts release 9.1.0 into release 9.1.1. These scripts start from an earlier release with `getEarlierModelVersion` and are kept as a record; they are not maintained to run on the current model. Earlier releases themselves are best downloaded from [GitHub](https://github.com/SysBioChalmers/yeast-GEM/releases).

The functions in this folder are written to be reused in later curations. To add or update metabolites, reactions and genes from tables, use RAVEN's `curateModelFromTables` with `'metPrefix','s_','rxnPrefix','r_'`.
