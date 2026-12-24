# Ecosystem

<!-- docs-site: concept-page -->

Other models and software build on yeast-GEM or read its files.

## ecYeastGEM

ecYeastGEM is the enzyme-constrained version of yeast-GEM. It constrains reactions by the usage of their enzymes, and limits the total enzyme mass with a protein pool. The kcat values are tuned against measured growth rates and exchange fluxes.

The model is built with [geckopy](https://github.com/CompMetEng/geckopy) and distributed from the [ecModels repository](https://github.com/CompMetEng/ecModels) of CompMetEng. The [ecYeastGEM folder](https://github.com/CompMetEng/ecModels/tree/main/ecYeastGEM) holds the model file, the build script, the parameter file, the inputs and the reports of the build.

Each version of ecYeastGEM is derived from one release of yeast-GEM and describes only that release. Reaction and gene identifiers of later yeast-GEM versions can differ, so use the ecYeastGEM that was built from the release of yeast-GEM in use. The README of the folder states the base release and the size of the model.

| | yeast-GEM | ecYeastGEM |
| --- | --- | --- |
| Source | This repository | [CompMetEng/ecModels](https://github.com/CompMetEng/ecModels) |
| Built with | RAVEN and raven-toolbox | geckopy |
| Format of the model | YAML, with exports in SBML, text, Excel and MAT | YAML |
| Constraints | Stoichiometry and bounds | Stoichiometry, bounds, enzyme usage and a protein pool |

## pcSecYeast

pcSecYeast extends yeast-GEM with protein translation, post-translational modification and secretion, as a proteome-constrained model of the secretory pathway ([Li et al. 2022](https://www.nature.com/articles/s41467-022-30689-7)). It was built from Yeast 8.3.5 and is not updated with new releases of yeast-GEM, so its reactions and genes follow that version. The repository is [SysBioChalmers/pcSecYeast](https://github.com/SysBioChalmers/pcSecYeast).

## Software

| Software | Use with yeast-GEM |
| --- | --- |
| [raven-toolbox](https://github.com/CompMetEng/raven-toolbox) | Reads and writes the model in Python, and is the base of the `yeastgem` package, see [Set up](guide/getting-started.md#set-up-the-functions) |
| [RAVEN Toolbox](https://github.com/CompMetEng/RAVEN) | The MATLAB counterpart of raven-toolbox, which reads and writes the model in MATLAB, see [Set up](guide/getting-started.md#set-up-the-functions) |
| [geckopy](https://github.com/CompMetEng/geckopy) | Adds enzyme constraints to a model in Python, as used for ecYeastGEM |
| [GECKO](https://github.com/CompMetEng/GECKO) | The MATLAB alternative to geckopy for adding enzyme constraints to a model |
| [Metabolic Atlas](https://metabolicatlas.org/explore/Yeast-GEM) | Shows the reactions, metabolites, genes and maps of yeast-GEM in the browser. Its version can be older than the latest release |
