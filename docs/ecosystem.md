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

## Other models built on yeast-GEM

ecYeastGEM is rebuilt for each release of yeast-GEM. The models below were built from one version of yeast-GEM and are not updated with new releases, so their reactions and genes follow the version they started from.

| Model | Extends yeast-GEM with | Built from | Repository |
| --- | --- | --- | --- |
| pcSecYeast | Protein translation, post-translational modification and secretion, as a proteome-constrained model of the secretory pathway ([Li et al. 2022](https://www.nature.com/articles/s41467-022-30689-7)) | Yeast 8.3.5 | [SysBioChalmers/pcSecYeast](https://github.com/SysBioChalmers/pcSecYeast) |
| mitoYeast-GEM | An expansion of the mitochondrial compartments | yeast-GEM | [SysBioChalmers/mitoYeast-GEM](https://github.com/SysBioChalmers/mitoYeast-GEM) |
| Yeast-Species-GEMs | A pan-model for sequenced yeast species, and species-specific models built from it | Yeast 8.3 | [SysBioChalmers/Yeast-Species-GEMs](https://github.com/SysBioChalmers/Yeast-Species-GEMs) |

## Software

| Software | Use with yeast-GEM |
| --- | --- |
| [RAVEN Toolbox](https://github.com/CompMetEng/RAVEN) | Reads and writes the model in MATLAB, see [MATLAB installation](installation/matlab.md) |
| [raven-toolbox](https://github.com/CompMetEng/raven-toolbox) | The Python counterpart of RAVEN, which the `yeastgem` package builds on, see [Python installation](installation/python.md) |
| [geckopy](https://github.com/CompMetEng/geckopy) | Adds enzyme constraints to a model, as used for ecYeastGEM |
| [MEMOTE](https://memote.io) | Tests the quality of the model, see [Validation](model/validation.md) |
