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

## Models of other yeast species

Models of other yeast species were reconstructed with yeast-GEM as one of the template models. Each repository holds the model of one species.

| Species | Template models | Repository | Citation |
| --- | --- | --- | --- |
| *Yarrowia lipolytica* W29 | yeast-GEM | [SysBioChalmers/Yarrowia_lipolytica_W29-GEM](https://github.com/SysBioChalmers/Yarrowia_lipolytica_W29-GEM) | [Kerkhoven et al. 2016](https://doi.org/10.1038/npjsba.2016.5) |
| *Rhodotorula toruloides* | yeast-GEM and the *Y. lipolytica* model | [SysBioChalmers/rhto-GEM](https://github.com/SysBioChalmers/rhto-GEM) | [Tiukova et al. 2019](https://doi.org/10.1002/bit.27162) |
| *Kluyveromyces marxianus* | iOD907 and yeast-GEM | [SysBioChalmers/Kluyveromyces_marxianus-GEM](https://github.com/SysBioChalmers/Kluyveromyces_marxianus-GEM) | [Marcišauskas et al. 2019](https://doi.org/10.1186/s12859-019-3134-5) |

## Software

| Software | Use with yeast-GEM |
| --- | --- |
| [RAVEN Toolbox](https://github.com/CompMetEng/RAVEN) | Reads and writes the model in MATLAB, see [MATLAB installation](installation/matlab.md) |
| [raven-toolbox](https://github.com/CompMetEng/raven-toolbox) | The Python counterpart of RAVEN, which the `yeastgem` package builds on, see [Python installation](installation/python.md) |
| [geckopy](https://github.com/CompMetEng/geckopy) | Adds enzyme constraints to a model, as used for ecYeastGEM |
| [MEMOTE](https://memote.io) | Tests the quality of the model, see [Validation](model/validation.md) |
