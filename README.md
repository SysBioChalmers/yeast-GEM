# yeast-GEM: The consensus genome-scale metabolic model of _Saccharomyces cerevisiae_

[![Current release](https://img.shields.io/github/release/SysBioChalmers/yeast-GEM/all.svg)](https://github.com/SysBioChalmers/yeast-GEM/releases/)
[![GitHub Discussions](https://img.shields.io/github/discussions/sysbiochalmers/yeast-gem)](https://github.com/SysBioChalmers/yeast-GEM/discussions)
[![Memote report](https://github.com/SysBioChalmers/yeast-GEM/actions/workflows/memote-release.yml/badge.svg)](https://sysbiochalmers.github.io/yeast-GEM/release_report.html)
[![DOI](https://zenodo.org/badge/52777598.svg)](https://zenodo.org/badge/latestdoi/52777598)
[![Documentation](https://readthedocs.org/projects/yeast-gem/badge/?version=latest)](https://yeast-gem.readthedocs.io/)

# Description

This repository contains the current consensus genome-scale metabolic model of _Saccharomyces cerevisiae_. It is the continuation of the legacy project [yeastnet](https://sourceforge.net/projects/yeast/). The [documentation](https://yeast-gem.readthedocs.io/) describes the model, its files and environments, and how to load, simulate and curate it in MATLAB and Python.

# Citation

* If you use yeast-GEM please cite the yeast9 paper:
  > Zhang, C. et al. _Yeast9: a consensus genome-scale metabolic model for S. cerevisiae curated by the community._ Molecular Systems Biology (2024) doi:[10.1038/s44320-024-00060-7](https://doi.org/10.1038/s44320-024-00060-7)
* For pre-yeast9 versions:
  > Lu, H. et al. _A consensus S. cerevisiae metabolic model Yeast8 and its ecosystem for comprehensively probing cellular metabolism._ Nature Communications 10, 3586 (2019). doi:[10.1038/s41467-019-11581-3](https://doi.org/10.1038/s41467-019-11581-3)
* Additionally, every yeast-GEM release is archived in [Zenodo](https://zenodo.org/badge/latestdoi/52777598). To ensure reproducibility, always cite both the original publication and the specific version you used, for instance:
  > _The yeast consensus genome-scale model [Zhang et al. 2024], version 9.1.1, was used._

  Find the citation details for your specific version [here](https://zenodo.org/search?page=1&size=20&q=conceptrecid:%221494182%22&sort=-publication_date&all_versions=True).

# Keywords

**Utilisation:** experimental data reconstruction; multi-omics integrative analysis; _in silico_ strain design; model template  
**Field:** metabolic-network reconstruction  
**Type of model:** reconstruction; curated  
**Model source:** [YeastMetabolicNetwork](http://doi.org/10.1038/nbt1492)  
**Omic source:** genomics; metabolomics  
**Taxonomic name:** _Saccharomyces cerevisiae_  
**Taxonomy ID:** [taxonomy:559292](https://identifiers.org/taxonomy:559292)  
**Genome ID:** [insdc.gca:GCA_000146045.2](https://identifiers.org/insdc.gca:GCA_000146045.2)  
**Metabolic system:** general metabolism  
**Strain:** S288C  
**Condition:** aerobic, glucose-limited, defined media  

# Model overview

| Taxonomy | Latest update | Version | Reactions | Metabolites | Genes |
|:-------|:--------------|:------|:------|:----------|:-----|
| _Saccharomyces cerevisiae_ | 23-Dec-2026 | 9.1.2 | 4105 | 2749 | 1146 |

Validated against experimental data on every pull request; see
[data/testResults/README.md](data/testResults/README.md) for the full
methodology and additional metrics, including anaerobic flux and
fermentation-product predictions.

### Gene essentiality prediction

Predicted gene essentiality vs. the Stanford yeast deletion collection
(1107 genes):

- Accuracy: 0.902
- True non-essential genes: 936
- True essential genes: 65
- False non-essential genes: 94
- False essential genes: 15

### Growth prediction

Predicted vs. measured growth rate across chemostat conditions from
[Österlund _et al._ (2013)](https://doi.org/10.1186/1752-0509-7-36):

- Correlation coefficient R<sup>2</sup>: 0.901

![Growth curve](data/testResults/growth.png)

# Enzyme-constrained model

An enzyme-constrained version of yeast-GEM, **ecYeastGEM**, is available from the [ecModels](https://github.com/CompMetEng/ecModels/tree/main/ecYeastGEM) repository. It is built with [geckopy](https://github.com/CompMetEng/geckopy), and each ecYeastGEM version is built from the yeast-GEM release with the same version number.

# Installation & usage

The [documentation](https://yeast-gem.readthedocs.io/) describes how to load, simulate and curate the model.

## Obtain model

You can obtain the model by any of the following methods:
1. If you have a Git client installed on your computer, you can clone the [`main`](https://github.com/SysBioChalmers/yeast-GEM) branch of the yeast-GEM repository.
2. You can directly download [the latest release](https://github.com/SysBioChalmers/yeast-GEM/releases) as a ZIP file.
3. If you want to contribute to the development of yeast-GEM (see [Contributing](#contributing)), it is best to [fork](https://github.com/SysBioChalmers/yeast-GEM/fork) the yeast-GEM repository to your own Github account.

## Required software

To use the model in your own simulations, **any software** that accepts SBML L3V1 FBCv3 formatted model files is sufficient, for example the [COBRA Toolbox](https://github.com/opencobra/cobratoolbox), [cobrapy](https://github.com/opencobra/cobrapy) or [RAVEN](https://raven-docs.readthedocs.io/en/latest/installation/raven.html). Nothing from this repository needs to be installed for that.

The functions of this repository load and save `model/yeast-GEM.yml`, apply environments and support curation. They need:

* MATLAB: [RAVEN](https://raven-docs.readthedocs.io/en/latest/installation/raven.html) version 3.0.0 or later. Run `setupYeastGEM` in the root folder of the repository to add the yeast-GEM functions to the MATLAB path (`setupYeastGEM(true)` keeps the path for later sessions).
* Python: the `yeastgem` package in `code/python/`, which is built on cobrapy and [raven-toolbox](https://raven-docs.readthedocs.io/en/latest/installation/python.html). See [code/python/README.md](code/python/README.md) for the API map.
  ```bash
  pip install -e code/python/
  touch .env # create a .env file for locating the root
  ```

The standalone functions in [code/](https://github.com/SysBioChalmers/yeast-GEM/tree/main/code) (`code/io.py` and its neighbours) predate `yeastgem` and are being phased out. If you still need them, run `pip install -r code/requirements/requirements.txt`.

MEMOTE scores are reported automatically: a fast score on every pull request, and the full suite at release, published [here](https://sysbiochalmers.github.io/yeast-GEM/release_report.html). To run MEMOTE locally instead, see [`memote_snapshot.py`](code/python/tests/ci/memote_snapshot.py) or run `memote` directly.

## Model usage

Load and save the model with the corresponding functions, in MATLAB `loadYeastYaml` and `saveYeastYaml`, and in Python `load_yeast_yaml` and `save_yeast_yaml` of the [`yeastgem`](code/python/README.md) package. Files that COBRA-native functions such as `writeCbModel` write cannot be committed back to the GitHub repository. The `formats` input of `saveYeastYaml` and `save_yeast_yaml` also writes a local `.xml`/`.txt` build, for testing against tools that need SBML; most curation never needs it. The [documentation](https://yeast-gem.readthedocs.io/en/latest/guide/getting-started.html) shows examples.

# Contributing

Contributions are always welcome! Please read the [contributions guideline](https://github.com/SysBioChalmers/yeast-GEM/blob/main/.github/CONTRIBUTING.md) to get started.

## Contributors

Code contributors are reported automatically by GitHub under [Contributors](https://github.com/SysBioChalmers/yeast-GEM/graphs/contributors), while other contributions come in as [Issues](https://github.com/SysBioChalmers/yeast-GEM/issues).
