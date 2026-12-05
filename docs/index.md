# yeast-GEM

<div class="site-hero">
  <div class="site-logo-row">
    <img class="site-logo-light" src="_static/yeast-logo.png" alt="yeast-GEM logo, a smiling yeast cell">
    <img class="site-logo-dark" src="_static/yeast-logo-white.png" alt="yeast-GEM logo, a smiling yeast cell">
    <p class="site-title">yeast-GEM</p>
    <p class="site-tag">MATLAB &amp; Python</p>
  </div>
  <p class="site-tagline">The consensus genome-scale metabolic model of Saccharomyces cerevisiae, curated by the community, with MATLAB and Python tools to load, simulate and curate it.</p>
</div>

yeast-GEM is a stoichiometric model of the metabolism of the yeast *Saccharomyces cerevisiae* (strain S288C). It continues the yeastnet project and is released in versions that are archived on Zenodo. The repository provides MATLAB functions, which build on RAVEN, and the Python package `yeastgem`, which builds on cobrapy. This site documents the model and both sets of tools.

## Get the model

::::{tab-set}
:::{tab-item} Release (SBML, YAML)

Download the [latest release](https://github.com/SysBioChalmers/yeast-GEM/releases/latest). The SBML file loads in any tool that reads SBML Level 3 Version 1 with the FBC package, for example `cobra.io.read_sbml_model` in cobrapy.
:::
:::{tab-item} Python (git)

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
pip install -e yeast-GEM/code/python
```
:::
:::{tab-item} MATLAB (git)

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
```

Add the `code` folder to the MATLAB path. [Installation](installation/index.md) lists the RAVEN version that each function needs.
:::
::::

## Key features

::::{grid} 1 2 3 3

:::{grid-item-card} Consensus model
One reconstruction that the yeast community extends through issues and pull requests, with every release archived on Zenodo.
:::

:::{grid-item-card} Genome-scale
Reactions, metabolites and genes in fourteen compartments, with a growth reaction and a biomass pseudoreaction. [Model content](model/content.md) gives the identifiers.
:::

:::{grid-item-card} Validated on every change
Growth rates, gene essentiality and anaerobic fluxes are compared with experiments on each pull request. See [Validation](model/validation.md).
:::

:::{grid-item-card} Environments as data
Anaerobic growth, nitrogen limitation, glycine as nitrogen source and carnitine supplementation are YAML files that MATLAB and Python apply identically.
:::

:::{grid-item-card} Plain-text source
The model is a YAML file with TSV tables for cross-references, so a curation is a reviewable text diff. See [Files and formats](model/files.md).
:::

:::{grid-item-card} Enzyme-constrained version
ecYeastGEM adds enzyme constraints and is built with geckopy from each yeast-GEM release. It is available from the [ecModels](https://github.com/CompMetEng/ecModels/tree/main/ecYeastGEM) repository.
:::

::::

## Quick start

The example loads the model and runs flux balance analysis (FBA) with the objective growth (`r_2111`) and glucose uptake limited to 1 mmol/gDW/h.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

```matlab
model = loadYeastYaml();
sol = solveLP(model);
fprintf('Growth rate: %.4f h-1\n', sol.f);
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from yeastgem import load_yeast_yaml

model = load_yeast_yaml()
sol = model.optimize()
print(f"Growth rate: {sol.objective_value:.4f} h-1")
```
:::
::::

## Where to go next

::::{grid} 1 2 2 2

:::{grid-item-card} Installation
:link: installation/index
:link-type: doc

Software for the model, the MATLAB functions and the Python package.
:::

:::{grid-item-card} The model
:link: model/index
:link-type: doc

Content, files, environments, validation and releases.
:::

:::{grid-item-card} Guide
:link: guide/index
:link-type: doc

Loading, simulating and curating, with MATLAB and Python side by side.
:::

:::{grid-item-card} Citations
:link: references
:link-type: doc

The papers to cite and the licence.
:::

::::

## Citing yeast-GEM

> Zhang C et al. (2024). **Yeast9: a consensus genome-scale metabolic model for *S. cerevisiae* curated by the community.** Molecular Systems Biology. <https://doi.org/10.1038/s44320-024-00060-7>

Cite the version that was used as well. [Releases and versions](model/releases.md) explains how.

## Source code

yeast-GEM is released under the CC BY 4.0 licence at [SysBioChalmers/yeast-GEM](https://github.com/SysBioChalmers/yeast-GEM). Bug reports and curation requests go to the [issue tracker](https://github.com/SysBioChalmers/yeast-GEM/issues), and questions to the [discussions](https://github.com/SysBioChalmers/yeast-GEM/discussions). The older [landing page](https://sysbiochalmers.github.io/yeast-GEM/) and the [MEMOTE report](https://sysbiochalmers.github.io/yeast-GEM/release_report.html) of the latest release are on GitHub Pages.

```{toctree}
:hidden:

installation/index
model/index
guide/index
references
```
