# yeast-GEM

<div class="site-hero">
  <div class="site-logo-row">
    <img class="site-logo-light" src="_static/yeast-logo.png" alt="yeast-GEM logo, a smiling yeast cell">
    <img class="site-logo-dark" src="_static/yeast-logo-white.png" alt="yeast-GEM logo, a smiling yeast cell">
    <p class="site-title">yeast-GEM</p>
  </div>
</div>

yeast-GEM is the community-curated consensus genome-scale metabolic model of the yeast *Saccharomyces cerevisiae* (strain S288C), for constraint-based modelling and other approaches that need a stoichiometric description of the metabolic network. It continues the yeastnet project (2008-2018), and provides MATLAB and Python tools to load, simulate and curate it.

The repository provides:

- **The model**, in SBML and other formats.
- **MATLAB and Python functions** that apply condition-specific constraints and aid in curation.
- **Open development** on GitHub, where contributions from the user community are welcome.

This site documents the model and both sets of functions.

## Get the model

::::{tab-set}
:::{tab-item} SBML only

Download [yeast-GEM.xml](https://raw.githubusercontent.com/SysBioChalmers/yeast-GEM/main/model/yeast-GEM.xml) of the latest release. It loads in any tool that reads SBML Level 3 Version 1 with the FBC package, for example `cobra.io.read_sbml_model` in cobrapy. The release notes and the earlier releases are on [GitHub](https://github.com/SysBioChalmers/yeast-GEM/releases/latest).
:::
:::{tab-item} Full release (download)

Download the [latest release](https://github.com/SysBioChalmers/yeast-GEM/archive/refs/heads/main.zip) as a ZIP file. It holds the model in every format (SBML, YAML, text, Excel and MAT) and the annotation tables. The release notes and the earlier releases are on [GitHub](https://github.com/SysBioChalmers/yeast-GEM/releases/latest).
:::
:::{tab-item} Repository (git)

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
```
:::
::::

## Quick start

The example loads the model and runs flux balance analysis (FBA) with the objective growth (`r_2111`) and glucose uptake limited to 1 mmol/gDW/h. It needs the repository and the set-up of the functions, which [Getting started](guide/getting-started.md#set-up-the-functions) describes. The SBML file loads [without the set-up](guide/getting-started.md#use-the-sbml-file).

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

```matlab
model = loadYeastYaml();
sol = solveLP(model);
fprintf('Growth rate: %.4f h-1\n', sol.f);
```

```text
Growth rate: 0.0828 h-1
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

```text
Growth rate: 0.0828 h-1
```
:::
::::

## Where to start

- New to these models: [What is a genome-scale model?](https://raven-docs.readthedocs.io/en/latest/guide/genome-scale-models.html) (RAVEN documentation)
- Load the SBML file: [Use the SBML file](guide/getting-started.md#use-the-sbml-file)
- Look up a reaction, metabolite or gene: [Find an identifier](model/content.md#find-an-identifier), or [Metabolic Atlas](https://metabolicatlas.org/explore/Yeast-GEM) in the browser
- Simulate a condition: [Simulate growth](guide/getting-started.md#simulate-growth) and [Environments](model/index.md#environments)
- Compare the predictions with experimental data: [Validation](model/index.md#validation)
- Compare or cite versions: [Releases and versions](model/releases.md)
- Use enzyme constraints or related models: [Ecosystem](ecosystem.md)
- Change the model: [Curating the model](guide/curating.md) and [Functions](guide/functions.md)
- Report a problem or propose a change: [GitHub Issues](https://github.com/SysBioChalmers/yeast-GEM/issues)

Questions and ideas are welcome in [GitHub Discussions](https://github.com/SysBioChalmers/yeast-GEM/discussions).

## Citing yeast-GEM

> Zhang C et al. (2024). **Yeast9: a consensus genome-scale metabolic model for *S. cerevisiae* curated by the community.** Molecular Systems Biology. <https://doi.org/10.1038/s44320-024-00060-7>

Mention the precise version that was used. The references to cite for earlier yeast-GEM releases are in [Releases and versions](model/releases.md).

```{toctree}
:hidden:

model/index
guide/getting-started
guide/functions
guide/curating
ecosystem
```
