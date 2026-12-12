# Guide

The guide covers three tasks, with MATLAB and Python side by side: loading and inspecting the model, simulating growth in an environment, and curating the model. [Getting started](getting-started.md) is the first page.

:::{admonition} MATLAB and Python
:class: info
Task pages show both languages in tabs. MATLAB functions are written in `camelCase` and the functions of the `yeastgem` package in `snake_case`. The Python tab runs on cobrapy, so a model there is a `cobra.Model`, and the MATLAB tab runs on RAVEN, so a model there is a structure.
:::

## Executed examples

The Python blocks on the task pages are run by the workflow [Guide examples](https://github.com/SysBioChalmers/yeast-GEM/actions/workflows/examples.yml), and the output beneath each block is compared with the output of the run. A change of the model that alters a printed number makes the workflow fail until the page is updated with `python docs/scripts/run_examples.py --update`. The MATLAB blocks are not executed yet.

## Pages

1. [Getting started](getting-started.md): load the model and inspect it.
2. [Simulating growth](simulating-growth.md): flux balance analysis and environments.
3. [Curating the model](curating.md): the workflow for a change to the model.

```{toctree}
:hidden:

getting-started
simulating-growth
curating
```
