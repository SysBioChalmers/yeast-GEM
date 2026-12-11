# Installation

The model is a set of files, so any software that reads SBML or the RAVEN YAML format can use it. The MATLAB functions and the Python package are needed to load the YAML source, apply environments and curate the model.

::::{grid} 1 2 2 2

:::{grid-item-card} MATLAB
:link: matlab
:link-type: doc

RAVEN, the COBRA Toolbox and the functions in `code/`.
:::

:::{grid-item-card} Python
:link: python
:link-type: doc

cobrapy and the `yeastgem` package.
:::

::::

## Choosing a solver

Flux balance analysis needs a linear-programming solver.

| Solver | Licence | Note |
| --- | --- | --- |
| GLPK | Open source | Installed with cobrapy and bundled with RAVEN; sufficient for the examples on this site |
| Gurobi | Free academic | Faster on large problems |

```{toctree}
:hidden:

matlab
python
```
