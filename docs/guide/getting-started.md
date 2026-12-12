# Getting started

Setting up the yeast-GEM functions, loading the model, reading a reaction and its bounds, and running flux balance analysis on the default medium and with the anaerobic environment.

## Set up

The model files need no set-up. The SBML file (`model/yeast-GEM.xml`, in every release and on the `main` branch) is read by any tool that supports SBML Level 3 Version 1 with the FBC package, for example `readCbModel` in the COBRA Toolbox or `cobra.io.read_sbml_model` in cobrapy. [Files and formats](../model/files.md) lists the other formats.

Set-up is needed to use the functions of the repository, which load the YAML source, apply environments and support curation. They need RAVEN (MATLAB) or raven-toolbox (Python), and the solver is chosen as part of installing those. Clone the repository first:

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
```

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

1. Install [RAVEN](https://github.com/CompMetEng/RAVEN), version 3.0.0b3 or later (a pre-release, see its releases page). Its documentation describes the installation and the choice of solver, and `checkInstallation` confirms that RAVEN and its solver work.
2. Add the `code` folder to the path:

```matlab
addpath(fullfile('yeast-GEM', 'code'))
```
:::
:::{tab-item} 🐍 Python
:sync: python

1. Install [raven-toolbox](https://github.com/CompMetEng/raven-toolbox) and, with it, a solver. Its documentation describes both. Python 3.11 or later is needed.
2. Install the `yeastgem` package from the clone. It is not on PyPI.

```bash
pip install -e yeast-GEM/code/python
```

The package finds the repository root from its install location, from the environment variable `YEAST_GEM_PATH`, or from a `.env` file in the root, in that order.
:::
::::

## Functions

| MATLAB | Python | |
| --- | --- | --- |
| `loadYeastYaml` | `load_yeast_yaml` | Load `model/yeast-GEM.yml` with the annotation tables |
| `getIndexes` | `model.reactions.get_by_id` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | Find a reaction by identifier |
| `constructEquations` | `Reaction.reaction` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | The reaction equation as text |
| `solveLP` | `Model.optimize` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | Maximise the objective, which is growth (`r_2111`) |
| `applyEnvironment` | `yeastgem.conditions.apply` | Apply a file of `data/conditions` to the model |

## Load the model

Loading reads the YAML file and merges the annotation tables, which takes about a minute. The model identifier carries the version: `yeastGEM_v9.1.1` for release 9.1.1, and `yeastGEM_develop` on the `develop` branch, between releases.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = loadYeastYaml();
disp(model.id)
fprintf('%d %d %d\n', numel(model.rxns), numel(model.mets), numel(model.genes));
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from yeastgem import conditions, load_yeast_yaml

model = load_yeast_yaml()
print(model.id)
print(len(model.reactions), len(model.metabolites), len(model.genes))
```

```text
yeastGEM_...
4105 2749 1146
```
:::
::::

The three numbers are the reactions, metabolites and genes.

## Inspect a reaction

Reaction `r_1714` is the glucose exchange. The lower bound of -1 limits the glucose uptake to 1 mmol/gDW/h.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
idx = getIndexes(model, 'r_1714', 'rxns');
disp(model.rxnNames{idx})
disp(constructEquations(model, 'r_1714'))
disp([model.lb(idx) model.ub(idx)])
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
rxn = model.reactions.get_by_id("r_1714")
print(rxn.name)
print(rxn.reaction)
print(rxn.bounds)
```

```text
D-glucose exchange
s_0565 <=>
(-1.0, 1000.0)
```
:::
::::

## Simulate growth

The default medium is aerobic with glucose as the carbon source and an uptake limit of 1 mmol/gDW/h. The objective is the growth reaction, so the optimum is the growth rate in 1/h. The `anaerobic` [environment](../model/index.md#environments) blocks oxygen uptake and adds the supplements that anaerobic growth requires. The example applies it to a copy and prints the growth rate and the ethanol production (`r_1761`).

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
sol = solveLP(model);
fprintf('%.4f\n', sol.f);

anaerobic = applyEnvironment(model, 'anaerobic');
sol = solveLP(anaerobic);
fprintf('%.4f\n', sol.f);
fprintf('%.4f\n', sol.x(getIndexes(anaerobic, 'r_1761', 'rxns')));
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
sol = model.optimize()
print(f"{sol.objective_value:.4f}")

anaerobic = model.copy()
conditions.apply(anaerobic, "anaerobic")
sol = anaerobic.optimize()
print(f"{sol.objective_value:.4f}")
print(f"{sol.fluxes['r_1761']:.4f}")
```

```text
0.0811
0.0109
1.7046
```
:::
::::

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The growth rate is zero after an edit | A reaction that the biomass needs is blocked | Check the bounds of the exchange reactions of the medium |
| `readYAMLmodel` is undefined, or the YAML does not read | RAVEN 2.x is on the MATLAB path | Install RAVEN 3.0.0b3 or later |
| `loadYeastModel` warns that it is deprecated | The function is a shim | Call `loadYeastYaml` |
| The Python package cannot find the repository | It was installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| `applyEnvironment` raises an error and the model is unchanged | The environment file has an invalid value or an identifier that is not in the model | Correct the file; the check runs before any change |

## See also

- [Model content](../model/content.md): identifiers and compartments.
- [Files and formats](../model/files.md): the files that the loaders read.
- [Environments](../model/index.md#environments): the environment files.
