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

1. Install [RAVEN](https://raven-docs.readthedocs.io/en/latest/installation/raven.html), version 3.0.0b4 or later (a pre-release). Its documentation describes the installation and the choice of solver, and `checkInstallation` confirms that RAVEN and its solver work.
2. Run `setupYeastGEM` in the `yeast-GEM` folder. It adds the `code` folder and its function subfolders to the path and checks that RAVEN is found. `setupYeastGEM(true)` also saves the path for later MATLAB sessions.
:::
:::{tab-item} 🐍 Python
:sync: python

1. Install [raven-toolbox](https://raven-docs.readthedocs.io/en/latest/installation/python.html) and, with it, a solver. Its documentation describes both. Python 3.11 or later is needed.
2. Install the `yeastgem` package from the clone. It is not on PyPI.

```bash
pip install -e yeast-GEM/code/python
```

The package finds the repository root from its install location, from the environment variable `YEAST_GEM_PATH`, or from a `.env` file in the root, in that order.
:::
::::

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

```text
yeastGEM_...
4105 2749 1146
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
equation = constructEquations(model, 'r_1714');
disp(equation{1})
disp([model.lb(idx) model.ub(idx)])
```

```text
D-glucose exchange
D-glucose[e] <=> 
          -1        1000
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

anaerobic = applyYeastCondition(model, 'anaerobic');
sol = solveLP(anaerobic);
fprintf('%.4f\n', sol.f);
fprintf('%.4f\n', sol.x(getIndexes(anaerobic, 'r_1761', 'rxns')));
```

```text
0.0828
0.0109
1.7086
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
0.0828
0.0109
1.7086
```
:::
::::

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The growth rate is zero after an edit | A reaction that the biomass needs is blocked | Check the bounds of the exchange reactions of the medium |
| `readYAMLmodel` is undefined, or the YAML does not read | RAVEN 2.x is on the MATLAB path | Install RAVEN 3.0.0b4 or later |
| A function warns that it is deprecated | The function is a wrapper in `code/deprecated` | Call the replacement that the warning names, see [Functions](functions.md#deprecated-functions) |
| The Python package cannot find the repository | It was installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| `applyYeastCondition` raises an error and the model is unchanged | The environment file has an invalid value or an identifier that is not in the model | Correct the file; the check runs before any change |

## See also

- [Model content](../model/content.md): identifiers and compartments.
- [Files and formats](../model/files.md): the files that the loaders read.
- [Environments](../model/index.md#environments): the environment files.
