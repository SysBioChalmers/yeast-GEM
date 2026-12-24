# Getting started

Loading the SBML file, setting up the yeast-GEM functions, reading a reaction and its bounds, and running flux balance analysis on the default medium and with the anaerobic environment.

## Use the SBML file

Download [yeast-GEM.xml](https://raw.githubusercontent.com/SysBioChalmers/yeast-GEM/main/model/yeast-GEM.xml) of the latest release to the working folder. It needs only a tool that reads SBML Level 3 Version 1 with the FBC package. The example uses [RAVEN](https://raven-docs.readthedocs.io/en/latest/installation/raven.html) in MATLAB and [cobrapy](https://cobrapy.readthedocs.io/) in Python. It prints the numbers of reactions, metabolites and genes, and the growth rate in 1/h.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = importModel('yeast-GEM.xml');
fprintf('%d %d %d\n', numel(model.rxns), numel(model.mets), numel(model.genes));
sol = solveLP(model);
fprintf('%.4f\n', sol.f);
```

```text
4105 2749 1146
0.0828
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from cobra.io import read_sbml_model

model = read_sbml_model("yeast-GEM.xml")
print(len(model.reactions), len(model.metabolites), len(model.genes))
print(f"{model.slim_optimize():.4f}")
```

```text
4105 2749 1146
0.0828
```
:::
::::

The growth rate follows from the glucose uptake limit of 1 mmol/gDW/h in the default medium. It is not the maximum growth rate of yeast. The COBRA Toolbox reads the file with `readCbModel`, and [Files and formats](../model/files.md) lists the other formats.

## Set up the functions

The functions of the repository load the YAML source, apply environments and support curation. They need RAVEN (MATLAB) or raven-toolbox (Python), and the solver is chosen as part of installing those. Clone the repository first:

```bash
git clone --depth=1 https://github.com/SysBioChalmers/yeast-GEM.git
```

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

1. Install [RAVEN](https://raven-docs.readthedocs.io/en/latest/installation/raven.html), version 3.0.0 or later. Its documentation describes the installation and the choice of solver, and `checkInstallation` confirms that RAVEN and its solver work.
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

The functions load the YAML source. Loading reads the YAML file and merges the annotation tables, which takes about a minute. The model identifier carries the version: `yeastGEM_vX.Y.Z` for release X.Y.Z, and `yeastGEM_develop` on the `develop` branch, between releases.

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

The default medium is aerobic with glucose as the carbon source and an uptake limit of 1 mmol/gDW/h. The objective is the growth reaction, so the optimum is the growth rate in 1/h. The `anaerobic` [environment](../model/index.md#environments) blocks oxygen uptake, adds the supplements that anaerobic growth requires and changes the biomass. Without these supplements, a model with oxygen uptake blocked does not grow. The example applies it to a copy and prints the growth rate and the ethanol production (`r_1761`).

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

## Use measured rates

For an aerobic culture, both the glucose uptake (`r_1714`) and the oxygen uptake (`r_1992`) are set. Rates are in mmol/gDW/h, and uptake is negative. The example uses a chemostat with a dilution rate of 0.35 1/h, from {repo}`chemostatData_Tobias2013.tsv <data/physiology/chemostatData_Tobias2013.tsv>`. It prints the growth rate and the ethanol production (`r_1761`), first with only the glucose uptake set, then with both set.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
chemostat = setParam(model, 'lb', 'r_1714', -7.89);
sol = solveLP(chemostat);
fprintf('%.3f %.2f\n', sol.f, sol.x(getIndexes(chemostat, 'r_1761', 'rxns')));

chemostat = setParam(chemostat, 'lb', 'r_1992', -6.5);
sol = solveLP(chemostat);
fprintf('%.3f %.2f\n', sol.f, sol.x(getIndexes(chemostat, 'r_1761', 'rxns')));
```

```text
0.675 0.00
0.342 8.66
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
with model:
    model.reactions.r_1714.lower_bound = -7.89
    sol = model.optimize()
    print(f"{sol.objective_value:.3f} {sol.fluxes['r_1761']:.2f}")

    model.reactions.r_1992.lower_bound = -6.5
    sol = model.optimize()
    print(f"{sol.objective_value:.3f} {sol.fluxes['r_1761']:.2f}")
```

```text
0.675 0.00
0.342 8.66
```
:::
::::

With only the glucose uptake set, the model respires all glucose, grows almost twice as fast as the culture and produces no ethanol. The default medium does not limit the oxygen uptake, and the model has no limit on the capacity of respiration, so it does not predict at which growth rate ethanol formation starts. The measured oxygen uptake sets this limit. [ecYeastGEM](../ecosystem.md#ecyeastgem) limits the enzymes of respiration instead.

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The growth rate is zero after an edit | A reaction that the biomass needs is blocked | Check the bounds of the exchange reactions of the medium |
| `readYAMLmodel` is undefined, or the YAML does not read | RAVEN 2.x is on the MATLAB path | Install RAVEN 3.0.0 or later |
| A function warns that it is deprecated | The function is a wrapper in `code/deprecated` | Call the replacement that the warning names, see [Functions](functions.md#deprecated-functions) |
| The Python package cannot find the repository | It was installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| `applyYeastCondition` raises an error and the model is unchanged | The environment file has an invalid value or an identifier that is not in the model | Correct the file; the check runs before any change |

## See also

- [Model content](../model/content.md): identifiers and compartments.
- [Files and formats](../model/files.md): the files that the loaders read.
- [Environments](../model/index.md#environments): the environment files.

These pages of the RAVEN documentation use yeast-GEM in their examples, in MATLAB and Python. The version can be older than the latest release.

- [Flux balance analysis](https://raven-docs.readthedocs.io/en/latest/guide/fba.html) and [following fluxes through the network](https://raven-docs.readthedocs.io/en/latest/guide/following-fluxes.html)
- [Growth media](https://raven-docs.readthedocs.io/en/latest/guide/media.html) and [experimental data](https://raven-docs.readthedocs.io/en/latest/guide/experiments.html)
- [Biomass](https://raven-docs.readthedocs.io/en/latest/guide/biomass.html) and [lipids](https://raven-docs.readthedocs.io/en/latest/guide/lipids.html)

The pages on [gene deletions](https://raven-docs.readthedocs.io/en/latest/guide/deletions.html), [flux variability](https://raven-docs.readthedocs.io/en/latest/guide/fva.html), [sampling](https://raven-docs.readthedocs.io/en/latest/guide/sampling.html) and [engineering targets](https://raven-docs.readthedocs.io/en/latest/guide/engineering.html) describe methods that apply to yeast-GEM as well.
