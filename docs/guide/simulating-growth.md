# Simulating growth

Running flux balance analysis on the default medium, and again after applying the anaerobic environment.

## Functions

| MATLAB | Python | |
| --- | --- | --- |
| `solveLP` | `Model.optimize` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | Maximise the objective, which is growth (`r_2111`) |
| `applyYeastCondition` | `yeastgem.conditions.apply` | Apply a file of `data/conditions` to the model |

## Setup

The page continues from [Getting started](getting-started.md): the model is loaded as `model`.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = loadYeastYaml();
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from yeastgem import conditions, load_yeast_yaml

model = load_yeast_yaml()
```
:::
::::

## Growth on the default medium

The default medium is aerobic with glucose as the carbon source and an uptake limit of 1 mmol/gDW/h. The objective is the growth reaction, so the optimum is the growth rate in 1/h.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
sol = solveLP(model);
fprintf('%.4f\n', sol.f);
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
sol = model.optimize()
print(f"{sol.objective_value:.4f}")
```

```text
0.0811
```
:::
::::

## Anaerobic growth

The `anaerobic` environment blocks oxygen uptake and adds the supplements that anaerobic growth requires. The example applies it to a copy and prints the growth rate and the ethanol production (`r_1761`).

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
anaerobic = applyYeastCondition(model, 'anaerobic');
sol = solveLP(anaerobic);
fprintf('%.4f\n', sol.f);
fprintf('%.4f\n', sol.x(getIndexes(anaerobic, 'r_1761', 'rxns')));
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
anaerobic = model.copy()
conditions.apply(anaerobic, "anaerobic")
sol = anaerobic.optimize()
print(f"{sol.objective_value:.4f}")
print(f"{sol.fluxes['r_1761']:.4f}")
```

```text
0.0109
1.7046
```
:::
::::

The other environments are listed in [Environments](../model/environments.md).

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The growth rate is zero after an edit | A reaction that the biomass needs is blocked | Check the bounds of the exchange reactions of the medium |
| `applyYeastCondition` raises an error and the model is unchanged | The environment file has an invalid value or an identifier that is not in the model | Correct the file; the check runs before any change |

## See also

- [Environments](../model/environments.md): the environment files.
- [Validation](../model/validation.md): the comparison of simulations with experiments.
