# Getting started

Loading yeast-GEM and reading its size, a reaction and its bounds.

## Functions

| MATLAB | Python | |
| --- | --- | --- |
| `loadYeastYaml` | `load_yeast_yaml` | Load `model/yeast-GEM.yml` with the annotation tables |
| `getIndexes` | `model.reactions.get_by_id` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | Find a reaction by identifier |
| `constructEquations` | `Reaction.reaction` {bdg-link-secondary}`cobrapy <https://cobrapy.readthedocs.io/en/latest/autoapi/cobra/index.html>` | The reaction equation as text |

## Setup

[Installation](../installation/index.md) lists the software. The examples run in a clone of the repository, and the loaders find the model from the install location of the code.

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
from yeastgem import load_yeast_yaml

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

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The loader cannot find `yeast-GEM.yml` | The Python package is installed without `-e` | Install with `pip install -e`, or set `YEAST_GEM_PATH` |
| `readYAMLmodel` fails in MATLAB | RAVEN 2.x is on the path | Use RAVEN 3.0.0b3 or later, see [MATLAB installation](../installation/matlab.md) |

## See also

- [Model content](../model/content.md): identifiers and compartments.
- [Files and formats](../model/files.md): the files that the loaders read.
