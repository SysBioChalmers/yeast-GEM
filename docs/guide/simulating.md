# Simulating conditions

Changing the carbon source, setting measured uptake rates, and simulating a laboratory strain with its supplements.

The examples use the model with the default medium, see [Set up the functions](getting-started.md#set-up-the-functions). For oxygen-free cultures and other conditions that change more than an uptake rate, apply an [environment](../model/index.md#environments).

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = loadYeastYaml();
sol = solveLP(model);
fprintf('%.4f\n', sol.f);
```

```text
0.0828
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from yeastgem import load_yeast_yaml

model = load_yeast_yaml()
print(f"{model.slim_optimize():.4f}")
```

```text
0.0828
```
:::
::::

## Exchange reactions

A medium is set through the lower bounds of the exchange reactions. A negative flux is uptake and a positive flux is secretion, in mmol/gDW/h. A lower bound of 0 blocks uptake.

| Compound | Reaction | Lower bound in the default medium |
| --- | --- | --- |
| D-glucose | `r_1714` | -1 |
| Oxygen | `r_1992` | -1000 |
| Ammonium | `r_1654` | -1000 |
| Phosphate | `r_2005` | -1000 |
| Sulphate | `r_2060` | -1000 |
| Carbon dioxide | `r_1672` | 0 |
| Ethanol | `r_1761` | 0 |
| Glycerol | `r_1808` | 0 |
| Acetate | `r_1634` | 0 |
| D-galactose | `r_1710` | 0 |
| D-fructose | `r_1709` | 0 |
| Sucrose | `r_2058` | 0 |
| Maltose | `r_1931` | 0 |

The default medium also opens the uptake of water, protons and mineral ions. [Find an identifier](../model/content.md#find-an-identifier) shows how to look up other compounds.

## Change the carbon source

The example closes the glucose uptake and opens an ethanol uptake of 3 mmol/gDW/h, which is the same amount of carbon as 1 mmol/gDW/h of glucose. It prints the growth rate and the oxygen flux (`r_1992`).

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
ethanol = setParam(model, 'lb', {'r_1714', 'r_1761'}, [0 -3]);
sol = solveLP(ethanol);
fprintf('%.4f %.2f\n', sol.f, sol.x(getIndexes(ethanol, 'r_1992', 'rxns')));
```

```text
0.0868 -5.22
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
with model:
    model.reactions.r_1714.lower_bound = 0
    model.reactions.r_1761.lower_bound = -3
    sol = model.optimize()
    print(f"{sol.objective_value:.4f} {sol.fluxes['r_1992']:.2f}")
```

```text
0.0868 -5.22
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

## Simulate a laboratory strain

The model describes the prototrophic S288C network. An auxotrophic strain is simulated by deleting its marker genes and opening the uptake of the supplements in its medium. The example uses the markers of BY4741.

| Marker | Gene in the model | Supplement | Exchange reaction |
| --- | --- | --- | --- |
| *his3* | `YOR202W` | L-histidine | `r_1893` |
| *leu2* | `YCL018W` | L-leucine | `r_1899` |
| *met15* (*met17*) | `YLR303W` | L-methionine | `r_1902` |
| *ura3* | `YEL021W` | Uracil | `r_2090` |

It prints the growth rate of the strain without supplements, of the strain with an uptake limit of 0.05 mmol/gDW/h for each supplement, and of the prototroph with the same supplements.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
supplements = {'r_1893', 'r_1899', 'r_1902', 'r_2090'};
strain = removeGenes(model, {'YOR202W', 'YCL018W', 'YLR303W', 'YEL021W'});
sol = solveLP(strain);
fprintf('%.4f\n', abs(sol.f));

strain = setParam(strain, 'lb', supplements, -0.05);
sol = solveLP(strain);
fprintf('%.4f\n', sol.f);

prototroph = setParam(model, 'lb', supplements, -0.05);
sol = solveLP(prototroph);
fprintf('%.4f\n', sol.f);
```

```text
0.0000
0.0905
0.0905
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
supplements = ["r_1893", "r_1899", "r_1902", "r_2090"]

with model:
    for gene in ["YOR202W", "YCL018W", "YLR303W", "YEL021W"]:
        model.genes.get_by_id(gene).knock_out()
    print(f"{abs(model.slim_optimize()):.4f}")

    for rxn in supplements:
        model.reactions.get_by_id(rxn).lower_bound = -0.05
    print(f"{model.slim_optimize():.4f}")

with model:
    for rxn in supplements:
        model.reactions.get_by_id(rxn).lower_bound = -0.05
    print(f"{model.slim_optimize():.4f}")
```

```text
0.0000
0.0905
0.0905
```
:::
::::

The supplements raise the growth rate of the prototroph from 0.0828 to 0.0905 1/h, because the model does not synthesise the supplied compounds, and it takes up more leucine and methionine than the biomass needs and uses the excess in other reactions. A strain is therefore compared with a prototroph on the same medium. An uptake limit below the demand of the biomass limits the growth rate: at 0.01 mmol/gDW/h, leucine limits the growth of the strain to 0.0276 1/h.

## Troubleshooting

| Problem | Possible reason | Solution |
| --- | --- | --- |
| The model is infeasible after the glucose uptake is closed | The maintenance reaction `r_4046` has a fixed flux, which needs a carbon source | Open the uptake of another carbon source |
| The growth rate of a strain is zero | A supplement of the medium is missing | Open the exchange reaction of each supplement |
| The model does not grow after the oxygen uptake is closed | Anaerobic growth needs supplements and another biomass composition | Apply the `anaerobic` [environment](../model/index.md#environments) |

## See also

- [Environments](../model/index.md#environments): anaerobic growth, nitrogen limitation, glycine and carnitine.
- [What the model does not cover](../model/index.md#what-the-model-does-not-cover).
- [Growth media](https://raven-docs.readthedocs.io/en/latest/guide/media.html) and [gene deletions](https://raven-docs.readthedocs.io/en/latest/guide/deletions.html) in the RAVEN documentation.
