# Model content

<!-- docs-site: concept-page -->

The model holds reactions, metabolites and genes, each with an identifier, a name, and annotation that links to external databases.

## Identifiers

| Entity | Identifier form | Example |
| --- | --- | --- |
| Reaction | `r_` and four digits | `r_1714`, D-glucose exchange |
| Metabolite | `s_` and four digits, one per compartment | `s_0565`, D-glucose in the extracellular compartment |
| Gene | Systematic name from the *Saccharomyces* Genome Database | `YDR127W` |

Each metabolite exists once per compartment, so one compound has several `s_` identifiers. Cross-references to BiGG, ChEBI, KEGG, MetaNetX, EC numbers and UniProt are in the annotation tables described in [Files and formats](files.md).

## Find an identifier

The examples load the model with the functions of the repository, see [Set up the functions](../guide/getting-started.md#set-up-the-functions). The searches also work on a model from the SBML file, except the gene search in Python. The first search finds a metabolite by name and compartment, the second a reaction by its BiGG identifier, and the last one a gene by its standard name.

::::{tab-set}
:::{tab-item} Ⓜ️ MATLAB
:sync: matlab

<!-- run-examples: skip -->
```matlab
model = loadYeastYaml();

disp(model.mets(getIndexes(model, 'ethanol[e]', 'metcomps')))

bigg = extractMiriam(model.rxnMiriams, 'bigg.reaction');
disp(model.rxns(strcmp(bigg, 'PGI')))

disp(model.genes(strcmp(model.geneShortNames, 'ADH1')))
```

```text
    {'s_0681'}
    {'r_0467'}
    {'YOL086C'}
```
:::
:::{tab-item} 🐍 Python
:sync: python

```python
from yeastgem import load_yeast_yaml

model = load_yeast_yaml()

print([m.id for m in model.metabolites if m.name == "ethanol" and m.compartment == "e"])

print([r.id for r in model.reactions if r.annotation.get("bigg.reaction") == "PGI"])

print([g.id for g in model.genes if g.name == "ADH1"])
```

```text
['s_0681']
['r_0467']
['YOL086C']
```

The standard gene names are empty when cobrapy reads the SBML file; the *Saccharomyces* Genome Database gives the systematic name.
:::
::::

Fewer than half of the reactions have a BiGG identifier, so a search without a result does not show that the reaction is missing. A search by the name of a metabolite or gene, followed by its reactions, does not depend on cross-references. [Metabolic Atlas](https://metabolicatlas.org/explore/Yeast-GEM) searches the model in the browser.

## Confidence scores

A reaction can have a confidence score, which states the kind of evidence for it. The scale is that of the reconstruction protocol of [Thiele and Palsson (2010)](https://doi.org/10.1038/nprot.2009.203).

| Score | Evidence | Example |
| --- | --- | --- |
| 4 | Biochemical data | Assay of the purified enzyme |
| 3 | Genetic data | Characterisation of a deletion or an overexpression |
| 2 | Physiological data or sequence data | Secretion of a product; genome annotation |
| 1 | Modelling data | No evidence, but the model needs the reaction |
| 0 | Not evaluated | |

In the protocol, several types of evidence add up: a reaction with physiological and sequence evidence can have the score 4.

Most scores in yeast-GEM were assigned by a script and not by a review of the evidence. The script gave 3 to a reaction with a gene and a literature reference, 2 to a reaction with a gene and no reference, 1 to pseudoreactions and other reactions that the model needs, and 0 to other reactions without a gene. No reaction has the score 4, and most exchange reactions have no score. A score of 3 therefore shows that a reference is recorded, and the reference itself shows the kind of evidence.

The scores are in the field `rxnConfidenceScores` in MATLAB, and in `reaction.notes["confidence_score"]` in Python when the model is loaded with `load_yeast_yaml`.

## Compartments

| Identifier | Compartment |
| --- | --- |
| `c` | cytoplasm |
| `e` | extracellular |
| `ce` | cell envelope |
| `m` | mitochondrion |
| `n` | nucleus |
| `p` | peroxisome |
| `er` | endoplasmic reticulum |
| `g` | Golgi |
| `lp` | lipid particle |
| `v` | vacuole |
| `erm` | endoplasmic reticulum membrane |
| `gm` | Golgi membrane |
| `mm` | mitochondrial membrane |
| `vm` | vacuolar membrane |

## Growth and biomass

| Identifier | Name | Role |
| --- | --- | --- |
| `r_2111` | growth | Objective of the model; consumes the biomass metabolite |
| `r_4041` | biomass pseudoreaction | Consumes the component metabolites (protein, carbohydrate, RNA, DNA, lipid, ions and cofactors) and produces the biomass metabolite |
| `r_4046` | non-growth associated maintenance reaction | ATP maintenance with the bounds fixed at 0.7 |
| `r_1714` | D-glucose exchange | Glucose uptake; the lower bound is -1 in the default medium |

The biomass pseudoreaction is the sum of the pseudoreactions of protein, carbohydrate, RNA, DNA, lipid backbone and lipid chain, ions and cofactors. The growth-associated maintenance is the stoichiometry of ATP, ADP, water, protons and phosphate in `r_4041`. The names of these pseudoreactions and the components that count in the mass total are listed in `data/yeastgem/config.yml`, which the [biomass functions](../guide/functions.md#biomass-and-maintenance) read.

## Reactions that are blocked by default

The reactions in the table have both bounds at zero. An [environment](index.md#environments) opens some of them, and the upper bound of the proton leaks can be set to 1000 to simulate a leak.

| Reactions | Reason | Environment |
| --- | --- | --- |
| `r_0252` carnitine O-acetyltransferase | Defined medium has no carnitine | `carnitine` |
| `r_0472` glutamate synthase | Repressed when nitrogen is in excess | `nitrogen_limitation` |
| `r_0501`, `r_0507`, `r_0509` glycine cleavage | Repressed unless glycine is the nitrogen source or nitrogen is limiting | `glycine_nitrogen`, `nitrogen_limitation` |
| `r_1824` H+ diffusion, `r_2129` proton leak | Proton leaks without gene association; they return protons without the ATP cost of restoring the gradient | none |
| `r_1663` bicarbonate exchange | Avoids an exchange of carbon dioxide against bicarbonate | none |
| `r_4062` lipid backbone exchange, `r_4064` lipid chain exchange | Internal parts of the biomass, not components of a medium | none |
| `r_0217` aspartate transaminase (mitochondrial) | No significant mitochondrial flux | none |
| `r_0312` cysteine synthase | The enzyme has a regulatory role only | none |
| `r_1250` putrescine excretion, `r_1259` spermidine excretion | No reason is recorded in the model | none |
