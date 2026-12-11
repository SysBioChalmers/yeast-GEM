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
| `r_4041` | biomass pseudoreaction | Produces biomass from the component pseudoreactions (protein, carbohydrate, RNA, DNA, lipid, ions and cofactors) |
| `r_4046` | non-growth associated maintenance reaction | ATP maintenance with the bounds fixed at 0.7 |
| `r_1714` | D-glucose exchange | Glucose uptake; the lower bound is -1 in the default medium |

## Reactions that are blocked by default

Four groups of reactions have both bounds at zero, because the enzymes are repressed or the substrate is absent in a defined medium. An [environment](environments.md) opens them.

| Reactions | Reason | Environment |
| --- | --- | --- |
| `r_0252` carnitine O-acetyltransferase | Defined medium has no carnitine | `carnitine` |
| `r_0472` glutamate synthase | Repressed when nitrogen is in excess | `nitrogen_limitation` |
| `r_0501`, `r_0507`, `r_0509` glycine cleavage | Repressed unless glycine is the nitrogen source or nitrogen is limiting | `glycine_nitrogen`, `nitrogen_limitation` |
