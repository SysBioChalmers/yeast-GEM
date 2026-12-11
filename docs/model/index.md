# The model

yeast-GEM is the consensus genome-scale metabolic model of *Saccharomyces cerevisiae*, strain S288C. It is the continuation of the [yeastnet](https://sourceforge.net/projects/yeast/) project, and the publication of yeast9 describes the community curation that produced version 9.

| Property | Value |
| --- | --- |
| Organism | *Saccharomyces cerevisiae*, NCBI taxonomy [559292](https://identifiers.org/taxonomy:559292) |
| Genome | [GCA_000146045.2](https://identifiers.org/insdc.gca:GCA_000146045.2) |
| Strain | S288C |
| Type | Curated reconstruction of general metabolism |
| Default condition | Aerobic, glucose-limited, defined medium |
| Model source | [YeastMetabolicNetwork](http://doi.org/10.1038/nbt1492) |

The numbers of reactions, metabolites and genes, and the validation results of a release, are stamped in the [release notes](https://github.com/SysBioChalmers/yeast-GEM/releases/latest) at release time, because the development branch changes with every curation.

::::{grid} 1 2 2 2

:::{grid-item-card} Model content
:link: content
:link-type: doc

Identifiers, compartments, and the growth and biomass reactions.
:::

:::{grid-item-card} Files and formats
:link: files
:link-type: doc

The YAML source, the annotation tables and the exported formats.
:::

:::{grid-item-card} Environments
:link: environments
:link-type: doc

Anaerobic growth, nitrogen sources and carnitine.
:::

:::{grid-item-card} Validation
:link: validation
:link-type: doc

The checks against experimental data.
:::

:::{grid-item-card} Releases and versions
:link: releases
:link-type: doc

Versioning, archiving, release notes and citation.
:::

::::

```{toctree}
:hidden:

content
files
environments
validation
releases
```
