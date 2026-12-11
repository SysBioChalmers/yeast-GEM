# The model

<!-- docs-site: concept-page -->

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

## Pages

- [Model content](content.md): identifiers, compartments, and the growth and biomass reactions.
- [Files and formats](files.md): the YAML source, the annotation tables and the exported formats.
- [Releases and versions](releases.md): versioning, archiving, release notes and citation.

## Environments

An environment is a YAML file in `data/conditions` that changes the medium and a few reactions of the model. `applyEnvironment` (MATLAB) and `yeastgem.conditions.apply` (Python) read the same files, so both languages apply identical constraints.

| Environment | Effect |
| --- | --- |
| `minimal_Y6` | Defined minimal medium with ammonium, glucose (uptake limited to 1 mmol/gDW/h), oxygen, phosphate, sulphate and trace elements. It closes the uptake of all other exchange reactions, and blocks bicarbonate and the lipid backbone and chain exchanges. It is the canonical medium that `saveYeastYaml` applies. |
| `anaerobic` | Blocks oxygen uptake, opens the uptake of sterols, fatty acids, nicotinate, pantothenate and thiamine, blocks MDH2 and IDP2, and changes the amino acid ratio and the biomass cofactors (heme a is removed, and an FADH2 term is added to the biomass reaction) |
| `nitrogen_limitation` | Enables glutamate synthase (`r_0472`) and two reactions of the glycine cleavage system (`r_0501`, `r_0507`) |
| `glycine_nitrogen` | Enables the three reactions of the glycine cleavage system for growth on glycine as the nitrogen source |
| `carnitine` | Opens the carnitine O-acetyltransferase reaction (`r_0252`) and the carnitine exchange (`r_1545`) |

Each file starts with a comment that cites the literature for its settings. The steps that a file can contain are applied in a fixed order: amino acid ratio, reset of exchange reactions, cofactor pseudoreaction, biomass stoichiometry, then bounds. An invalid value or an identifier that is not in the model raises an error before the model changes.

[Getting started](../guide/getting-started.md) shows an environment in use.

## Validation

The model is compared with experimental data on every pull request that changes the model, the physiology data or the Python package. The workflow `model-qc.yml` measures the pull request branch and the branch that it targets in the same run, and reports the difference in one comment on the pull request. A pull request fails when the model cannot grow, or when the model file is malformed or disagrees with the annotation tables. The comparisons with experimental data below are reported for review and never fail a pull request.

| Check | Data | Reports |
| --- | --- | --- |
| Growth prediction | Chemostat growth rates under four conditions (nitrogen-limited and carbon-limited, aerobic and anaerobic), Tobias 2013 | Coefficient of determination |
| Gene essentiality | Essential and viable genes of the Stanford yeast deletion collection | Accuracy and the counts of true and false predictions |
| Anaerobic fluxes | Fermentation products and intracellular fluxes of anaerobic cultures | Fold errors and relative error of exchange rates |
| MEMOTE | The MEMOTE test suite | Score |
| Annotation | MetaNetX reference tables | Wrong, missing and outdated identifiers |

The results of the latest release are in `data/testResults` of the repository, where the README describes each metric, and the [MEMOTE report](https://sysbiochalmers.github.io/yeast-GEM/release_report.html) of the latest release is on GitHub Pages.

The checks are available as functions in both languages: `growth`, `essentialGenes` and `anaerobic_flux_predictions` in MATLAB, and `yeastgem.model_tests` in Python.

```{toctree}
:hidden:

content
files
releases
```
