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

The numbers of reactions, metabolites and genes are in the {repo}`model QC summary <data/testResults/model_qc_summary.md>`, and the validation results are described under [Validation](#validation).

## Pages

- [Model content](content.md): identifiers and how to find them, compartments, and the growth, biomass and blocked reactions.
- [Files and formats](files.md): the YAML source, the annotation tables and the exported formats.
- [Releases and versions](releases.md): versioning, archiving, release notes and citation.

## Environments

By default, the model is constrained to represent growth in a minimal defined medium with glucose, see `minimal_Y6` below. To constrain the model in agreement with other environmental conditions, a collection of YAML files in {repodir}`data/conditions <data/conditions>` defines what changes are applied to the model. `applyYeastCondition` (MATLAB) and `yeastgem.conditions.apply` (Python) apply these environment files to the model, and both languages apply identical constraints.

| Environment | Use when | Effect |
| --- | --- | --- |
| {repo}`minimal_Y6 <data/conditions/minimal_Y6.yml>` | The default case: aerobic growth on glucose in a defined medium. | Opens the uptake of the components of the minimal medium of Heavner and Price (2015) and of trace elements, limits glucose uptake to 1 mmol/gDW/h, and closes all other uptake. `saveYeastYaml` applies it. |
| {repo}`anaerobic <data/conditions/anaerobic.yml>` | The culture has no oxygen. | Closes oxygen uptake, opens the uptake of sterols, unsaturated fatty acids and three vitamins (nicotinate, pantothenate and thiamine), blocks the reactions of MDH2 and IDP2, removes heme a from the biomass and adds an FADH2 term. The glucose uptake limit does not change. |
| {repo}`nitrogen_limitation <data/conditions/nitrogen_limitation.yml>` | Growth is limited by nitrogen, where glutamate synthase and glycine cleavage are expressed. | Opens the reactions of these enzymes. The medium does not change, so the limit on ammonium uptake (`r_1654`) is set separately. |
| {repo}`glycine_nitrogen <data/conditions/glycine_nitrogen.yml>` | Glycine is the only nitrogen source. | Opens the reactions of glycine cleavage. The medium does not change, so ammonium uptake (`r_1654`) is closed and glycine uptake (`r_1810`) is opened separately. |
| {repo}`carnitine <data/conditions/carnitine.yml>` | The growth medium contains carnitine, as a supplement or in complex components such as yeast extract or peptone. | Opens carnitine uptake and the cytosolic carnitine O-acetyltransferase |

Each file lists the reactions that it changes and starts with a comment that cites the literature for its settings. The steps that a file can contain are applied in a fixed order: reset of exchange reactions, cofactor pseudoreaction, biomass stoichiometry, then bounds. An invalid value or an identifier that is not in the model raises an error before the model changes.

The amino acid composition of the protein is not part of an environment. `changeAminoAcidRatio` (MATLAB) and `yeastgem.conditions.change_amino_acid_ratio` (Python) set the aerobic or the anaerobic composition.

A file can also be applied to a model that was read from SBML, with `applyCondition` of RAVEN or `raven_toolbox.conditions.apply_condition`. The file and the model have to be from the same release.

[Getting started](../guide/getting-started.md) shows an environment in use.

## Validation

The model is compared with experimental data on every pull request that changes the model, the physiology data or the Python package. The workflow `model-qc.yml` measures the pull request branch and the branch that it targets in the same run, and reports the difference in one comment on the pull request. A pull request fails when the model cannot grow, or when the model file is malformed or disagrees with the annotation tables. The comparisons with experimental data below are reported for review and never fail a pull request. For a pull request from a fork, no comment is posted, and the results are in the workflow run.

| Check | Data | Reports |
| --- | --- | --- |
| Growth prediction | Chemostat growth rates under four conditions (nitrogen-limited and carbon-limited, aerobic and anaerobic), Tobias 2013 | Coefficient of determination, {repo}`results <data/testResults/growth.md>` |
| Gene essentiality | Essential and viable genes of the Stanford yeast deletion collection | Share of the essential genes that the model finds, share of the viable genes that it keeps viable, and the genes that it gets wrong, {repo}`results <data/testResults/essentialGenes.md>` |
| Anaerobic fluxes | Intracellular fluxes of anaerobic cultures and the rates of the fermentation products | Median fold error of the fluxes, and relative error of the product rates, {repo}`results <data/testResults/anaerobic_flux_predictions.md>` |
| MEMOTE | The MEMOTE test suite | Score, {repo}`results <data/testResults/memote_score.md>` |
| Annotation | MetaNetX reference tables | Wrong, missing and outdated identifiers, {repo}`results <data/testResults/annotation_report.md>` |

The results are in {repodir}`data/testResults <data/testResults>` of the repository, where the README describes each metric. The [MEMOTE report](https://sysbiochalmers.github.io/yeast-GEM/release_report.html) of the latest release is on GitHub Pages.

### Growth

Each marker is one chemostat condition. A marker on the dashed line is a growth rate that the model predicts exactly.

![Predicted against measured growth rates](/_static/validation/growth.png)

### Gene essentiality

The matrix compares the model with the deletion collection. A row is what the collection found, a column is what the model predicts, and the percentage is the share of the row. The model is correct for the cells on the diagonal. The model is simulated on a synthetic complete medium, while the collection was screened on a complex medium, so part of the differences can come from the medium. The accuracy over all genes is high because most genes are viable, so the share of essential genes that the model finds is the number to read.

![Gene essentiality of the model against the deletion collection](/_static/validation/essentialGenes.png)

### Anaerobic fluxes

Each marker is a measured flux of an anaerobic culture against the flux that the model predicts at the same glucose uptake rate, scaled to the glucose uptake. Both axes are logarithmic, and the grey band marks predictions within a factor of two of the measurement. Open markers at the lower edge are measured fluxes for which the model predicts none.

![Predicted against measured anaerobic fluxes](/_static/validation/anaerobic_flux_predictions.png)

The product rates compare the predicted rate of growth and of each fermentation product with the measured rate, which is set to 1.

![Predicted against measured anaerobic product rates](/_static/validation/anaerobic_products.png)

The checks are available as functions in both languages: `growth`, `essentialGenes` and `anaerobic_flux_predictions` in MATLAB, and `yeastgem.model_tests` in Python.

## What the model does not cover

| Question | What the model gives |
| --- | --- |
| What is the maximum growth rate? | The growth rate follows from the uptake rates that are set. The model has no kinetic limit on uptake or growth. |
| At which growth rate does ethanol formation start? | The model needs an added constraint to form ethanol under aerobic conditions, for example a measured oxygen uptake, see [Use measured rates](../guide/simulating.md#use-measured-rates), or enzyme constraints, see [ecYeastGEM](../ecosystem.md#ecyeastgem). |
| What are the metabolite concentrations, and how are genes regulated? | Concentrations and regulation are not part of the model. An [environment](#environments) opens or blocks the reactions of a few regulated enzymes. |
| Is a gene essential? | A prediction for one medium. The model keeps many essential genes viable, see [Gene essentiality](#gene-essentiality). |
| Does the model describe other strains? | The genes and reactions are those of S288C. The auxotrophies and other mutations of a laboratory strain are set by the user, see [Simulate a laboratory strain](../guide/simulating.md#simulate-a-laboratory-strain). |

```{toctree}
:hidden:

content
files
releases
```
