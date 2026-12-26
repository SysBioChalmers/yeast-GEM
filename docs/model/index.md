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

By default, the model is constrained to represent growth in a minimal defined medium with glucose, see `minimal_Y6` below. To constrain the model in agreement with other environmental conditions, a collection of YAML files in {repodir}`data/conditions <data/conditions>` defines what changes are applied to the model. `applyYeastCondition` (MATLAB) and `yeastgem.conditions.apply` (Python) apply these environment files to the model, and both languages apply identical constraints.

| Environment | Use when | Effect |
| --- | --- | --- |
| {repo}`minimal_Y6 <data/conditions/minimal_Y6.yml>` | The default case: aerobic growth on glucose in a defined medium. | The glucose minimal medium of Heavner and Price (2015), with ammonium, glucose (uptake limited to 1 mmol/gDW/h), oxygen, phosphate and sulphate. Trace elements (iron, chloride, manganese, zinc, magnesium, copper, calcium, sodium and potassium) are added to it. It closes the uptake of all other exchange reactions, and blocks bicarbonate and the lipid backbone and chain exchanges. It is the canonical medium that `saveYeastYaml` applies. |
| {repo}`anaerobic <data/conditions/anaerobic.yml>` | The culture has no oxygen. The medium then has to supply sterols and unsaturated fatty acids. | Blocks oxygen uptake, opens the uptake of sterols, fatty acids, nicotinate, pantothenate and thiamine, blocks MDH2 and IDP2, and changes the amino acid ratio and the biomass cofactors (heme a is removed, and an FADH2 term is added to the biomass reaction) |
| {repo}`nitrogen_limitation <data/conditions/nitrogen_limitation.yml>` | Growth is limited by nitrogen, where glutamate synthase and glycine cleavage are expressed. | Enables glutamate synthase (`r_0472`) and two reactions of the glycine cleavage system (`r_0501`, `r_0507`) |
| {repo}`glycine_nitrogen <data/conditions/glycine_nitrogen.yml>` | Glycine is the only nitrogen source. | Enables the three reactions of the glycine cleavage system for growth on glycine as the nitrogen source |
| {repo}`carnitine <data/conditions/carnitine.yml>` | The growth medium contains carnitine, as a supplement or in complex components such as yeast extract or peptone. | Opens the carnitine O-acetyltransferase reaction (`r_0252`) and the carnitine exchange (`r_1545`) |

Each file starts with a comment that cites the literature for its settings. The steps that a file can contain are applied in a fixed order: amino acid ratio, reset of exchange reactions, cofactor pseudoreaction, biomass stoichiometry, then bounds. An invalid value or an identifier that is not in the model raises an error before the model changes.

[Getting started](../guide/getting-started.md) shows an environment in use.

## Validation

The model is compared with experimental data on every pull request that changes the model, the physiology data or the Python package. The workflow `model-qc.yml` measures the pull request branch and the branch that it targets in the same run, and reports the difference in one comment on the pull request. A pull request fails when the model cannot grow, or when the model file is malformed or disagrees with the annotation tables. The comparisons with experimental data below are reported for review and never fail a pull request.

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

The matrix compares the model with the deletion collection. A row is what the collection found, a column is what the model predicts, and the percentage is the share of the row. The model is correct for the cells on the diagonal. The accuracy over all genes is high because most genes are viable, so the share of essential genes that the model finds is the number to read.

![Gene essentiality of the model against the deletion collection](/_static/validation/essentialGenes.png)

### Anaerobic fluxes

Each marker is a measured flux of an anaerobic culture against the flux that the model predicts at the same glucose uptake rate, scaled to the glucose uptake. Both axes are logarithmic, and the grey band marks predictions within a factor of two of the measurement. Open markers at the lower edge are measured fluxes for which the model predicts none.

![Predicted against measured anaerobic fluxes](/_static/validation/anaerobic_flux_predictions.png)

The product rates compare the predicted rate of growth and of each fermentation product with the measured rate, which is set to 1.

![Predicted against measured anaerobic product rates](/_static/validation/anaerobic_products.png)

The checks are available as functions in both languages: `growth`, `essentialGenes` and `anaerobic_flux_predictions` in MATLAB, and `yeastgem.model_tests` in Python.

```{toctree}
:hidden:

content
files
releases
```
