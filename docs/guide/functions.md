# Functions

<!-- docs-site: concept-page -->

The repository provides MATLAB functions in `code` and a Python package, `yeastgem`, in `code/python`. Both read the same data files, so a function pair gives the same result. Functions that RAVEN or raven-toolbox implement take the identifiers of yeast-GEM from `data/yeastgem/config.yml`: MATLAB reads it with `yeastConfig`, and Python with `yeastgem.config.load_config`.

## Loading, saving and environments

| Purpose | MATLAB | Python |
| --- | --- | --- |
| Load the model and merge the annotation tables | `loadYeastYaml` | `yeastgem.io.load_yeast_yaml` |
| Save the model to `model/yeast-GEM.yml`, after checks of growth and the format | `saveYeastYaml` | `yeastgem.io.save_yeast_yaml` |
| Write a local `.xml`, `.txt`, `.xlsx` or `.mat` build | `saveYeastYaml` with its `formats` input | `yeastgem.io.commit_yeast_model` |
| Apply an [environment](../model/index.md#environments) | `applyYeastCondition` | `yeastgem.conditions.apply` |
| Merge the annotation tables into a model, or derive the tables from it | `annotateGEM`, `deriveAnnotationTsvs` | `yeastgem.annotate.annotate_gem`, `yeastgem.annotate.derive_annotation_tsvs` |
| Load or save the free energy estimates | `loadDeltaG`, `saveDeltaG` (RAVEN) | `yeastgem.missing_fields.load_delta_g`, `yeastgem.missing_fields.save_delta_g` |

## Biomass and maintenance

The biomass functions identify the pseudoreactions and the components of the biomass by the names in `data/yeastgem/config.yml`.

| Purpose | MATLAB (RAVEN) | Python |
| --- | --- | --- |
| Mass fractions of the biomass components | `getBiomassFractions` | `yeastgem.biomass.sum_biomass` |
| Change the fraction of one component, balanced by another | `scaleBiomassFraction` | `yeastgem.biomass.scale_biomass` |
| Multiply the stoichiometry of one pseudoreaction | `scaleBiomassPseudoreaction` | `yeastgem.biomass.rescale_pseudoreaction` |
| Set the growth-associated maintenance (GAM) and the non-growth-associated maintenance (NGAM) | `setGAM` | `yeastgem.biomass.set_gam` |
| Change the amino acid composition of the protein pseudoreaction | `changeAminoAcidRatio` | `yeastgem.biomass.change_amino_acid_ratio` |
| Calculate the degree of reduction of the biomass from the exchange fluxes | | `yeastgem.biomass.degree_of_reduction` |

In MATLAB the first four functions of the table are called as, for example, `getBiomassFractions(model, yeastConfig())`.

## Curation and checks

| Purpose | MATLAB | Python |
| --- | --- | --- |
| Add or update metabolites, reactions and genes from tables | `curateModelFromTables` (RAVEN), with `'metPrefix','s_','rxnPrefix','r_'` | `yeastgem.curation.curate_mets_rxns_genes`, `yeastgem.curation.curate_mets_rxns_genes_from_tsv` |
| Assign SBO terms | `assignSBOterms` (RAVEN) | `yeastgem.missing_fields.add_sbo_terms` |
| Find duplicated reactions | `findDuplicateRxns` (RAVEN) | `yeastgem.model_tests.find_duplicated_rxns` |
| Compare growth with the chemostat data | `growth` | `yeastgem.model_tests.growth` |
| Predict the essential genes | `essentialGenes` | `yeastgem.model_tests.essential_genes` |
| Predict the fluxes under anaerobic growth | `anaerobic_flux_predictions`, `plotAnaerobic` | `yeastgem.model_tests.anaerobic_flux_predictions`, `yeastgem.model_tests.plot_anaerobic` |

The results of the tests are described under [Validation](../model/index.md#validation).

## Deprecated functions

The functions in `code/deprecated` are wrappers around the functions of RAVEN. They give a warning that names the replacement, and they will be removed in a future version of yeast-GEM. The folder is not on the path that `setupYeastGEM` sets.

| Deprecated | Replacement |
| --- | --- |
| `sumBioMass` | `getBiomassFractions` |
| `scaleBioMass` | `scaleBiomassFraction` |
| `rescalePseudoReaction` | `scaleBiomassPseudoreaction` |
| `changeGAM` | `setGAM` |
| `addSBOterms` | `assignSBOterms` |
| `findDuplicatedRxns` | `findDuplicateRxns` |
| `saveYeastModel` | `saveYeastYaml` |
| `loadYeastModel` | `loadYeastYaml` |
| `minimal_Y6` | `applyYeastCondition` with the environment `minimal_Y6` |

The README of `code/deprecated` gives the changes in the inputs and outputs of each replacement.

## See also

- [Getting started](getting-started.md) for loading and simulating the model.
- [Curating the model](curating.md) for the sequence of a change.
