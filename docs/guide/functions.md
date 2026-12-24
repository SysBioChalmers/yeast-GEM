# Functions

<!-- docs-site: concept-page -->

The repository provides MATLAB functions in `code` and a Python package, `yeastgem`, in `code/python`. Both read the same data files, so a function pair gives the same result. Functions that RAVEN (MATLAB) or raven-toolbox (Python) implement are used directly, with the identifiers of yeast-GEM from `data/yeastgem/config.yml`; `yeastgem` has functions only for what is specific to yeast-GEM. [Find a function](https://raven-docs.readthedocs.io/en/latest/find-a-function.html) in the RAVEN documentation describes the functions of RAVEN and raven-toolbox.

## Loading, saving and environments

| Purpose | MATLAB | Python |
| --- | --- | --- |
| Load the model and merge the annotation tables | `loadYeastYaml` | `yeastgem.io.load_yeast_yaml` |
| Save the model to `model/yeast-GEM.yml` after checks of growth, and with `formats` write a local `.xml`, `.txt`, `.xlsx` or `.mat` build | `saveYeastYaml` | `yeastgem.io.save_yeast_yaml` |
| Apply an [environment](../model/index.md#environments) | `applyYeastCondition` | `yeastgem.conditions.apply` |
| Merge the annotation tables into a model, or derive the tables from it | `annotateGEM`, `deriveAnnotationTsvs` | `yeastgem.annotate.annotate_gem`, `yeastgem.annotate.derive_annotation_tsvs` |
| Load or save the free energy estimates | `loadDeltaG`, `saveDeltaG` (RAVEN) | `load_delta_g`, `save_delta_g` (raven-toolbox) |

## Biomass and maintenance

The functions of RAVEN and raven-toolbox take the identifiers and layout of the biomass from `data/yeastgem/config.yml`. In MATLAB, `yeastConfig` returns them, as in `getBiomassFractions(model, yeastConfig())`. In Python, `yeastgem.biomass.yeast_biomass_config` returns the biomass configuration, as in `sum_biomass(model, yeast_biomass_config())`.

| Purpose | MATLAB (RAVEN) | Python (raven-toolbox) |
| --- | --- | --- |
| Mass fractions of the biomass components | `getBiomassFractions` | `sum_biomass` |
| Change the fraction of one component, balanced by another | `scaleBiomassFraction` | `scale_biomass` |
| Multiply the stoichiometry of one pseudoreaction | `scaleBiomassPseudoreaction` | `rescale_pseudoreaction` |
| Set the growth-associated maintenance (GAM) and the non-growth-associated maintenance (NGAM) | `setGAM` | `set_gam` |

The Python functions are in `raven_toolbox.biomass`. Two functions belong to yeast-GEM:

| Purpose | MATLAB | Python |
| --- | --- | --- |
| Change the amino acid composition of the protein pseudoreaction | `changeAminoAcidRatio` | `yeastgem.conditions.change_amino_acid_ratio` |
| Calculate the degree of reduction of the biomass from the exchange fluxes | | `yeastgem.biomass.degree_of_reduction` |

## Curation and checks

| Purpose | MATLAB | Python |
| --- | --- | --- |
| Add or update metabolites, reactions and genes from tables | `curateModelFromTables` (RAVEN), with `'metPrefix','s_','rxnPrefix','r_'` | `batch_curate`, `batch_curate_from_tsv` (`raven_toolbox.curation`), with `met_id_prefix="s_"`, `rxn_id_prefix="r_"` |
| Assign SBO terms | `assignSBOterms` (RAVEN) | `add_sbo_terms` (raven-toolbox) |
| Find duplicated reactions | `findDuplicateRxns` (RAVEN) | `find_duplicate_reactions` (`raven_toolbox.manipulation`) |
| Compare two models | | `diff_models` (`raven_toolbox.comparison`) |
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
