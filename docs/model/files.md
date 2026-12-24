# Files and formats

<!-- docs-site: concept-page -->

The `model` folder of the repository holds the model and its annotation.

| File | Content |
| --- | --- |
| `yeast-GEM.yml` | The model in RAVEN YAML format: reactions, metabolites, genes, stoichiometry, bounds, gene-reaction rules, subsystems, SBO terms and confidence scores. It is the file that curation edits. |
| `reactions.tsv`, `metabolites.tsv`, `genes.tsv` | Cross-references to BiGG, ChEBI, KEGG, MetaNetX, EC numbers, SMILES and UniProt, one row per entity, with multiple values joined by `;` |
| `dependencies.txt` | The versions of the software that produced the files |
| `yeast-GEM.xml`, `yeast-GEM.txt` | SBML Level 3 Version 1 with the FBC package, and a text listing |
| `yeast-GEM.xlsx`, `yeast-GEM.mat` | Excel and MATLAB formats |

The exported formats are tracked on the `main` branch, and are in the source archive of each release. The `develop` branch holds the YAML file and the tables only, and `model/README.md` in the repository describes the columns.

## Loading

`loadYeastYaml` (MATLAB) and `load_yeast_yaml` (Python), which are provided with yeast-GEM, read the YAML file and merge the annotation tables into the model, so the loaded model carries the complete annotation. A generic SBML reader such as `importModel`, `readCbModel` or `cobra.io.read_sbml_model` can read the exported XML file.

## Free energy estimates

Estimates of Gibbs free energy are in `data/databases/model_rxnDeltaG.tsv` and `model_metDeltaG.tsv`. They are group-contribution estimates and are not part of the YAML file. The functions `loadDeltaG` (RAVEN) and `load_delta_g` (raven-toolbox) add them to a loaded model. The value 10000000 marks an entity without an estimate. The functions load it as a number, so remove these entities before a calculation.

## Other data

| Folder | Content |
| --- | --- |
| `data/conditions` | The [environment](index.md#environments) files |
| `data/physiology` | Measured growth, flux and biomass composition data used for validation and for biomass settings |
| `data/essentialGenes` | Lists of essential and verified genes from the yeast deletion collection |
| `data/databases` | Database dictionaries and the free energy tables |
| `data/testResults` | Results of the quality checks and the validation |
| `data/deprecatedIdentifiers` | Retired reaction and metabolite identifiers since release 8.0.0, with the reason and the replacement |
| `data/annotation` | Report on the consistency of the cross-references |
| `data/modelCuration` | Data files of past curation scripts |
| `data/yeastgem` | `config.yml`, the identifiers and layouts of the biomass, GAM and NGAM that the functions read |

## Code

The `code` folder holds the MATLAB functions, in the folders `code/modelCuration`, `code/modelTests`, `code/missingFields` and `code/otherChanges`, and the Python package `yeastgem` in `code/python`. The folder `code/deprecated` holds wrappers that will be removed in a future version. The functions are listed in [Functions](../guide/functions.md).
