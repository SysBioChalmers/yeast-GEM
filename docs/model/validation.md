# Validation

<!-- docs-site: concept-page -->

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
