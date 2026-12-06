"""yeast-GEM model-validation tests — Python counterparts of `code/modelTests/`.

These are *integration* tests against experimental data (the release
build's test gate -- see ``code/python/release/increase_version.py`` --
plus standalone benchmarks):

* :mod:`growth` — chemostat growth across 4 conditions vs Tobias 2013.
* :mod:`essential_genes` — single-gene-knockout vs Stanford KO collection.
* :mod:`anaerobic_deletions` — anaerobic growth of deletion strains vs the
  literature (``data/essentialGenes/anaerobic_deletion_phenotypes.tsv``).
* :mod:`anaerobic_flux` — anaerobic intracellular flux vs Jouhten 2008
  + Frick & Wittmann 2005.
* :mod:`plot_anaerobic` — relative fermentation product bar plot.
* :mod:`find_duplicated_rxns` — print duplicate stoichiometry pairs.

They reuse the yeast-specific bits from :mod:`yeastgem.conditions` and
:mod:`yeastgem.biomass`, and delegate generic FBA / deletion / duplicate
detection to cobrapy / raven-toolbox.
"""
from yeastgem.model_tests.anaerobic_deletions import AnaerobicDeletionResult, anaerobic_deletions
from yeastgem.model_tests.anaerobic_flux import anaerobic_flux_predictions
from yeastgem.model_tests.essential_genes import EssentialGeneResult, essential_genes
from yeastgem.model_tests.find_duplicated_rxns import find_duplicated_rxns
from yeastgem.model_tests.growth import growth
from yeastgem.model_tests.plot_anaerobic import plot_anaerobic

__all__ = [
    "AnaerobicDeletionResult",
    "EssentialGeneResult",
    "anaerobic_deletions",
    "anaerobic_flux_predictions",
    "essential_genes",
    "find_duplicated_rxns",
    "growth",
    "plot_anaerobic",
]
