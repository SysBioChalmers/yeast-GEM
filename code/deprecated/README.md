## Deprecated functions

The functions in this folder are thin wrappers around functions that now live in
[RAVEN](https://github.com/SysBioChalmers/RAVEN) (and, for Python, in raven-toolbox). They are kept
so that existing scripts keep working, but **they will be removed in a future version of yeast-GEM**.
Each wrapper gives a warning, once per MATLAB session, that names its replacement. The warning does not depend on RAVEN, so it is also shown when RAVEN is not installed.

| Deprecated function | Use instead |
|---|---|
| `sumBioMass` | `getBiomassFractions(model,yeastBiomassConfig())`. The fractions are no longer displayed. |
| `scaleBioMass` | `scaleBiomassFraction(model,yeastBiomassConfig(),component,newValue,'balanceOut',balanceOut)`. The component `lipid` is called `lipid_backbone`, and the composition is no longer displayed. |
| `rescalePseudoReaction` | `scaleBiomassPseudoreaction(model,yeastBiomassConfig(),component,factor)`. The component `lipid` is called `lipid_backbone`. |
| `changeGAM` | `setGAM(model,GAM,cfg.biomass_rxn,cfg.gam_cofactors)`, with `'ngamRxn'` and `'ngamValue'` for NGAM |
| `addSBOterms` | `assignSBOterms(model)`. The old function gave the pseudoreaction terms to the last reaction only (a typo), `assignSBOterms` gives them to every reaction. |
| `findDuplicatedRxns` | `findDuplicateRxns(model)`. The wrapper returns the pairs and no longer prints them. |
| `applyEnvironment` | `applyYeastCondition(model,environment)` |

`loadDeltaG` and `saveDeltaG` have been removed from yeast-GEM. RAVEN now has functions with the same names, which are
tab-delimited by default and take the files as arguments, so a call without files does nothing:

```matlab
model = loadDeltaG(model,'metFile','data/databases/model_metDeltaG.tsv','rxnFile','data/databases/model_rxnDeltaG.tsv');
saveDeltaG(model,'metFile','data/databases/model_metDeltaG.tsv','rxnFile','data/databases/model_rxnDeltaG.tsv');
```

`yeastBiomassConfig` (in `code/`) builds the `cfg` structure that the RAVEN biomass functions take,
from `data/yeastgem/ids.yml`.

Older scripts that were superseded without a replacement are in `code/.deprecated`.
