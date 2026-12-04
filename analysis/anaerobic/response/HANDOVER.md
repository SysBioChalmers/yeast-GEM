# Handover: anaerobic revision analyses

State of 2026-12-01. This branch holds the simulations for the reviewer comments on the yeast-GEM anaerobic manuscript, rerun on the model of the paper. The letter and the manuscript edits in this folder still carry the numbers of an earlier model and need updating (see below).

## The model

yeast-GEM 9.1.3 is develop with #423 (thiamine HMP-P synthase, anaerobic thiamine uptake, fumarate reductases) and with the proton symporters as in 9.0.2 except the pyrophosphate symporter `r_4460`, which stays import-only (#434, PR #435). #426 (TYR1 cofactor, carnitine and spermidine gene rules) is not part of the model. GAM 55.3 and NGAM 0.7 apply to all conditions and `applyEnvironment(model,'anaerobic')` does not change them. The amino-acid composition of protein is the aerobic one in all conditions.

## What is in the branch

- `results/` of each comment folder, `paper_figures/results/figures` and `paper_figures/results/supplementary` now hold the results on this model: the 2×2 of model version and constraints, the undone constraints and their pairs, the curation replay (37 models, 200 pairs), FVA, 164 sampling chains, the deletion panels, the essentiality screens, the proton budget, the Gcy1 thermodynamics.
- `paper_figures/results/figures`: `figAttribution`, `figCategories`, `figDeletions`, `figR1_sampling`, `figR2_knockouts`.
- Code changes: section 2 of the curation replay is only `r_4460` import-only, the TYR1 group is gone, `combine_ablation.py` joins only files with a numeric index.

## Results

- Growth R² 0.902 and 13C flux error 0.307 for 9.1.3 with the updated constraints, against 0.79 and 0.40 (9.1.3, original constraints), 0.85 and 0.53 (9.0.2, updated), 0.67 and 0.47 (9.0.2, original). Glycerol 4.35 against 4.5 ± 0.4 measured.
- The growth predictions come from using the general maintenance values instead of the condition-specific ones of the original function (C-limited anaerobic error 0.057 against 0.281).
- Glycerol needs the mitochondrial and nitrogen sections together with the reaction directions and cofactors; neither gives glycerol alone.
- `r_4460` import-only decides the 13C agreement: without it the flux error is 0.77. The other 89 symporters change it by 0.007 or less each.
- The allowed glycine export no longer matters (glycerol 4.35 and growth R² 0.90 without it). It mattered when all symporters were import-only.
- The changes after 9.1.0 (thiamine, fumarate reductases, acetate transport, ribonucleotide reductase) change no prediction. Essential genes: 193 aerobic minimal, 157 anaerobic minimal, 79 aerobic complete, 67 anaerobic complete.
- Of 190 pairs of curation sections, 8 interact by more than 0.5 in glycerol (largest Gcy1 with Glt1, 2.05).
- Pyruvate: making `r_1254` reversible, or adding a pyruvate export, changes none of the benchmark metrics.
- Deletion strains, growth: 12 of 22 distinct statements are predicted correctly. The failures are `gpd1 gpd2` (predicted impaired, measured no growth; the model uses propanol and glycine export as NADH sinks, closing both gives no growth), `osm1`, the `ald6 ald4 ald5` triple mutant and part of the `gpd2` statements. `frd1 osm1` is lethal because the biomass FADH2 term has one consumer, the soluble fumarate reductase.

## To do

1. Update `RESPONSE_LETTER.md`, `MANUSCRIPT_EDITS.md`, `OPEN_DECISIONS.md` and the folder READMEs for the numbers above. The text still says that the glycine export is needed, that 9 of 136 pairs interact, and counts 18 of 28 growth statements.
2. `r2_major1_deletions/deletion_comparison.py` counts a statement once for each measured quantity it is attached to (28 rows, 18 correct). Count distinct statements (22, 12 correct) and regenerate Supplementary Table S11 and `figDeletions`.
3. Supplementary Table S12 (CRPS by data set) is not built.
4. Unverified statements are listed in `OPEN_DECISIONS.md`.
5. Decisions for the co-authors: FADH2 in the biomass 0.019 or 0.08, the biomass NADPH term, the Mdh1 restriction, naming 9.1.3, the `gpd`, `osm1` and `ald` disagreements as limitations.

## Rules

Ask before opening a pull request or pushing to a shared branch. No AI attribution in commits or texts. The run order and the setup are in `../README.md`.
