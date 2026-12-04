# Open decisions and unchecked statements

## Decisions for the co-authors

| # | Decision | Options and numbers (9.1.3, updated constraints) |
| --- | --- | --- |
| 1 | NADPH term in the biomass reaction (degree of reduction 4.37 per C-mol) | Keep it, with a justification, or remove it (degree of reduction 4.22, experimental 4.2). Removing it changes glycerol from 4.35 to 4.37 and the 13C error from 0.31 to 0.28; the letter reports the effect and does not say the term was removed. `MANUSCRIPT_EDITS.md`, l.223-234, options A and B |
| 2 | FADH2 production in the biomass reaction | 0.019 mmol/gDW (upper limit from the cysteine content) or 0.08 (fitted to the succinate production; the value of the model). Without the term glycerol is 4.36 and the 13C error 0.32. `MANUSCRIPT_EDITS.md`, l.196-201, options A and B |
| 3 | Restriction of Mdh1 to the oxidative direction | The letter says it was removed for lack of evidence. Restoring it changes glycerol by +0.13 and the 13C error from 0.31 to 0.36 |
| 4 | Definition of the original constraints on 9.1.3 | The original constraints give no growth on 9.1.3, because #423 blocks the oxygen-dependent HMP-P synthase and only the updated constraints provide thiamine. The 2×2 therefore uses the original constraints plus thiamine uptake. Alternative: use the released 9.1.0 for that cell |
| 5 | gpd1 gpd2, gpd2, osm1 and ald6 ald4 ald5 | No curation is proposed: each route the model uses is a real reaction, and no solid evidence supports a reaction change. The letter reports them as limitations and states that the explanation (regulation, enzyme capacity) is not tested |
| 6 | Release naming | The model of the analyses is called 9.1.3: develop with #423, and the proton symporters as in 9.0.2 except `r_4460`, which is import-only (#434, PR #435); #426 is not included. The model file reports its version as `yeastGEM_v9.1.1`. The letter and manuscript edits use the name 9.1.3 |
| 7 | Glycolysis and proton load (R2 major 3) | The reviewer asks whether glycolysis acidifies the cell. The letter answers only through the ammonium proton and the undetermined ATPase flux, because the statement that glycolysis and fermentation are proton-neutral is not checked (below). Add a sentence once it is checked, or leave the question without a direct answer |
| 8 | TYR1 cofactor (`r_0939`) | The model uses NAD (set in `v9_1_0.m` l.210-213). This is supported: purified yeast Tyr1 prefers NAD+, with NADP+ at about 40% of the rate (Lopez-Nieves et al. 2019, [doi:10.1016/j.abb.2019.02.005](https://doi.org/10.1016/j.abb.2019.02.005), Results 3.1; `anaerobic-study/DECISIONS_DOSSIER.md` 5a). The script comment ("should be NADP"), the reaction name "prephenate dehydrogenase (NADP)" and EC 1.3.1.13 contradict the NAD form; #426 is not part of the paper model. Without the 9.1.0 change glycerol is 4.32 instead of 4.35. The draft text (after l.252) describes the NAD form; Table S1 should give NAD |
| 10 | Origin of the amino-acid composition | `aminoAcid_Bjorkeroth2020.tsv` cites Björkeroth et al. 2020 ([doi:10.1073/pnas.1921890117](https://doi.org/10.1073/pnas.1921890117)). The paper reports absolute proteomics of batch cultures of CEN.PK113-7D, aerobic and anaerobic, in minimal and amino-acid supplemented medium, and the uptake of supplemented amino acids; it reports no amino-acid analysis of hydrolysed protein. The file gives Asn and Gln apart from Asp and Glu and 0.9 mol% Cys, which acid hydrolysis cannot give, so the values are most likely computed from the proteome abundances and the protein sequences (inference). Which medium was used and how the file was computed is not recorded in the repository (the `data/physiology` README has no entry for it). The manuscript should describe the values as derived from proteome data, once the derivation is confirmed. The anaerobic environment no longer applies the anaerobic column, so the analyses need to be rerun (glycerol 4.36 instead of 4.35 with the GAM of the manuscript) |
| 9 | GAM and NGAM of the paper model | The analysis branch contains #433 (GAM 39 and NGAM 0.75 aerobic, 50 and 1.0 anaerobic, fitted to chemostats and retentostats). The manuscript, the letter (R1 major 4) and all analyses use GAM 55.3 and NGAM 0.7 for all conditions. Either leave #433 out of the paper model, or rerun the analyses and rewrite the maintenance passages |

## Statements that are not yet checked

| Statement | Where | Status |
| --- | --- | --- |
| Growth class correct for 12 of 22 observations | Letter R2 major 1; manuscript, deletion strains | Count of distinct statements from the handover note; `r2_major1_deletions/deletion_comparison.py` still counts 28 rows (18 correct), and Table S11 and `figDeletions` are not regenerated |
| Origin of NGAM 0.7 and release 8.3.1 for the GAM fit | Manuscript, l.103-116 | The model files have GAM 55.3 and NGAM 0.7 in every release from v8.5.0 to 9.1.1 (earlier ones not read); `fitGAM.m` fits GAM to the data of van Hoek 1998 and not NGAM. The letter does not name the release |
| Anaerobic function of 9.0.2 | R1 major 4 | The override (GAM 30.49, NGAM 0, protein 0.461) was read in v8.7.1 and v9.0.0; 9.0.2 is assumed to be the same |
| Origin of the original values GAM 30.49 and NGAM 0 | R1 major 4 | The code cites Nissen et al. 1997 and Jouhten et al. 2012; the papers were not read for this |
| Glycolysis and alcoholic fermentation are proton-neutral; the proton of ammonium is released on assimilation | Manuscript, l.211-221 | `../r2_major3_protons/results/protonBudget.txt` groups glycolysis and pyruvate metabolism at -24.3 mmol H+/gDW/h in its pFBA solution (in which the H+-ATPase carries no flux), so the budget does not show the sentence directly |
| Mdh2 abundance ratio | Table 1, Supplementary Table SX | SX says 260-fold, the note on Table 1 gives 269 (350/1.3); the letter gives no number |
| Proton symporters other than `r_4460` change the 13C error by 0.007 or less each | Manuscript, attribution paragraph | From the handover note; the per-symporter results are not in the summary tables of this folder |
| Largest projected internal flux 43 mmol/gDW/h; same quantiles with internal bounds ±100 and ±400 | Methods, sampling | Measured in an earlier run; not repeated |
| Software versions in the Methods (RAVEN 2.11.1, MATLAB 2026a, Gurobi 13.0.2) | Methods | These analyses used RAVEN 3.0.0-rc1, MATLAB 2024b and Gurobi 13.0.1 |

## Not in the material

- Supplementary Table S12 (CRPS by data set).
- Supplementary Table S1 (summary of changes) was not available; it was not checked that it lists every change of `v9_1_0.m`, #389, #423 and #435. The new passages in `MANUSCRIPT_EDITS.md` (section "Curations not yet described in the text") refer to it.
- The R1 minor and R2 minor corrections are listed in `MANUSCRIPT_EDITS.md` but not applied to a manuscript file.
