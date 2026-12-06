# Response to the reviewers

We thank both reviewers for their careful reading and constructive comments. Below, the reviewers' comments are given in italics, followed by our response. Line numbers refer to the original submission.

## Reviewer 1

### R1 major 1: same data for curation and validation

*The authors claim that the validation is performed using data not used during the curation phase. They show on Figure 1 specific production rates compared to measured values from reference 16 (Sjöberg et al., 2024). However, lines 101-108 state that this same reference provided the fixed glucose uptake rate and was used to verify which reaction to be blocked in certain conditions. It is not clear how this data is used for that and suggests that agreement in predictions might have been biased since the same data is used for curation and validation.*

We acknowledge that we were not unequivocally clear what data was used during curation and validation. The data from reference 16 (Sjöberg et al. 2024) were used during the curation phase: to verify what changes should be applied to yeast-GEM so that anaerobic model simulations yielded realistic exchange fluxes. For the independent model validation, we used cultivation data from various studies, including Wasylenko et al., Celton et al., Jouhten et al. and Nissen et al., resulting in Figure 3. We have made changes in the Methods section around line 110 and around line 330 to clarify this.

### R1 major 2: state of the old anaerobic function

*The state of the old version of the function is not explicitly mentioned, as which genes or reaction are blocked are not stated in the text. One could read the old version of the code, sure, but their absence in the current manuscript that claims to correct them leads to confusion of what is then done here. For instance, it is unclear if Mdh2 is blocked already or if newly introduced. This confuses the argument in lines 142-147, where the authors state that glycerol was blocked in the previous version of the model without proper justification to do so. However, Mdh2 (line 154), Gcy1 (line 238) and Gcv2 (line 286) are introduced precisely because they block glycerol. The paper cannot criticize a previous decision and still use it without making the rationale clear.*

We agree that the manuscript should state what the previous anaerobic function did. We have added Supplementary Table SX, which lists every constraint of the previous and the updated anaerobic function, whether it was kept, changed, removed or added, and the evidence for it. Our criticism of the previous function was not that it restricted these reactions, but that the restrictions were introduced without stating the evidence. We re-examined each of them: the block of Mdh2 was extended from the reductive direction to the whole reaction, the block of Gcy1 was replaced by an irreversible reaction (see our reply to comment 6), the block of glutamate synthase was kept, the block of the glycine cleavage system is new, and the restriction of Mdh1 was removed. We have revised the text around lines 130, 151, 300 and 310 to state the previous constraints and the evidence for each change.

### R1 major 3: which change improves the predictions

*The curation introduces many changes to the yeast model, but prediction performance is only evaluated for the finished version. It is not clear what exactly leads to better predictions: whether it was the anaerobic constraints, charge and elemental balance, changes in the biomass equation, or curation of mitochondrial and nitrogen metabolism. Further, the changes are not fully described, for instance lines*
*208-218 mentions four different changes to the biomass equation but none of them are explained. The addition of NADH to the biomass introduces new inconsistencies and is also not addressed: this leads to cytosolic redox being coupled to growth which could directly influences glycerol production.*

We agree that the manuscript did not show which changes led to the better predictions. We have added an analysis in which we combine both model versions with both sets of anaerobic constraints, and leave out the individual changes, both of the anaerobic constraints and of the model curation, grouped in the categories named by the reviewer (new paragraph in the Results, Supplementary Tables SZ1-SZ5 and Supplementary Figures S_b and S_c). The better growth predictions come from the maintenance values (see our reply to comment 4). The glycerol production requires the curation of mitochondrial and nitrogen metabolism together with the curated reaction directions and cofactors, while the charge and element balance and the biomass changes do not affect the predictions. We now also describe each of the biomass changes around line 225. The reducing equivalents in the biomass reaction are NADPH, not NADH as erroneously stated, so they do not couple cytosolic NADH to growth; leaving this term out changes the predicted glycerol production by less than 1%.

### R1 major 4: GAM, NGAM and protein content are fitted

*GAM, NGAM and protein content are fitted parameters, but the manuscript presents them as fixed inputs in lines 103-104. The text points to a reference, but it's impossible to know how the authors found these values from the text alone.*

We agree that the text was unclear. GAM and NGAM were not fitted in this study: they are the values of yeast-GEM, where GAM was fitted to aerobic glucose-limited chemostat data (van Hoek et al. 1998). The updated anaerobic constraints use these values for all conditions, whereas the previous anaerobic function replaced them by anaerobic-specific values. The protein content was not fitted either, but results from scaling the protein fraction so that the biomass components sum to 1 g/gDW; for nitrogen-limited conditions we used the measured value of Boer et al. (2005). We have rewritten the Methods around line 110 to explain the origin of each value.

### R1 major 5: pFBA degeneracy

*The optima for pFBA are often degenerate and every claim on better predictive performance relies on a single solution from pFBA. Without flux variability or sampling, it is not possible to claim whether curation was sufficient to improve performance since it could well be explained by how the solver chooses an optimum.*

We thank the reviewer for this important point. We have performed flux variability analysis and sampled the space of optimal solutions for each model and condition (new section in the Methods, new paragraph in the Results and Supplementary Figure S_a). The predictions shown in Figure 1 have the same value in every optimal solution, and the fluxes compared with the 13C data in Figure 3 are nearly determined for Yeast9.1.2. Scoring all optimal solutions against the 13C data gives the same ranking of the model versions as the pFBA solutions. Some fluxes discussed in the text are not determined by the optimum, such as the flux through the plasma-membrane H+-ATPase, and we now state this around line 215.

### R1 major 6: contradictory Gcy1 paragraph

*Lines 242-247: this paragraph makes contradicting claims. It says that the reaction should be blocked based on thermodynamics, supporting the previous version of the yeast model for anaerobiosis, then immediately say that it must be active for microaerobic glycerol assimilation. It is not clear what the authors actually change.*

We agree that the paragraph was contradictory. In Yeast9.1.2 Gcy1 is not blocked, but irreversible in the direction of glycerol formation. Based on thermodynamics, the opposite direction requires molar intracellular glycerol concentrations, which occur during osmotic stress but are not expected in anaerobic cultures on glucose. For such conditions, and for glycerol assimilation under microaerobic conditions, the reaction would need to be reversible. We have rewritten the paragraph around line 255 to make this clear.

### R1 major 7: reproducibility and backward compatibility

*Reproducibility and backwards compatibility are not guaranteed in what is currently presented. A Python version of the code is mentioned, but there is no statement if it faithfully reproduces the MATLAB version or not. Further, the function is renamed, meaning that any script using the old implementation will now produce different results after updating it or not work at all. That is the opposite of backward compatibility, and the consequences should be properly addressed.*

We agree. The anaerobic constraints are now defined in a single data file that is applied by both the MATLAB and the Python code, and a test in the repository confirms that both give identical models. To keep backward compatibility, `anaerobicModel` again returns the previous constraints, with a warning that it is deprecated, while the updated constraints are applied through a new function (yeast-GEM pull requests [#421](https://github.com/SysBioChalmers/yeast-GEM/pull/421) and [#422](https://github.com/SysBioChalmers/yeast-GEM/pull/422)). We have described this in the Methods around line 95.

### R1 minor points

*1. Line 151: missing units (kJ/mol)*
*2. Spelling: line 87: "combability" should be "compatibility".*
*3. Figure 1: growth rate has the wrong units; it should be h-1 only.*
*4. Figure 3: It is not clear which panel uses the old or the curated model.*
*5. The Acknowledgments section duplicates the text from the ethics statement.*
*6. The authors use "cytoplasmatic", but the correct word is either "cytoplasmic" or "cytosolic".*
*7. Line 52: broken sentence*

We thank the reviewer and have corrected all of these.

## Reviewer 2

### R2 major 1: validation on deletion strains

*Currently model validation relies on the prediction of growth rates and measured intracellular fluxes of WT yeasts, whereas it would be very beneficial to showcase the improved predictive power on the metabolic states of deletion strains. Not an awful lot of experimental datasets are available, but there have been a couple of mutants in central metabolism characterized in anaerobic chemostats at TU Delft (cf. Bakker 2000, Boles 1998) - these two have been also used in another genome-scale modeling study on yeast anaerobic growth (Grigaitis 2023).*

We thank the reviewer for this suggestion. We have added a comparison of the predicted growth with that of deletion strains characterised under anaerobic conditions, including the adh3 mutant (Bakker et al. 2000) and the mae1 mutant (Boles et al. 1998) (new paragraph in the Results, Supplementary Table S11 and Supplementary Figure S_d). The updated model predicts the class correctly for 10 of 14 strains, including normal growth of the mae1 mutant and the inability of the fumarate reductase double mutant (frd1 osm1) to grow. It does not predict the 33% lower growth rate of the adh3 mutant, the growth defects of the osm1 and ald6 ald4 ald5 mutants, or the absence of growth of the gpd1 gpd2 mutant (predicted growth rate 11% lower than the wild type), which we discuss as limitations of the model.

### R2 major 2: what Figure 3C-D compares

*Figure 3, panels C-D: I cannot immediately judge what these plots show based on the figure caption, as it is too vague. Is it the sum flux through the system? If so, how did the Authors treat the predicted vs. experimentally measured flux - were only measured fluxes included in the comparison in both datasets? (probably the fluxes that were not/cannot be measured were all small values, but still relevant). Which fluxes (and of which magnitude) had highest deviations from the experimental values?*

We have rewritten the caption of Figure 3 and added Supplementary Table S10 with all compared fluxes. Panels C-D compare each measured flux that has a corresponding reaction in the model with the predicted flux, both as percentage of the glucose uptake rate; fluxes that were not measured are not included. The large fluxes of glycolysis and fermentation are predicted with a mean relative error of 3.5%, and the largest deviations are over-predictions of CO2 and ethanol production by 10-12% of the glucose uptake. We have also described which fluxes are compared in the Methods around line 120.

### R2 major 3: proton diffusion and the plasma-membrane ATPase

*In some yeast-GEM iterations there were reactions which would allow diffusion of protons across membranes (e.g. H+[e] <=> H+[c] and H+[c] <=> H+[m]), which could cause artifacts in simulations, especially in anaerobic conditions. Did you check whether these reactions (if present in yeast9) carry flux in any of the simulations? I do see in Fig 2 that the plasma membrane ATPase carries flux in the updated model simulations, though. Authors attribute to modifications in ammonia import in the text - I was wondering whether the model simulations point into glycolytic flux also acidifying the cells, setting demand for ATP-costly transport of extra protons outside of the cell.*

We checked these reactions. Yeast9 contains eight reactions for proton diffusion between the cytosol and the extracellular space or an organelle, and flux variability analysis shows that they carry negligible flux in any optimal solution. They therefore do not affect the predicted anaerobic fluxes; blocking them leaves growth, glycerol, ethanol and CO2 production and the comparison with the 13C fluxes unchanged. Whether these reactions should be in the model is a broader question that concerns the whole model, and we will address it in an issue in the yeast-GEM repository instead of in this curation. The flux through the plasma-membrane H+-ATPase is, however, not determined by the model, as the same protons can also be exported by the Na+/H+ antiporter together with the Ena Na+-ATPases, at the same ATP cost. The flux shown in Figure 2 is therefore one of several equivalent solutions; it is close to the ammonium uptake, of which the proton is released in the cytosol when the nitrogen is assimilated. We have clarified this around line 215 and in the caption of Figure 2.

### R2 minor issues

*1. Figure 1a: the decimal points should be points, not commas.*
*2. Figure 3 caption: Not clear which points represent what kind of nutrient limitation (caption mentions C- and N-limitations)*

Corrected.
