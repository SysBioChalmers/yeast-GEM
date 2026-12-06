# Manuscript edits (draft)

Proposed text for the passages the replies (`RESPONSE_LETTER.md`) promise to change. Every passage gives the **Old** text (copied from the original manuscript) and the **New** text. In the New text, **bold** marks what differs from the Old text; text without bold is unchanged. Passages follow the order of the manuscript. Entries named "After l.N" are insertions without a counterpart in the original text; they describe changes of the paper model (Yeast9.1.2: the curation of `v9_1_0.m`, the anaerobic constraints, yeast-GEM #389, #423 and #435; not #426) that the manuscript does not yet mention. The effect of each change (Supplementary Table SZ3) is given as glycerol production at the Sjöberg conditions (4.36 mmol·gDW⁻¹·h⁻¹ with all changes) and as error against the 13C fluxes (0.31). Where a decision is open (`OPEN_DECISIONS.md`), both options are given. Numbers refer to Yeast9.1.2 with the updated anaerobic constraints unless stated; check them against the final model version before submission. Text in square brackets needs a reference or a decision.

---

## Model version

The manuscript names the model of the paper Yeast9.1.0; the model of the revision is Yeast9.1.2. Every place that names the model version:

| Line | Old | New |
| --- | --- | --- |
| l.26 (abstract) | "These results have been incorporated into the Yeast-GEM 9.1.0 release." | "Yeast-GEM 9.1.2 release" [requires that release 9.1.2 exists in yeast-GEM] |
| l.98-99 (Methods) | "In the resulting Yeast9.1.0, a python anaerobic_model.py function ... Yeast9.1.0 is distributed with functions that revert ..." | "Yeast9.1.2" (Methods l.89-101 below) |
| l.322 (Results) | "The final configuration of Yeast9.1.0 with the updated anaerobic constraints" | "Yeast9.1.2" (Results l.321-332 below) |
| l.375, l.378, l.380 (gene essentiality) | "the 9.1.0 model", "a 9.1.0-variant", "the complete 9.1.0 model version" | "9.1.2", after Table 2 is recomputed (see "Gene essentiality" below) |
| Table 2, column headers | "9.1.0", "anaerobic curations only" | "9.1.2 anaerobic curations only", "9.1.2" |
| l.421 (Figure 2 caption) | "Yeast9.1.0 with the updated constraints (lower values)" | "Yeast9.1.2 with the updated constraints (lower values)" [the flux values of Figure 2 must come from Yeast9.1.2] |

The new text names Yeast9.1.0 and Yeast9.1.1 only where it describes the history of the curation (attribution paragraph and maintenance section).

---

## Methods

### l.89-101 (software, functions): R1 major 7, R1 minor 2

**Old**

> All simulations were performed using parsimonious flux balance analysis (pFBA) (13,14)  through the RAVEN toolbox 2.11.1 (15) in MATLAB (2026a), with the solver Gurobi Optimizer (13.0.2). The starting point for the curation was the consensus Yeast9.0.2 model and the function “anaerobicModel()”, which were downloaded from https://github.com/SysBioChalmers/yeast-GEM (6). The function was renamed anaerobicModelOld, to preserve backward combability and as a reference point, while anaerobicModel was reused for the new curations. Throughout the text, they are referred to as the original and updated anaerobic constraints and function, respectively. In the resulting Yeast9.1.0, a python anaerobic_model.py function is also provided in the yeast-GEM repository. In addition, Yeast9.1.0 is distributed with functions that revert the condition-specific blocking of carnitine-dependent mitochondrial acetyl-CoA transport, glutamine synthase and glycine cleavage complex. All relevant functions are available from https://github.com/SysBioChalmers/yeast-GEM/tree/main/code/otherChanges.

**New**

> All simulations were performed using parsimonious flux balance analysis (pFBA) (13,14) through the RAVEN toolbox 2.11.1 (15) in MATLAB (2026a), with the solver Gurobi Optimizer (13.0.2). The starting point for the curation was the consensus Yeast9.0.2 model and the function "anaerobicModel()", which were downloaded from https://github.com/SysBioChalmers/yeast-GEM (6). The function was renamed anaerobicModelOld, to preserve backward **compatibility** and as a reference point, while anaerobicModel was reused for the new curations. Throughout the text, they are referred to as the original and updated anaerobic constraints and function, respectively. In the resulting **Yeast9.1.2, the updated constraints are also defined in a data file (data/conditions/anaerobic.yml), which is applied with applyYeastCondition(model,'anaerobic') in MATLAB or yeastgem.conditions.apply(model, 'anaerobic') in Python, and** a python anaerobic_model.py function is also provided in the yeast-GEM repository. In addition, **Yeast9.1.2** is distributed with functions that revert the condition-specific blocking of carnitine-dependent mitochondrial acetyl-CoA transport, **glutamate** synthase and glycine cleavage complex. All relevant functions are available from https://github.com/SysBioChalmers/yeast-GEM/tree/main/code/otherChanges.

### l.103-116 (model curation): R1 majors 1 and 4

**Old**

> Model curation. The curation focused on identifying any discrepancies between the current best understanding of anaerobic yeast metabolism and the fluxes predicted by the model. This mainly consisted of tracing pathways that allowed redox sinks and energy conserving mechanisms that are infeasible or unobserved in vivo. Curations of other aspects were also implemented when they were discovered and deemed relevant. The model was specifically curated to match the metabolic profile of anaerobic batch cultures in defined synthetic medium with glucose as the carbon source. Ammonium was provided in excess as the nitrogen source, glucose uptake was fixed at the experimentally observed 23 mmol·gDW⁻¹·h⁻¹ (16), growth-associated maintenance (GAM) was set to 55 mmol ATP·gDW⁻¹, and protein content was adjusted to 0.46 g·gDW⁻¹. At each iteration of the curation process, model predictions were compared with empirical biomass, ethanol, glycerol, and carbon dioxide production rates (16). Additionally, proteomics data from batch experiments by Sjöberg et al. (16) and transcriptomics data from chemostat experiments by Tai et al. (17) were used to verify that certain reactions should be disabled in the given conditions.

**New**

> Model curation. The curation focused on identifying any discrepancies between the current best understanding of anaerobic yeast metabolism and the fluxes predicted by the model. This mainly consisted of tracing pathways that allowed redox sinks and energy conserving mechanisms that are infeasible or unobserved in vivo. Curations of other aspects were also implemented when they were discovered and deemed relevant. The model was specifically curated to match the metabolic profile of anaerobic batch cultures in defined synthetic medium with glucose as the carbon source. Ammonium was provided in excess as the nitrogen source, glucose uptake was fixed at the experimentally observed 23 mmol·gDW⁻¹·h⁻¹ (16), growth-associated maintenance (GAM) was set to 55 mmol ATP·gDW⁻¹**, non-growth-associated maintenance (NGAM) to 0.7 mmol ATP·gDW⁻¹·h⁻¹ (the values used for all conditions in yeast-GEM; they were not fitted in this study)**, and protein content was adjusted to 0.46 g·gDW⁻¹. At each iteration of the curation process, model predictions were compared with empirical biomass, ethanol, glycerol, and carbon dioxide production rates (16). Additionally, proteomics data from batch experiments by Sjöberg et al. (16) and transcriptomics data from chemostat experiments by Tai et al. (17) were used to verify that certain reactions should be disabled in the given conditions. **These data were therefore used during curation, in contrast to the data used for validation below.**

### l.117-126 (data for validation): R1 major 1, R2 major 1

**Old**

> Data for model validation. Data from various cultivation conditions were used to assess the accuracy of the networks for predicting growth, following the approach outlined in the yeast-GEM repository. Fluxomics data was manually collected from Wasylenko et al. (18), Celton et al. (19), Jouhten et al. (20),  and Nissen et al. (21) and then converted into flux ratios for comparison with model predictions. The accuracy of these predictions was evaluated using the coefficient of determination (R²) and mean relative error compared to the experimental data. For the simulations, glucose consumption was set according to the values measured by the authors in the respective studies. Regarding growth benchmarks in different media combinations (aerobic or anaerobic and glucose or nitrogen limitation) protein content was adjusted to 0.46 g·gDW⁻¹ for carbon limitation and 0.29 g·gDW⁻¹ for nitrogen limitation.

**New**

> Data for model validation. **None of the following data were used during curation.** Data from various cultivation conditions were used to assess the accuracy of the networks for predicting growth, following the approach outlined in the yeast-GEM repository. Fluxomics data was manually collected from Wasylenko et al. (18), Celton et al. (19), Jouhten et al. (20), and Nissen et al. (21) and then converted into flux ratios for comparison with model predictions. The accuracy of these predictions was evaluated using the coefficient of determination (R²) and mean relative error compared to the experimental data. **Fluxes were compared for every measured flux with a corresponding model reaction (83 for Yeast9.1.2; 80 for Yeast9.0.2, which lacks the oxaloacetate/sulphate antiporter Oac1), as absolute values relative to the glucose uptake rate (Supplementary Table S10).** For the simulations, glucose consumption was set according to the values measured by the authors in the respective studies. **Deletion and engineered strains (Supplementary Table S11) were simulated with the measured glucose uptake rate (batch) or dilution rate (chemostat) and the deleted genes removed through the gene-reaction rules.** Regarding growth benchmarks in different media combinations (aerobic or anaerobic and glucose or nitrogen limitation) protein content was adjusted to 0.46 g·gDW⁻¹ for carbon limitation and 0.2**8** g·gDW⁻¹ for nitrogen limitation **(Boer et al. 2005)**.

### New paragraph: flux sampling: R1 major 5

**Old:** none (new paragraph).

**New**

> Flux sampling. To assess whether conclusions depend on the particular pFBA solution, the space of near-optimal solutions (growth, or glucose uptake where growth was fixed, at least 99% of the optimum) was sampled with constrained Riemannian Hamiltonian Monte Carlo (PolytopeSamplerMatlab; Kook et al. 2022), using four chains of about 1000 samples, internal flux bounds of ±200 mmol·gDW⁻¹·h⁻¹ and removal of thermodynamically infeasible cycles (CycleFreeFlux). Convergence was confirmed with the rank-normalised split R̂ and the effective sample size (Vehtari et al. 2021; R̂ ≤ 1.005, ESS ≥ 1700). Flux variability analysis was performed for comparison. Predictions were compared with 13C flux data with the continuous ranked probability score (CRPS) over all samples.

---

## Results

### l.129-136 (start of curation): R1 major 2

**Old**

> The curation process started with removal of prior modifications, that were not supported by literature, from the anaerobicModel function previously distributed with yeast-GEM. This yielded a model that behaved far from what was expected in terms of both extracellular and intracellular fluxes (Figure 1). It soon became clear that not only was the minimal version of anaerobic constraints function incomplete, but the general Yeast9.0.2 model also needed substantial curation to approach observed anaerobic phenotypes. Therefore, the curations are presented here in two steps: first, changes to metabolism that are specifically associated with anaerobic conditions, followed by the curation of the core model.

**New**

> The curation process started with removal of prior modifications, that were not supported by literature, from the anaerobicModel function previously distributed with yeast-GEM **(Supplementary Table SX lists the original and the updated constraints reaction by reaction, together with the evidence for each and the effect of undoing it)**. This yielded a model that behaved far from what was expected in terms of both extracellular and intracellular fluxes (Figure 1). It soon became clear that not only was the minimal version of anaerobic constraints function incomplete, but the general Yeast9.0.2 model also needed substantial curation to approach observed anaerobic phenotypes. Therefore, the curations are presented here in two steps: first, changes to metabolism that are specifically associated with anaerobic conditions, followed by the curation of the core model.

### l.140-149 (vitamins, sterols): R1 major 2

**Old**

> For the anaerobic function,  the first step was to open the exchange reactions for the vitamins nicotinate and (R)-pantothenate, which had been omitted in the previous function. These vitamins require molecular oxygen to be synthesised (22,23) and are commonly added to defined synthetic yeast medium no matter the oxygen availability, since their biosynthesis is relatively slow. Also, sterols and unsaturated fatty acids must be provided during strictly anaerobic cultures. This had already been accounted for in the previous anaerobic function by introduction of oleate, palmitoleate and a range of sterols. However, ergosta-5,7,22,24(28)-tetraen-3beta-ol was used as a redox sink by the model through oxidation to ergosterol, removing excess NADH that would normally be used to make glycerol. Since this sterol is non-essential if ergosterol is already available, it was removed as a substrate.

**New**

> For the anaerobic function, the first step was to open the exchange reactions for the vitamins nicotinate and (R)-pantothenate, which had been omitted in the previous function. These vitamins require molecular oxygen to be synthesised (22,23) and are commonly added to defined synthetic yeast medium no matter the oxygen availability, since their biosynthesis is relatively slow. Also, sterols **must be provided during strictly anaerobic cultures, whereas S. cerevisiae can grow without unsaturated fatty acids by changing its fatty-acid composition (Dekker et al. 2019)**. This had already been accounted for in the previous anaerobic function by introduction of oleate, palmitoleate and a range of sterols. However, ergosta-5,7,22,24(28)-tetraen-3beta-ol was used as a redox sink by the model through oxidation to ergosterol, removing excess NADH that would normally be used to make glycerol. Since this sterol is non-essential if ergosterol is already available**, and is not a medium component,** it was removed as a substrate.

### After l.149 (anaerobic constraints, cofactors and thiamine)

**Old:** none (new passage).

**New**

> Heme a, whose synthesis requires molecular oxygen, was removed from the cofactor pseudoreaction of the biomass under anaerobic conditions. The original constraints also removed NAD(H), NADP(H) and coenzyme A; as nicotinate and pantothenate are supplied, the updated constraints keep them. Synthesis of the thiamine precursor 4-amino-5-hydroxymethyl-2-methylpyrimidine phosphate by the Thi5 family requires oxygen [reference]. In Yeast9.0.2 this reaction was incorrectly represented as oxygen-independent, and correcting this in Yeast9.1.2 requires thiamine uptake to be enabled during anaerobiosis, which is in agreement with thiamine being a component of defined synthetic medium.

### l.151-153: R1 major 2

**Old**

> Upon inspection of the previous anaerobic constraints, most of the applied model modifications appeared to have been chosen to improve correlation with experimentally observed glycerol production, without reference to research papers. However, upon review of the relevant literature, we found it justified to block the cytoplasmic malate dehydrogenase (Mdh2) specifically in the absence of oxygen. In S. cerevisiae, three malate dehydrogenases (Mdh1-3) are known (24). These play multiple roles in its metabolism and catalyse the following reaction:

**New**

> **Most constraints of the original function were introduced without stating the evidence, and several directly affected the glycerol yield. We re-examined each of them (Supplementary Table SX): those supported by literature or expression data were kept or extended (cytosolic malate dehydrogenase Mdh2, glutamate synthase), one was replaced by a constraint on reaction direction (Gcy1, below), and one was removed for lack of evidence (restriction of mitochondrial malate dehydrogenase Mdh1 to the oxidative direction). Mdh2 is blocked entirely in the absence of oxygen.** [continue with the original from "In S. cerevisiae, three malate dehydrogenases (Mdh1-3) are known (24)", l.155-172; "cytoplasmatic" becomes "cytosolic" throughout]

### l.174-188 (Idp2): R1 major 2

**Old**

> To confirm the suitability of blocking this reaction, we again inspected expression data (Table 1), which showed a 56-fold reduction in the expression of IDP2 mRNA under anaerobic conditions, and no detectable protein. At the same time, Idp1 expression remained stable. This correlates well with indications that IDP2 is under CAT8 repression and mainly involved in growth on non-fermentable carbon sources (29,30). Together, the evidence supported our decision to block Idp2 in the absence of oxygen.

**New**

> To confirm the suitability of blocking this reaction, we again inspected expression data (Table 1), which showed a 56-fold reduction in the expression of IDP2 mRNA under anaerobic conditions, and no detectable protein. At the same time, Idp1 expression remained stable. This correlates well with indications that IDP2 is **repressed by glucose and activated by Cat8** and mainly involved in growth on non-fermentable carbon sources (29,30). Together, the evidence supported our decision to block Idp2 in the absence of oxygen.

### l.196-201 (FADH2): R1 major 3, decision 2

**Old**

> In addition, a small FADH2 to FAD conversion was added to the biomass reaction to account for its use in disulphide bond formation and maintaining an oxidizing environment in the cytosol. Although the contribution of this flux to the overall metabolism is negligible in aerobic conditions (as FAD can be regenerated by molecular oxygen), it drives fumarate reductase flux during fermentation, explaining at least part of the succinate observed in anaerobic S. cerevisiae cultures (37,38).

**New, option A (coefficient 0.019)**

> In addition, a small FADH2 to FAD conversion was added to the biomass reaction to account for **disulphide bond formation by Ero1 in the endoplasmic reticulum, whose FAD is reoxidised by fumarate reductase under anaerobic conditions (Kim et al. 2018). It is placed in the cytosol, as the model has no ER pool of FAD, and set to 0.019 mmol·gDW⁻¹, the upper limit given by the cysteine content of the biomass protein. It does not affect the predicted product rates, but makes fumarate reductase essential under anaerobic conditions, as observed for the frd1 osm1 double mutant (Arikawa et al. 1998; Camarasa et al. 2007).**

**New, option B (coefficient 0.08)**

> As option A, with a coefficient of 0.08 mmol·gDW⁻¹, chosen to reproduce the succinate production of anaerobic chemostat cultures (Nissen et al. 1997; Celton et al. 2012). This exceeds what disulphide formation can account for (0.019), which implies further FAD-dependent oxidations, for instance by Erv1-Mia40 in the mitochondrial intermembrane space. The Figure 3 caption and Methods then mark the succinate points as used for fitting this coefficient.

### After l.201 (FADH2 and fumarate reductases)

**Old:** none (new passage).

**New**

> The gene associations of the fumarate reductases were corrected (the soluble reactions are catalysed by Frd1 or Osm1) and a succinate:NAD+ oxidoreductase reaction associated with Osm1 was removed. The model now predicts that the frd1 and osm1 single mutants grow anaerobically and the double mutant does not, as observed (Arikawa et al. 1998; Camarasa et al. 2007).

### l.211-221 (charge balance, ATPase): R2 major 3, R1 major 5

**Old**

> Charge- and elemental balance. In Yeast9.0.2, several reactions had charge imbalances and elemental imbalances that gave rise to multiple inconsistencies. In this case, the most prominent discrepancy was an infeasibly low flux through the periplasmic ATPase, which is required for the maintenance of the proton motive force and intracellular pH. When protons were not produced inside the cell, the model did not need to pump out protons and thus spent less energy than expected on growth.  By inspecting the results of a mass balance verification and balancing the relevant reactions (details in Supplementary Table S1), the predicted flux through the plasma membrane ATPase increased, nearing the flux of ammonia transport (Figure 2). This is anticipated as, at the typical extracellular pH values for S. cerevisiae (pH<6) (39), ammonia is essentially fully ionized into ammonium and therefore, its uptake through ammonium permeases requires ATPase activity to maintain membrane potential (40).

**New**

> Charge- and elemental balance. In Yeast9.0.2, several reactions had charge imbalances and elemental imbalances that gave rise to multiple inconsistencies. In this case, the most prominent discrepancy was an infeasibly low flux through the periplasmic ATPase, which is required for the maintenance of the proton motive force and intracellular pH. When protons were not produced inside the cell, the model did not need to pump out protons and thus spent less energy than expected on growth. By inspecting the results of a mass balance verification and balancing the relevant reactions (details in Supplementary Table S1), the predicted **export of protons increased; the flux through the plasma membrane H+-ATPase (2.32 mmol·gDW⁻¹·h⁻¹) is close to the uptake of ammonium (2.49 mmol·gDW⁻¹·h⁻¹)** (Figure 2). This is **expected, as at pH < 6 (39) ammonia is fully ionized and its proton is released when nitrogen is assimilated (40), whereas glycolysis and fermentation are proton-neutral. The H+-ATPase flux is not determined by the model, as the Na+/H+ antiporter running in reverse with the Ena ATPases can export the same protons at the same ATP cost (flux variability analysis). Reactions for passive proton diffusion carry at most 0.0005 mmol·gDW⁻¹·h⁻¹.**

### After l.221 (proton symport over the plasma membrane)

**Old:** none (new passage).

**New**

> The pyrophosphate transporter (r_4460), which imports pyrophosphate with two protons, was made irreversible in the import direction; without this, the model exports pyrophosphate with protons and the error against the 13C fluxes increases from 0.31 to 0.77. The other proton symporters and antiporters keep the directions of Yeast9.0.2, as none changes this error by more than 0.01.

### l.223-234 (biomass): R1 major 3, decision 3

**Old**

> Biomass degree of reduction, molecular weight and composition. A key requirement of genome-scale models is that the biomass function should correctly represent the modelled microorganism. For the anaerobic application, there are three aspects of high importance: (i) the degree of reduction of the biomass needs to match experimental observations closely to give a feasible product profile, (ii) the molecular weight of the biomass should be normalized to 1 g/mmol to give the correct growth rate (41), and (iii) the elemental and macromolecular composition of the biomass should match empirical data for the chosen experimental conditions. The first two aspects were not completely correct in Yeast9.0.2, which affected the predicted growth rate and product profile. A step was therefore added in the code to ensure correct molecular weight, and NADH was used to provide reducing equivalents to the biomass, adjusting the degree of reduction to the experimentally observed value 4.2 (42).

**New, option A (NADH term removed)**

> Biomass degree of reduction, molecular weight and composition. A key requirement of genome-scale models is that the biomass function should correctly represent the modelled microorganism. For the anaerobic application, there are three aspects of high importance: (i) the degree of reduction of the biomass needs to match experimental observations closely to give a feasible product profile, (ii) the molecular weight of the biomass should be normalized to 1 g/mmol to give the correct growth rate (41), and (iii) the elemental and macromolecular composition of the biomass should match empirical data for the chosen experimental conditions. The first two aspects were not completely correct in Yeast9.0.2, which affected the predicted growth rate and product profile. A step was therefore added in the code to ensure correct molecular weight**, the charge of every biomass pseudoreaction was balanced with protons, and the amino-acid composition of Förster et al. (2003) was replaced by values derived from the absolute proteome of batch cultures (Björkeroth et al. 2020) [confirm the derivation and the medium]. The aerobic composition is used in all conditions; the anaerobic composition would change the predicted glycerol production by 0.2%. The degree of reduction of the resulting biomass is 4.22 per C-mol, in agreement with the experimental value of 4.2 (42); none of these changes affected the predicted glycerol production by more than 0.7% (Supplementary Table SZ3).**

**New, option B (NADPH term kept)**

> As option A up to "...replaced by values derived from the absolute proteome...", then: "**..., and 3 mmol NADPH·gDW⁻¹ consumed by the biomass reaction (not NADH, as stated in the previous version) adjusted the degree of reduction to 4.37 per C-mol.**" [needs a justification; without the term the value is 4.22]

### After l.252 (directions and cofactors)

**Old:** none (new passage; placed after the sentence "Production of NADPH is also associated with an ATP cost" and the following sentences on transhydrogenase cycles, which stay unchanged).

**New**

> The reactions changed in this step are listed in Supplementary Table S1. The largest effect, other than Gcy1, came from restricting the cytosolic esterases that form diethyl succinate and monoethyl succinate (r_4713, r_4714) to ester hydrolysis, as ester formation in water has a positive Gibbs free energy [value and reference]; without this, glycerol production is 3.73 mmol·gDW⁻¹·h⁻¹ and the error against the 13C fluxes 0.51. Other changes of reaction direction and cofactor (polyphosphate phosphohydrolases, formate-tetrahydrofolate ligase, methylenetetrahydrofolate dehydrogenases, and prephenate dehydrogenase, which uses NAD as the purified yeast enzyme does (Lopez-Nieves et al. 2019)) each change glycerol production by 0.12 mmol·gDW⁻¹·h⁻¹ or less.

### l.253-265 (Gcy1): R1 major 6

**Old**

> In Yeast9.0.2 this reaction is blocked following the previous anaerobiosis constraints. This recommendation is supported by the high Gibbs free energy (ΔrG'm = 20.9 kJ/mol) (25), unfavourable NADP+/NADPH ratio during growth and moderate to low expression with an also low value for the specific activity of the enzyme (Table 1). However, Gcy1 has been implicated in glycerol assimilation in microaerobic conditions, so the reaction can occur if sufficiently driven, and must be activated if such processes are to be modelled (46).

**New**

> In Yeast9.0.2 this reaction is blocked following the previous anaerobiosis constraints. **We instead made it irreversible in the reductive direction.** This **is supported by** the high Gibbs free energy (ΔrG'm = **22.6 ± 1.8** kJ·mol⁻¹) (25)**, which with a cytosolic NADPH/NADP+ ratio of 16-22 (Zhang et al. 2015) and dihydroxyacetone at 5 µM (Molin et al. 2003) requires 0.35 to 2.1 M glycerol for the oxidative direction, and by** moderate to low expression with an also low value for the specific activity of the enzyme (Table 1). However, Gcy1 has been implicated in glycerol assimilation in microaerobic conditions, so the reaction can occur if sufficiently driven, and must be activated if such processes are to be modelled (46). **Without this constraint the model predicts no glycerol formation (Supplementary Table SZ2).**

### l.280-284 (carnitine): R1 major 2

**Old**

> Finally, carnitine-dependent mitochondrial acetyl-CoA transport was eliminated, as no carnitine was supplied in the medium, and S. cerevisiae lacks the enzymes for carnitine synthesis (51). Note that this modification is medium specific, so we rather blocked (instead of deleted) the corresponding r_0252 transport reaction and attached an explanatory note to this reaction that it should only be active if the growth medium contains carnitine.

**New**

> Finally, carnitine-dependent mitochondrial acetyl-CoA transport was eliminated, as no carnitine was supplied in the medium, and S. cerevisiae lacks the enzymes for carnitine synthesis (51). Note that this modification is medium specific, so we rather blocked (instead of deleted) the corresponding r_0252 **cytosolic carnitine O-acetyltransferase** reaction and attached an explanatory note to this reaction that it should only be active if the growth medium contains carnitine. **Because carnitine is not consumed in the model, the shuttle would otherwise run without carnitine supply; a condition file reopens the reaction for media that contain carnitine.**

### l.297-305 (Glt1): R1 major 2, decision 1

**Old**

> In nitrogen excess conditions, the main route of ammonia assimilation is the NADPH-dependent Gdh1 (53). However, without additional constraints on these central nitrogen metabolism enzymes, the genome-scale metabolic model predicted the usage of Gln1-Glt1 only, instead of Gdh1, contributing to a low glycerol yield. Because the anaerobic model was parameterized using batch cultures in defined synthetic medium as the baseline condition, Glt1 was blocked based on support from expression data and the specific activity values of the corresponding enzymes  (Table 1 and S2-3) (32). We therefore blocked the corresponding r_0472 glutamate synthase reaction and attached an explanatory note to this reaction that is should only be active during nitrogen restriction.

**New**

> In nitrogen excess conditions, the main route of ammonia assimilation is the NADPH-dependent Gdh1 (53)**, and the GS-GOGAT route is ancillary (Valenzuela et al. 1998)**. However, without additional constraints on these central nitrogen metabolism enzymes, the genome-scale metabolic model predicted the usage of Gln1-Glt1 only, instead of Gdh1, contributing to a low glycerol yield **(glycerol production decreases from 4.36 to 2.31 mmol·gDW⁻¹·h⁻¹; Supplementary Table SZ2)**. Because the anaerobic model was parameterized using batch cultures in defined synthetic medium as the baseline condition, Glt1 was blocked based on support from expression data and the specific activity values of the corresponding enzymes (Table 1 and S2-3) (32)**; Gdh1 activity is 50-100 times higher than that of the other enzymes in anaerobic batch cultures (Nissen et al. 2000)**. We therefore blocked the corresponding r_0472 glutamate synthase reaction and attached an explanatory note to this reaction that **it** should only be active during nitrogen restriction.

### l.307-319 (GCV): R1 major 2

**Old**

> Another factor limiting the production of glycerol was the glycine cleavage system, which had a substantial impact on redox metabolism and carried an infeasibly high flux (Gcv2 Table 1). Glycine cleavage is highly repressed unless glycine is the sole nitrogen source available (54,55). To accurately model growth with ammonia as nitrogen source, the glycine cleavage system was inactivated, increasing predicted glycerol production to the expected levels. The blockage of Gcv2 also led to a small efflux of glycine from the cell (≈0.1% of glucose import flux). This has not been observed experimentally but the fluxes involved are so low that it could be happening without anyone taking note, and in the context of this model, we considered it a negligible amount. In reality, the glycine cleavage system could be active at very low levels to preserve the glycine that is a byproduct of methylation reactions. By default, we blocked the corresponding r_0501, r_0507 and r_0509 glycine cleavage reactions and attached an explanatory note that these reactions should be enabled if glycine is the nitrogen source, or under nitrogen restriction.

**New**

> Another factor limiting the production of glycerol was the glycine cleavage system, which had a substantial impact on redox metabolism and carried an infeasibly high flux (Gcv2 Table 1). **Without constraints, the model used glycine cleavage in a route from threonine through glycine to serine that produces mitochondrial NADH (glycerol 3.42 instead of 4.36 mmol·gDW⁻¹·h⁻¹; Supplementary Table SZ2).** Glycine cleavage is highly repressed unless glycine is the sole nitrogen source available (54,55). **13C labelling studies of the glycine-forming direction give a lower bound of 19% (Maaheimo et al. 2001) and 0 to 6% (Jouhten et al. 2008) of cytosolic glycine from mitochondrial glycine; the forward cleavage has not been measured anaerobically.** To accurately model growth with ammonia as nitrogen source, the glycine cleavage system was inactivated, increasing predicted glycerol production to the expected levels. [rest of the original paragraph unchanged]

### New Results section: maintenance energy, proton leaks and other model corrections (after the last curation section, before the model evaluation)

**Old:** none (new section).

**New**

> Maintenance energy, proton leaks and other model corrections. The updated constraints use the same maintenance energy and protein content as the other conditions of yeast-GEM (growth-associated maintenance 55.3 mmol·gDW⁻¹, non-growth-associated maintenance 0.7 mmol·gDW⁻¹·h⁻¹, protein 0.46 g·gDW⁻¹) instead of anaerobic-specific values (30.49, 0 and 0.461; Nissen et al. 1997). This change lowers the predicted growth rate from 0.47 to 0.38 h⁻¹ and the glycerol production from 5.39 to 4.36 mmol·gDW⁻¹·h⁻¹, and improves the growth predictions (R² 0.90 against 0.78) and the 13C flux comparison (mean relative error 0.31 against 0.40; Supplementary Table SZ2). Other changes do not alter the predicted growth, glycerol production or fluxes (Supplementary Table SZ3). The proton leak reactions from the extracellular space to the cytosol (r_1824) and from the cytosol to the mitochondria (r_2129) were blocked by default, as they return protons without the ATP cost of restoring the gradient (yeast-GEM issue 418); neither carries flux in the anaerobic simulation, and either can be reopened to simulate a proton leak. Unbalanced, generic or unconnected reactions and reactions outside the scope of a metabolic model were corrected or removed (Supplementary Table S1), for example generic glutathione S-transferase, histone deacetylase and mRNA decapping reactions. The side reaction r_0887 of phosphofructokinase, for which there is no evidence in yeast, was removed, and the charge of the biomass components was set to zero to balance the biomass pseudoreactions. Yeast9.1.1 added a mitochondrial acetate exporter and ribonucleotide reduction of UDP.

### l.321-332 (model evaluation): R1 major 1, review C5

**Old**

> Model evaluation against data used during the curation process. The final configuration of Yeast9.1.0 with the updated anaerobic constraints accurately predicted glycerol, carbon dioxide and biomass production within experimental error (Figure 1). The apparent overproduction of ethanol by the model is likely due to evaporation of ethanol enhanced by nitrogen sparging to maintain strict anaerobiosis in the reference experiments (21).
>
> Furthermore, the model predicts a proton efflux that is almost equal to ammonium uptake, as expected in a defined synthetic medium. The small difference between the two is due to transport of other ions and anticipated. The transport across the mitochondrial membrane and anaplerotic reactions are more consistent with the literature than previously, but not in complete agreement. For predicting anaerobic metabolism, it was deemed accurate enough, but this is one aspect that may warrant further investigation in follow-up studies.

**New**

> Model evaluation against data used during the curation process. The final configuration of **Yeast9.1.2** with the updated anaerobic constraints accurately predicted glycerol, carbon dioxide and biomass production within experimental error (Figure 1). **Ethanol production was over-predicted by 15%; part of this may be due to ethanol evaporation, as the degree-of-reduction balance of these cultures closed at 91 ± 1% (Sjöberg et al. 2024), but the model also over-predicts ethanol for evaporation-corrected data (Papapetridis et al. 2016). All four predicted rates vary by less than 2% between samples with at least 99% of the optimal growth (Supplementary Figure S_a) [recompute at 99%].**
>
> [second paragraph (l.327-332, "Furthermore, the model predicts a proton efflux ..."): delete, or replace with the proton sentence of the l.211-221 edit]

### New Results paragraph: attribution: R1 major 3

**Old:** none (new paragraph).

**New**

> To identify which changes improved the predictions, we combined the two model versions with the two sets of anaerobic constraints, undid each change of the updated constraints and each pair of them, and replayed the curation from Yeast9.0.2 to 9.1.0, with the later changes of Yeast9.1.2, in 20 parts grouped in five categories (Supplementary Tables SZ1-SZ5, Supplementary Figures S_b and S_c). Only Yeast9.1.2 with the updated constraints predicted glycerol within the measurement error (4.36 against 4.5 ± 0.4 mmol·gDW⁻¹·h⁻¹), gave the best growth predictions (R² 0.90, against 0.67 to 0.84) and the lowest error against the 13C fluxes (31%, against 40 to 54%). The better growth predictions came from using the same maintenance energy for all conditions. The glycerol production required the curation of mitochondrial and nitrogen metabolism together with that of reaction directions and cofactors; neither gave glycerol when added alone to Yeast9.0.2. The agreement with the 13C fluxes depended mainly on the pyrophosphate symporter r_4460 being import-only (error 0.77 without it). Changes to charge and element balance, to the biomass equation and after Yeast9.1.0 did not change the predictions.

### New Results paragraph: flux sampling: R1 major 5

**Old:** none (new paragraph).

**New**

> Alternative optimal solutions. pFBA returns one of possibly many flux distributions with the same optimal growth, so we sampled the solutions with at least 99% of the optimal growth for each model and condition (Methods). For Yeast9.1.2 with the updated anaerobic constraints, growth and the production of glycerol, ethanol and CO2 varied by less than 2% between samples [recompute at 99%]; the flux through the plasma membrane H+-ATPase was not determined (0-2.32 mmol·gDW⁻¹·h⁻¹), and Figure 2 shows one of several equivalent solutions. The fluxes compared with the 13C data were nearly determined in Yeast9.1.2 (8 of 83 intervals wider than 1% of the glucose uptake), but not in Yeast9.0.2, which left even the glycolytic flux undetermined. Scoring all samples against the 13C data with the continuous ranked probability score (lower is better) gave the same ranking as the pFBA comparison: Yeast9.1.2 with the updated constraints 2.49, with the original constraints 2.66, Yeast9.0.2 with the original constraints 3.76 and with the updated constraints 9.29 [values from the 99.999% run; recompute at 99%] (Supplementary Table S12). The results were the same in four independent chains.

### Gene essentiality and deletion strains, l.374-381: R2 major 1

**Old**

> Gene essentiality was evaluated following the approach and dataset described by (56) (under aerobic conditions) and compared with Yeast9.0.2. As the 9.1.0 model contains (i) curations related to anaerobic metabolism specifically, as well as (ii) the removal of various unbalanced, blocked and incorrect reactions that are not directly related to metabolism, we also show the gene essentiality results for a 9.1.0-variant where only anaerobic-related curations were performed. The gene essentiality results were identical to the preceding 9.0.2. The somewhat lower number of true non-essential genes in the complete 9.1.0 model version are as anticipated considering the nature of the additional removed reactions.

**New**

> Gene essentiality and deletion strains. Gene essentiality was evaluated following the approach and dataset described by (56) (under aerobic conditions) and compared with Yeast9.0.2. As the 9.1.**2** model contains (i) curations related to anaerobic metabolism specifically, as well as (ii) the removal of various unbalanced, blocked and incorrect reactions that are not directly related to metabolism, we also show the gene essentiality results for a 9.1.**2**-variant where only anaerobic-related curations were performed. The gene essentiality results were identical to the preceding 9.0.2. The somewhat lower number of true non-essential genes in the complete 9.1.**2** model version are as anticipated considering the nature of the additional removed reactions. **Under anaerobic conditions, we compared the predicted growth with the anaerobic growth of deletion strains in the literature (Table 3, Supplementary Table S11, Supplementary Figure S_d). A strain was called normal when its growth rate was less than 10% lower than that of the wild type, impaired when it was 10 to 95% lower, and not growing when it was more than 95% lower; when studies disagreed, the best reported phenotype was used. Yeast9.1.2 predicted the phenotype of 10 of 14 strains. It predicted normal growth of the ald4, ald5, ald6, frd1, gpd1, gpd2, kgd1, mae1 (Boles et al. 1998) and sdh1 mutants and no growth of the frd1 osm1 double mutant (Arikawa et al. 1998; Camarasa et al. 2007). It did not predict the 33% lower growth rate of the adh3 mutant (Bakker et al. 2000), the growth defects of the osm1 and ald6 ald4 ald5 mutants, nor the lack of growth of the gpd1 gpd2 mutant, for which it predicts a growth rate 11% lower than that of the wild type by reoxidising NADH through propanol export and, when that is closed, through glycine and succinate formation.**

### Table 2 and new Table 3: gene essentiality: R2 major 1

**Old (Table 2)**

| | 9.0.2 | 9.1.0 anaerobic curations only | 9.1.0 |
|---|---|---|---|
| Genes in model | 1161 | 1161 | 1143 |
| Gene essentiality accuracy | 0.9030 | 0.9030 | 0.9024 |
| Matthews Correlation Coefficient | 0.535 | 0.535 | 0.537 |
| True non-essential | 950 | 950 | 934 |
| True essential | 65 | 65 | 65 |
| False non-essential | 95 | 95 | 94 |
| False essential | 14 | 14 | 14 |

**New (Table 2, same layout; values and headers updated for Yeast9.1.2, `essentialGenes.m`, aerobic, synthetic complete medium)**

Table 2. Results from gene essentiality analysis in three model versions.

| | 9.0.2 | 9.1.2 anaerobic curations only | 9.1.2 |
|---|---|---|---|
| Genes in model | 1161 | 1161 | 1146 |
| Gene essentiality accuracy | 0.9030 | 0.9030 | 0.9027 |
| Matthews Correlation Coefficient | 0.535 | 0.535 | 0.537 |
| True non-essential | 950 | 950 | 937 |
| True essential | 65 | 65 | 65 |
| False non-essential | 95 | 95 | 94 |
| False essential | 14 | 14 | 14 |

**New (Table 3; no counterpart in the original)**

Table 3. Anaerobic growth of deletion strains, measured and predicted by Yeast9.1.2. A strain is essential when it does not grow (growth rate more than 95% lower than that of the wild type), impaired when the growth rate is 10 to 95% lower, and not essential when it is less than 10% lower; when studies disagree, the best phenotype is given. All studies per strain are in `data/essentialGenes/anaerobic_deletion_phenotypes.tsv` (`r2_major1_deletions/results/deletion_essentiality.tsv`).

| Strain | Experiment | Predicted | Reference |
|---|---|---|---|
| adh3 | impaired | not essential | Bakker et al. 2000 |
| ald4 | not essential | not essential | Saint-Prix et al. 2004 |
| ald5 | not essential | not essential | Saint-Prix et al. 2004 |
| ald6 | not essential | not essential | Saint-Prix et al. 2004 |
| frd1 | not essential | not essential | Arikawa et al. 1998 |
| gpd1 | not essential | not essential | Ansell et al. 1997 |
| gpd2 | not essential | not essential | Ansell et al. 1997 |
| kgd1 | not essential | not essential | Camarasa et al. 2003 |
| mae1 | not essential | not essential | Boles et al. 1998 |
| osm1 | impaired | not essential | Arikawa et al. 1998 |
| sdh1 | not essential | not essential | Camarasa et al. 2003 |
| frd1 osm1 | essential | essential | Arikawa et al. 1998 |
| gpd1 gpd2 | essential | impaired | Ansell et al. 1997 |
| ald6 ald4 ald5 | impaired | not essential | Saint-Prix et al. 2004 |

---

## Figure captions

### Figure 1 caption: R1 major 1, R1 minor 3, R2 minor 1

**Old**

> Figure 1. Specific production rates of main fermentation products in different model versions compared to measured values from (16).  Version 9.0.2 of the model, combined with the previous anaerobic constraints, overestimated the growth rate but predicted glycerol, ethanol, and CO₂ production relatively well. The same model version, when combined with the updated constraints, failed to predict glycerol production. In contrast, the curated model, version 9.1, combined with the updated anaerobic constraints, predicted all variables within the experimental error, except for ethanol, which was might indicate an experimental underestimation due to stripping of ethanol from the cultivation by the nitrogen sparging that enforced anaerobicity.

**New**

> Figure 1. **Specific growth rate (h⁻¹) and production rates (mmol·gDW⁻¹·h⁻¹) of the main fermentation products predicted by different model versions, compared with the measurements of the batch cultures used during curation (16) (mean ± SD).** Version 9.0.2 of the model, combined with the previous anaerobic constraints, overestimated the growth rate but predicted glycerol, ethanol, and CO₂ production relatively well. The same model version, when combined with the updated constraints, failed to predict glycerol production. In contrast, the curated model, version **Yeast9.1.2**, combined with the updated anaerobic constraints, predicted all variables within the experimental error, except for ethanol, which **was over-predicted by 15%, possibly because of ethanol evaporation (see text)**. [Decimal points in panel a.]

### Figure 2 caption: R2 major 3

**Old**

> Figure 2. Comparison of the metabolic network in anaerobic conditions for Yeast9.0.2 with the original anaerobic constraints (upper values) and Yeast9.1.0 with the updated constraints (lower values). The values are relative fluxes compared to the glucose uptake rate. The outer ellipse represents the cell membrane, the inner stadium shape represents the mitochondrial membrane, and the rounded rectangles represent net transport across the membranes. Abbreviations: Glc, glucose; G6P, glucose-6-phosphate; F6P, fructose-6-phosphate; FbP, fructose-1,6-bisphosphate; DHAP, dihydroxyacetone phosphate; G3P, glycerol-3-phosphate; Gly, glycerol; Ga3P, glyceraldehyde-3-phosphate; Pyr, pyruvate; Hac, acetate; AcCoa, acetyl coenzyme A; AcAld, acetaldehyde; EtOH, ethanol; Oaa, oxaloacetate; Mal, malate; Fum, fumarate; Succ, succinate; SuCoA, succinyl coenzyme A; Cit, citrate; ICit, isocitrate; Akg, α-ketoglutarate; Glu, glutamate; Gln, glutamine.

**New**

> Figure 2. Comparison of the metabolic network in anaerobic conditions for Yeast9.0.2 with the original anaerobic constraints (upper values) and **Yeast9.1.2** with the updated constraints (lower values). The values are relative fluxes compared to the glucose uptake rate. **Values are from the pFBA solution; the flux through the plasma membrane H+-ATPase is not determined by the model (0-2.32 mmol·gDW⁻¹·h⁻¹ at the optimum, by flux variability analysis), because the Na+/H+ antiporter running in reverse with the Ena ATPases can export the same protons.** The outer ellipse represents the cell membrane, [rest unchanged].

### Figure 3 caption: R1 minor 4, R2 major 2, R2 minor 2

**Old**

> Figure 3. Comparison of Growth and Flux Predictions with the Novel Curation. Simulations for anaerobic metabolism in A and C were performed using previous recommendations for anaerobiosis. Compared with the previous version of the model, there was a substantial reduction in prediction error for nitrogen-limited anaerobic growth. The revised model also improved the prediction of flux estimates from stable isotope tracer studies. The introduced modifications enhanced both the R² value and the mean relative error when comparing flux ratios relative to glucose uptake.

**New**

> Figure 3. Comparison of growth and flux predictions of Yeast9.0.2 with the original anaerobic constraints (A, C) and Yeast9.1.2 with the updated anaerobic constraints (B, D). A-B: predicted and measured growth rates in chemostat cultures limited by carbon (circles) or nitrogen (triangles), aerobic (open) or anaerobic (filled). C-D: predicted and measured fluxes in seven 13C-labelling or physiological studies, as absolute values relative to the glucose uptake rate (%); only measured fluxes with a corresponding model reaction are shown (80 in C, 83 in D; Supplementary Table S10). Glucose uptake was set to the measured value, so the glucose points agree by construction; R² and mean relative error are given without them.

### Figure S_d caption: R2 major 1

**Old:** none (new figure).

**New**

> Measured and predicted anaerobic growth of deletion strains. Each strain is shown once; when studies disagreed, the best reported phenotype is shown. Growth was classified from the growth rate relative to the wild type: normal (less than 10% lower), impaired (10 to 95% lower) or no growth (more than 95% lower). Predictions are from Yeast9.1.2 at a glucose uptake of 20 mmol·gDW⁻¹·h⁻¹. The predicted growth rates are 0% lower than the wild type for adh3, ald4, ald5, frd1, gpd1, gpd2, kgd1, osm1 and sdh1; 0.5% lower for ald6 and ald6 ald4 ald5; 2.6% lower for mae1; 11.1% lower for gpd1 gpd2; and 100% lower for frd1 osm1. The measured growth rate is given as a number only for adh3, which is 33% lower than the wild type (0.22 against 0.33 h⁻¹; Bakker et al. 2000); the other studies describe growth qualitatively. Sources per strain are in `data/essentialGenes/anaerobic_deletion_phenotypes.tsv`.

---

## Minor (Reviewer 1)

- l.50-52: the sentence does not say what is benchmarked against what. Proposed (authors to confirm): "The curation of genome-scale metabolic models relies on experimental data and the literature, against which simulations can be benchmarked both qualitatively (for instance, whether a mutant grows) and quantitatively (for instance, growth rates and exchange fluxes)." Nearby: l.44 "involve" → "involves"; l.57 "In recent years" → "in recent years"; l.50 "genome -scale" → "genome-scale".
- l.87: "combability" → "compatibility".
- l.151 / l.162: add "kJ·mol⁻¹" to ΔrG'm.
- "cytoplasmatic" → "cytosolic" (l.154, 171, 177, 276).
- Acknowledgments: remove text duplicated from the ethics statement.
- l.99-101: "glutamine synthase" → "glutamate synthase".
- l.283: r_0252 is carnitine O-acetyltransferase, not a transport reaction (covered by the l.280-284 edit).
- Table 1: Mdh2 ratio 269 (350/1.3); GLT1 specific activity reference is for the E. coli enzyme: replace or mark.
