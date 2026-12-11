# P: oxidative pentose phosphate pathway, NADPH supply and 6-phosphogluconate transport in anaerobic S. cerevisiae

Scope: model change family P in yeast-GEM 9.1.2. The changes are: block r_0466 (Zwf1), r_0091 (Sol3/Sol4) or r_0889 (Gnd1/Gnd2); forbid the forward direction of r_0984 (Rpe1), r_1048 (Tal1/Nqm1), r_1049 or r_1050 (Tkl1/Tkl2); combine with closing 6PG export (r_4458/r_4538) or water/proton export. All organisms are S. cerevisiae unless labelled. "Not opened" means only the abstract or a search snippet was read, not the full text. Model numbers come from the task brief, not from literature.

Model directions, checked in `model/yeast-GEM.yml`: in r_0984 (Ru5P -> X5P), r_1048 (S7P + GAP -> E4P + F6P), r_1049 (X5P + R5P -> GAP + S7P) and r_1050 (X5P + E4P -> F6P + GAP), "forward" is the direction that returns oxPPP carbon to glycolysis. Forbidding forward therefore leaves only pentose synthesis from F6P/GAP. r_0466, r_0091 and r_0889 are already irreversible (lb 0).

## Q1. Phenotypes of zwf1Δ, sol3Δ sol4Δ and gnd1Δ, and anaerobic expression and activity of Zwf1, Sol3/4 and Gnd1

### Takeaway
zwf1Δ is viable: it grows on glucose, with a slow-growth or methionine-auxotrophy phenotype that depends on background and medium. It also grows in oxygen-limited (<5 ppm O2) glucose-containing chemostats, where it secretes about 10× more acetate. Sol3/Sol4 carry the 6-phosphogluconolactonase activity, and even a sol1-4 quadruple mutant is viable. gnd1Δ is lethal or sick on glucose because 6-phosphogluconate accumulates, not because NADPH is missing. The oxPPP enzymes are clearly active anaerobically: 13C-MFA measures oxPPP flux in anaerobic cultures, and GND1/SOL3 are induced under anaerobic NADPH stress. Nothing supports blocking r_0466, r_0091 or r_0889 in the wild-type model.

### Cited Findings
- **zwf1Δ, methionine phenotype:** Grabowska & Chelstowska screened for multicopy suppressors of the methionine requirement of a zwf1Δ strain. ALD6 overexpression restored Met+, and ZMS1, a putative transcription factor, regulates ALD6 expression. J Biol Chem 2003;278:13984-8, PMID 12584194 (abstract only, not opened) — [BioGRID record](https://thebiogrid.org/16415/publication/the-ald6-gene-product-is-indispensable-for-providing-nadph-in-yeast-cells-lacking-glucose-6-phosphate-dehydrogenase-activity.html)
- **zwf1Δ and sol3Δ fitness, aerobic:** In aerobic batch (CEN.PK113-7D background, prototrophic), maximum growth rate relative to wild type was zwf1 0.38 in minimal medium and 0.96 in YPD; sol3 0.71 / 0.94; sol4 0.95 / 0.91; gnd2 0.83 / 0.98. The authors wrote: "Major fitness defects were prominent in mutants of the PP pathway (gnd1, rpe1, sol3, and zwf1), which indicates an increased demand of NADPH for biosynthesis." — [Blank, Kuepfer & Sauer 2005 Genome Biol 6:R49, PMID 15960801, PMC1175969](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **zwf1Δ fluxes, aerobic:** 13C-flux analysis of zwf1Δ found the non-oxidative PPP running in reverse to supply pentose phosphates and E4P, and malic enzyme flux increased significantly, presumably to compensate for NADPH. — [Blank et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **zwf1Δ under near-anaerobic conditions:** A xylose-engineered zwf1Δ strain (TMB3255) was grown in chemostats on 20 g/L glucose plus 20 g/L xylose, sparged with N2 containing <5 ppm O2, at D = 0.06 and 0.12 h-1.
  - It sustained both dilution rates, consuming glucose at 4.0 and 7.3 mmol/g/h.
  - Acetate production rose from 0.04 to 0.36 mmol/g/h at D = 0.06 and from 0.07 to 0.78 at D = 0.12.
  - Glycerol was essentially unchanged: 0.81 vs 0.75 and 1.6 vs 1.8 mmol/g/h.
  - Authors: "The higher acetate yield is an indication of NADPH depletion," and NADPH "occurred mainly via acetate formation."
  - The paper states that "Δzwf1 mutations have no negative side effects with respect to glucose utilization" (citing an earlier reference).
  - Source: [Jeppsson et al. 2002 Appl Environ Microbiol 68:1604-9, PMID 11916674, PMC123863](https://pmc.ncbi.nlm.nih.gov/articles/PMC123863)
- **Enzyme activities in that study:** Control extracts had G6PDH 0.90 U/mg on glucose and 0.95 on xylose, and 6PGDH 0.54 and 0.83. zwf1Δ had G6PDH <0.01 and 6PGDH 0.21. A gnd1 strain (TMB3008) had <0.01 for both. The oxygen regime for the enzyme samples is not stated. — [Jeppsson et al. 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC123863)
- **sol mutants:** Sol3p and Sol4p carry 6Pgl activity, and both genes on multicopy raised activity above wild type. Sol1p and Sol2p have none. A sol1 sol2 sol3 sol4 quadruple mutant is viable, with "very low, if any, 6Pgl activity". Sol4p appears cytosolic. The paper does not report growth of a sol3 sol4 double mutant on glucose. — [Stanford et al. 2004 Genetics 168:117-27, PMID 15454531, PMC1448090](https://pmc.ncbi.nlm.nih.gov/articles/PMC1448090)
- **gnd1Δ:** gnd1Δ had zero growth (lethal) on glucose minimal medium and 0.87 relative growth in YPD. The authors attribute this to a "likely non-stoichiometric effect" (toxicity), not to loss of NADPH. — [Blank et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **gnd1 in the xylose study:** The gnd1 strain was a "glucose-positive revertant", and GND1 deletion "resulted in defective glucose metabolism". — [Jeppsson et al. 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC123863)
- **gnd1 lethality in *K. lactis*, not S. cerevisiae:** gnd1 deletion is lethal, and zwf1 deletion rescues it, indicating that 6-phosphogluconate accumulation causes the lethality. Search snippet only; not opened, and attribution to this PMC record is unverified. — [K. lactis PPP study, PMC11817168](https://pmc.ncbi.nlm.nih.gov/articles/PMC11817168/)
- **Anaerobic expression and induction:** In anaerobic batch fermentation (fermentation locks, 2× SD with 10% glucose, wine-derived strain 59A), NADPH demand was raised with an NADPH-dependent Bdh1 variant plus acetoin. ZWF1 was not transcriptionally regulated. GND1 and SOL3 were induced at 200 and 300 mM acetoin, and TAL1 and TKL1 at 300 mM. — [Celton et al. 2012 BMC Genomics 13:317, PMID 22805527, PMC3431268](https://pmc.ncbi.nlm.nih.gov/articles/PMC3431268)
- **NAD+-linked 6PGDH replacing Gnd1/Gnd2:** CEN.PK strains with gnd2Δ gnd1::gndA (NAD+-dependent 6PGDH) grew anaerobically on glucose at 0.30 h-1 vs 0.32 h-1 for the reference. NADPH supply was therefore not limiting even when the Gnd step makes NADH instead of NADPH. — [Papapetridis et al. 2016 Microb Cell Fact 15:67, PMID 27118055, PMC5574463](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574463)

### Inferences
- The model wild type with oxPPP blocked (viable at 84% growth, NADPH from Ald6, about 2.2 mmol/gDW/h acetate) qualitatively reproduces real zwf1Δ physiology. Jeppsson's zwf1Δ secreted 0.78 mmol acetate/g/h out of about 8.6 mmol sugar/g/h, roughly 9 per 100 sugar; the model gives 2.2/20 = 11 per 100 glucose. So this part of the model is biologically sound and is not a target for curation.
- Blocking r_0466, r_0091 or r_0889 would turn the wild-type model into a zwf1, sol or gnd mutant. That contradicts measured anaerobic oxPPP flux (Q2) and the presence and activity of these enzymes.
- Blocking r_0889 alone (Gnd) is the most problematic option. Real gnd1Δ is sick or lethal because 6PG accumulates, so the model would need 6PG export to remain feasible. This is presumably why the change is paired with closing r_4458/r_4538.

### Gaps
- I found no paper reporting anaerobic growth rates of zwf1Δ, sol3Δ sol4Δ or gnd1Δ on glucose alone in strictly anaerobic batch cultures. Jeppsson 2002 is oxygen-limited (<5 ppm O2), uses glucose + xylose, and is a chemostat.
- The Snoek & Steensma 2006 deletion-library screen (24 genes essential only anaerobically) was not opened, so I could not check whether any PPP gene is on that list. The screen is mentioned in [PMC2895221](https://pmc.ncbi.nlm.nih.gov/articles/PMC2895221).
- No anaerobic-specific Zwf1 or Gnd enzyme activities were found. Papapetridis 2016 assayed aerobic shake-flask extracts only.
- Spontaneous (non-enzymatic) hydrolysis of 6-phosphogluconolactone is not addressed by Stanford 2004 and was not sourced here.

## Q2. Measured oxPPP flux in anaerobic glucose-grown S. cerevisiae, and NADPH demand

### Takeaway
Anaerobic 13C-MFA puts oxPPP (G6PDH) flux at about 5% of glucose uptake (CEN.PK, chemostat and batch) to 11% (wine strain, batch). Under an imposed anaerobic NADPH sink it can rise about 3-fold, to about 33 per 100 glucose. The model wild type (about 6.8%) sits inside the measured range. The model double mutant (about 20%) is above unperturbed wild-type values but within demonstrated anaerobic oxPPP capacity. Measured NADPH requirements for biomass are about 9-12 mmol/g dry weight.

### Cited Findings
- **Jouhten 2008, design:** CEN.PK113-1A in glucose-limited chemostats, D = 0.1 h-1, with 20.9, 2.8, 1.0, 0.5 or 0% O2. At 0% O2 glucose uptake was 6.30 ± 0.25 and 6.58 ± 0.16 mmol/gDW/h. Acetate production was 0.00 in all conditions. — [Jouhten et al. 2008 BMC Syst Biol 2:60, PMID 18613954, PMC2507709](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709)
- **Jouhten 2008, PPP results:**
  - "The relative flux from G6P to the PPP pathway decreased as the oxygen provision was reduced", while "the specific flux through the oxidative branch of the PPP remained relatively constant".
  - The upper bound for the fraction of PEP derived from the PPP was 30-34% at 20.9% O2 and 4 ± 4 to 4 ± 5% at 0% O2.
  - Transaldolase flux "was low in anaerobic cultures".
  - Source: [Jouhten et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709)
- **Jouhten 2008, values from Figure 2:** As transcribed into yeast-GEM's `data/physiology/flux_data_anaerobic.tsv` (relative to glucose = 100): G6P -> P5P 5; G6P -> F6P 88; transketolase 1; transaldolase 2; acetate 2. I did not read Figure 2 directly.
- **Jouhten 2008, NADPH:**
  - "NADPH production of the oxidative PPP in the aerobic cultivations was approximately 6 mmol g biomass-1", while "approximately 9 mmol g biomass-1 would be needed".
  - "Thus one third of the NADPH required must have been produced in pathways other than the PPP."
  - "The relative flux to the PPP appeared to be mainly determined by the NADPH requirement for biomass synthesis", and the requirement "may have been lower in the lower oxygenation conditions".
  - Source: [Jouhten et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709)
- **Celton 2012, control fluxes (anaerobic batch):** Glucose uptake 17.8 mmol/gDW/h; PPP 11.4 ± 0.9; Ald6 2.4; acetate 2.1; glycerol 17.8. The units in Table 2 are not explicit. yeast-GEM's `flux_data_anaerobic.tsv` treats them as per 100 glucose, which gives PPP = 11.4% of uptake. — [Celton et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3431268)
- **Celton 2012, with NADPH sink:**
  - With 100, 200 and 300 mM acetoin, PPP rose to 18, 26 and 33.0 ± 1.4 (1.6-, 2.4- and 2.9-fold).
  - Ald6 flux rose to 3.8, 4.2 and 5.6, and acetate to 3.6, 4.0 and 5.5.
  - Glycerol fell from 17.8 to 13.7.
  - Per the earlier model-based estimate, oxPPP and Ald6 supply about 80% and 20% of the extra NADPH. The model predicts PPP "saturation" at the highest demand. ATP fell 1.6-fold at that demand.
  - Source: [Celton et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3431268)
- **Wasylenko & Stephanopoulos 2015 (anaerobic glucose batch, xylose-isomerase strain):** As transcribed into yeast-GEM's `flux_data_anaerobic.tsv`: glucose 13.49 mmol/gDW/h; G6P -> Ru5P 0.68 (5.0%); Ru5P -> X5P 0.38; Ru5P -> R5P 0.30; acetate 0.74. Paper not opened. — [Wasylenko & Stephanopoulos 2015 Biotechnol Bioeng 112:470-83, PMC4801006](https://pmc.ncbi.nlm.nih.gov/articles/PMC4801006)
- **Frick & Wittmann 2005 (aerobic comparison, not anaerobic):** In glucose-limited chemostats, G6PDH flux was 53.7-55.4% of uptake at D = 0.15, 28.1-31.2% at 0.30 and 14.5-15.5% at 0.40 h-1. Anabolic NADPH demand was 10.1, 11.2 and 12.0 mmol/g CDW. oxPPP covered about 110%, 60% and 30% of the NADPH. The authors propose Ald6/Ald5 as the extra cytosolic source in fermentative growth. — [Frick & Wittmann 2005 Microb Cell Fact 4:30, PMID 16269086, PMC1291395](https://pmc.ncbi.nlm.nih.gov/articles/PMC1291395)
- **Gombert 2001 (aerobic):** 16.2 per 100 glucose entered the PPP in batch vs 44.2 in chemostat. Search snippet only; attribution to Gombert et al. 2001 J Bacteriol is inferred from the result list, not opened. — [PMC95019](https://pmc.ncbi.nlm.nih.gov/articles/PMC95019/)
- **Bruinenberg 1983 (theoretical):** The NADPH requirement for yeast biomass "depends strongly on the carbon and nitrogen sources", and NADPH production costs ATP. Abstract only; no numbers retrieved. — [Bruinenberg, van Dijken & Scheffers 1983 J Gen Microbiol 129:953-64, doi:10.1099/00221287-129-4-953](https://doi.org/10.1099/00221287-129-4-953)

### Inferences
- **Model wild type:** The oxPPP makes 2 NADPH per G6P oxidised (Zwf1 + Gnd). The model's 2.7 mmol NADPH/gDW/h at 20 mmol glucose/gDW/h therefore means G6PDH ≈ 1.35, or 6.8% of uptake. That lies between the measured anaerobic values (5% Jouhten, 5.0% Wasylenko, 11.4% Celton).
- **Model double mutant:** 8.1 mmol NADPH/gDW/h means G6PDH ≈ 4.05, or 20% of uptake. This is above unperturbed wild-type values but below the 33 per 100 glucose that Celton measured anaerobically under an NADPH sink. The literature shows no hard capacity limit that a structural block could encode; the 20% oxPPP flux in the double mutant is physiologically achievable.
- **Measured anaerobic NADPH supply:** From Jouhten's numbers (5% of about 6.4 mmol/g/h at μ = 0.1), oxPPP NADPH is about 0.64 mmol/gDW/h, or roughly 6 mmol/g biomass. This is consistent with an NADPH demand of about 6-12 mmol/g, with the remainder from Ald6 and other sources. This is my calculation, not a reported value.

### Gaps
- Nissen et al. 1997 (anaerobic glucose-limited chemostats, Microbiology 143:203-18) was not opened. yeast-GEM's data file holds only exchange fluxes from it, not a PPP value.
- Maaheimo 2001, Fiaux 2003 and Wiebe 2008 anaerobic METAFoR data were not retrieved.
- Gombert 2001 and van Winden 2005 were aerobic and were not opened in full.
- I did not read Jouhten's Figure 2 directly; the 5% value comes from yeast-GEM's transcription of it.
- The units of Celton's Table 2 are ambiguous.

## Q3. Ald6 as NADPH source, zwf1Δ ald6Δ synthetic lethality, and other NADPH sources (Idp2, Mae1, Pos5/Utr1)

### Takeaway
Ald6 is the main cytosolic NADPH source besides Zwf1 on glucose and the main source of anaerobic acetate. ald6Δ removes nearly all anaerobic acetate but costs only about 9% of anaerobic growth rate in CEN.PK. The reported zwf1Δ ald6Δ lethality (2003) was later qualified: the double mutant is viable but grows slowly on glucose. Idp2 rescues on non-fermentable carbon sources. Pos5 is mitochondrial and Utr1 makes NADP+, not NADPH, so the cytosol has no native NADH -> NADPH route on glucose.

### Cited Findings
- **Grabowska 2003:** A zwf1Δ ald6Δ double disruption was reported not viable, and Ald6p was called "indispensable" for NADPH in zwf1 cells. PMID 12584194 (abstract only, not opened). — [BioGRID record](https://thebiogrid.org/16415/publication/the-ald6-gene-product-is-indispensable-for-providing-nadph-in-yeast-cells-lacking-glucose-6-phosphate-dehydrogenase-activity.html)
- **Minard & McAlister-Henn 2005 (qualifies Grabowska):** zwf1Δ ald6Δ can be constructed when tetrads are dissected on lactate, a non-fermentable carbon source. On glucose it grows slowly but does not lose viability. The earlier zwf1Δ idp2Δ mutant loses viability on acetate or oleate. J Biol Chem 2005;280:39890-6, doi:10.1074/jbc.M509461200, PMID 16179340. Abstract text via search snippets only; not opened. — [SGD reference](https://www.yeastgenome.org/reference/16179340)
- **Ald6 in anaerobic glucose growth:** In anaerobic glucose growth acetate comes mainly from cytosolic Ald6p and mitochondrial Ald5p. Loss of Ald6p is partly compensated by Ald4p (ALD4 transcriptionally activated). Ald2 and Ald3 have no effect on acetate, and an unknown pathway compensates in ald4 ald5 ald6. Abstract only; not opened. — [Saint-Prix, Bonquist & Dequin 2004 Microbiology 150:2209-20, PMID 15256563](https://biostat.wisc.edu/bmi776/text-data/abstracts/15256563)
- **ALD6 in wine fermentation:** ald6 lowered acetate from 0.87 to 0.36 g/L and raised glycerol from 6.6 to 7.8 g/L. ald6 ald4 gave acetate 0.28 g/L and glycerol 9.5 g/L, with slower fermentation. Ald6p's Km for NAD is 170 times higher than for NADP (cited by the authors). — [Remize, Andrieu & Dequin 2000 Appl Environ Microbiol 66:3151-9, PMID 10919763, PMC92127](https://pmc.ncbi.nlm.nih.gov/articles/PMC92127)
- **ald6Δ in CEN.PK, anaerobic batch (20 g/L glucose):**
  - Growth was 0.29 vs 0.32 h-1, and acetate fell from 1.50 to <0.05 mmol/g biomass. Glycerol yield was unchanged (0.106 vs 0.105 g/g).
  - With NAD-linked 6PGDH plus ald6Δ, growth fell to 0.26 h-1 and glycerol yield rose 39%, attributed to "a limited capacity of NADPH formation in the absence of both Ald6 and NADP+-dependent 6-PGDH".
  - The authors cite earlier work that Ald6 supplies about 20% of NADPH demand in wild type.
  - Source: [Papapetridis et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574463)
- **Cytosolic NADPH and NAD kinases:**
  - "the major sources of NADPH appear to be cytosolic NADP+-dependent dehydrogenases" (Zwf1p, Ald6p, Idp2p). "Cytosolic NADP+ is mainly produced by Utr1p, but not by Yef1p."
  - The major mitochondrial NADPH source is Pos5p; "the mitochondrial NADH kinase reaction is dispensable".
  - Mae1p is dispensable for mitochondrial NADPH, and Ald4p is important when Pos5 is absent. The utr1 yef1 pos5 triple mutant is lethal.
  - Source: [Miyagi, Kawai & Murata 2009 J Biol Chem 284:7553-60, PMID 19158096, PMC2658050](https://pmc.ncbi.nlm.nih.gov/articles/PMC2658050)
- **Malic enzyme:** Malic enzyme flux increased in zwf1Δ during aerobic glucose growth. — [Blank et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **Engineered cytosolic NADH kinase:** Overexpressing POS5 targeted to the cytosol redirected carbon to ethanol and acetate during anaerobic glucose growth. This is engineered, not native. Abstract only. — [Hou et al. 2009 Appl Microbiol Biotechnol 82:909-19, doi:10.1007/s00253-009-1900-4](https://research.chalmers.se/en/publication/92040)

### Inferences
- In the model, Ald6 supplies 2.4 mmol NADPH/gDW/h with 2.2 acetate when oxPPP is blocked. This matches real zwf1Δ, which compensates through Ald6-type acetate formation. The model's assumption that Ald6 is the main backup is supported.
- In the model double mutant, NADPH from Ald6 costs NADH. That arises because acetaldehyde diverted to acetate is not reduced to ethanol, a plain stoichiometric consequence. It does not support blocking oxPPP.
- Real biology indicates no native cytosolic transhydrogenase or NADH kinase on glucose, so the model should not contain one either. Checking that is outside family P.

### Gaps
- The Minard 2005 and Grabowska 2003 full texts were not opened, so the growth rates of zwf1Δ ald6Δ on glucose and whether those were tested anaerobically are unknown.
- Idp2 expression on anaerobic glucose (glucose repression) was not sourced.
- The anaerobic contribution of Mae1 was not sourced.

## Q4. Do the non-oxidative PPP enzymes run in both directions in vivo? Any basis for irreversibility?

### Takeaway
Yes, they run in both directions. 13C-MFA shows net forward flux (pentose -> F6P/GAP) whenever oxPPP flux exceeds pentose demand, including small forward fluxes anaerobically. It shows reverse flux (F6P/GAP -> pentoses and E4P) in zwf1Δ. Transketolase exchange (back-flux) is substantial. tkl1Δ tkl2Δ is auxotrophic for aromatic amino acids, which shows transketolase is needed for E4P. No source supports making r_0984, r_1048, r_1049 or r_1050 irreversible.

### Cited Findings
- **Frick & Wittmann 2005 (aerobic chemostats):**
  - Net transaldolase flux was 18.3-18.9, 9.7-10.7 and 5.1-5.4% of glucose uptake at D = 0.15, 0.30 and 0.40. Transketolase 1 had the same values; transketolase 2 was 15.9-16.6, 7.9-9.1 and 3.6-4.0%.
  - Transketolase 1 back-flux reversibility was 2.1-4.0, 20.7-36.4 and 2.1-2.9.
  - "Substantial carbon is recycled from the PPP into glycolysis."
  - Source: [Frick & Wittmann 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1291395)
- **Anaerobic forward fluxes:**
  - Jouhten 0% O2, per 100 glucose (yeast-GEM transcription): transketolase 1, transaldolase 2. Also "Higher fractions of pentose phosphates showing the reversible action of a transketolase reaction" at lower oxygen. — [Jouhten et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709)
  - Wasylenko anaerobic glucose: Ru5P -> X5P 0.38 mmol/gDW/h, i.e. the epimerase forward direction. — [PMC4801006](https://pmc.ncbi.nlm.nih.gov/articles/PMC4801006) (values via yeast-GEM data file; not opened)
- **Reverse direction in zwf1Δ:** "the non-oxidative PP pathway ran in reverse to supply pentose 5-phosphate and erythrose 4-phosphate." — [Blank et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **Riboneogenesis:**
  - Sedoheptulose-1,7-bisphosphatase Shb17 "thermodynamically drives ribose biosynthesis" from glycolytic intermediates and supplies about 20% of S7P in minimal medium. Its flux rises about 50% in zwf1Δ and quadruples in tal1Δ nqm1Δ.
  - "Flux through Shb17 is high when demand for ribose exceeds that for reducing power."
  - Transketolase "is itself sufficient to make ribose by converting F6P and GAP to Xu5P and E4P."
  - The authors call net direction in the non-oxidative PPP "poorly understood".
  - Source: [Clasquin et al. 2011 Cell 145:969-80, PMID 21663798, PMC3163394](https://pmc.ncbi.nlm.nih.gov/articles/PMC3163394)
- **Transketolase mutants:** tkl1Δ tkl2Δ is viable but auxotrophic for aromatic amino acids, because transketolase is indispensable for E4P. TKL2 alone has no significant phenotype. — [Schaaff-Gerstenschläger et al. 1993 Eur J Biochem 217:487-92 (abstract via BioGRID; not opened)](https://thebiogrid.org/35504/publication/tkl2-a-second-transketolase-gene-of-saccharomyces-cerevisiae-cloning-sequence-and-deletion-analysis-of-the-gene.html)
- **Fitness of non-oxidative PPP mutants (aerobic):** rpe1Δ 0.33 in minimal medium and 0.94 in YPD; tal1Δ 0.89 / 0.94. — [Blank et al. 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)
- **Xylulose fermentation:** The non-oxidative PPP partly controls the xylulose (forward-direction) fermentation rate. The strain was XR/XDH-engineered TMB3001. Abstract only. — [Johansson & Hahn-Hägerdal 2002 FEMS Yeast Res](https://lup.lub.lu.se/record/308925)

### Inferences
- Forbidding the forward direction would force all oxPPP carbon into pentose and E4P demand. Its main effect would be to cap oxPPP flux at biosynthetic pentose demand. That is structural in form but works as a flux cap in effect, and it contradicts the measured forward fluxes (aerobic 4-19%, anaerobic 1-3% of glucose) and transketolase reversibility.
- The memory rule on class-wide curation would also require all four reactions (r_0984, r_1048, r_1049, r_1050) to be treated together, which deepens the conflict with the 13C data.

### Gaps
- No anaerobic 13C study was found that reports transketolase/transaldolase exchange fluxes for a zwf1Δ strain.
- Senac & Hahn-Hägerdal 1990, on xylulose fermentation by non-engineered S. cerevisiae, was not opened because PMC served a CAPTCHA.

## Q5. Does S. cerevisiae excrete 6-phosphogluconate or have a 6PG transporter? Origin of r_4458 and r_4538

### Takeaway
I found no report of 6PG excretion or of a plasma-membrane 6PG transporter in S. cerevisiae. The gene-less r_4458 (6PG/H+ symport) and r_4538 (6PG exchange) entered yeast-GEM in August 2018 (Biolog update, PR #149) to explain Biolog growth on 6PG as a phosphorus source. Secreted acid phosphatases such as Pho5 hydrolyse phosphomonoesters outside the cell, which explains that growth more simply. Closing 6PG export is the one family P element with real support, from absence of evidence plus a better alternative explanation.

### Cited Findings
- **Provenance in yeast-GEM:**
  - `model/yeast-GEM.yml` notes for r_4458: "added after the Biolog update (PR #149); seed:rxn05482;6-phospho-D-gluconate_P Source", confidence_score 1.0, bounds -1000/1000.
  - r_4538 has bounds 0/1000, i.e. secretion only by default.
  - The first commit containing r_4458 is `ecadfcc` (2018-08-26, FEIRANL, "feat-rxn: add new rxns into model"), sourced from `data/.deprecated/modelCuration/Biolog_newRxnProp.tsv` (MNXR95102).
  - Source: local repository, `C:/Work/GitHub/yeast-GEM`.
- **Biolog data:** `data/physiology/Biolog_Substrate.tsv` lists "6-Phospho-Gluconic Acid, P source, Biolog G, model G". Almost every organophosphate on the phosphorus-source plate also scores G (G6P, G1P, mannose-6P, glucosamine-6P, 2- and 3-phosphoglycerate, PEP, nucleotide 2'/3'/5'-monophosphates, phosphoserine/threonine/tyrosine and others). The exceptions are mainly cyclic 3',5'-nucleotides, phosphonates and 2-deoxyglucose-6P. — local repository file
- **Pho5:** Pho5 is a "Repressible acid phosphatase" (EC 3.1.3.2) that hydrolyses a phosphate monoester to an alcohol plus Pi. It is secreted, induced by phosphate starvation and repressed by Pi, and "Partially mediates extracellular nucleotide derived phosphate hydrolysis" (PMIDs 16278456, 3537710, 6300772). — [UniProt P00635](https://rest.uniprot.org/uniprotkb/P00635.txt)
- **Issue #434 (yeast-GEM, edkerk, 24 Nov 2026):**
  - The 9.1.0 curation (PR #386) made all proton symporters import-only.
  - 6-phospho-D-gluconate (r_4458) is in the list of 23 metabolites with no measured excretion, and nine of those are phosphorylated intermediates or nucleotide monophosphates "which are intracellular".
  - Source: [yeast-GEM issue #434](https://github.com/SysBioChalmers/yeast-GEM/issues/434)
- **Commit `42c41e3` (PR #435, 2026-12-03):** Restored the 9.0.2 bounds (-1000/1000) of 89 symporters, explicitly including r_4458. Its dead-end report shows s_4155 (6PG[e]) as "never produced" before the fix. The 6PG export route therefore existed from 2018 to 9.0.2, was closed in 9.1.0, and was reopened in December 2026. — local repository, `git show 42c41e3`
- **Literature search:** Searches for 6PG excretion or plasma-membrane transport in S. cerevisiae returned nothing relevant. Results covered only Pho5 and phosphate transporters. — [search results, e.g. PMC1287867](https://pmc.ncbi.nlm.nih.gov/articles/PMC1287867)

### Inferences
- **Export direction:** Restricting r_4458 to import-only or removing export is well supported. Removing r_4458/r_4538 and representing Biolog phosphorus-source use as extracellular phosphatase hydrolysis (6PG[e] -> gluconate[e] + Pi[e]) would be better still. This would also apply class-wide to the other Biolog phosphoester symporters.
- **Sufficiency:** Closing 6PG export alone does not block oxPPP. It only removes a Zwf1 -> Sol -> export "NADPH without CO2" shunt. Per the brief, it is paired with oxPPP blocks to kill the double mutant, and those blocks are not supported.

### Gaps
- PR #149's own discussion and original Biolog data source were not opened online. Local files only were used.
- No direct test (e.g., pho5Δ on 6PG as phosphorus source) was found.

## Q6. Literature combining gpd1/gpd2 deletions with zwf1 or ald6 deletions, or NADPH effects in glycerol-deficient strains

### Takeaway
No study combining gpd1Δ gpd2Δ with zwf1Δ was found. The closest is Papapetridis 2016: a glycerol-negative gpd1Δ gpd2::eutE strain with ald6Δ and an NAD+-linked 6PGDH grew anaerobically (0.20 h-1), but only with acetate supplied as an external electron acceptor. The gpd1Δ gpd2Δ anaerobic defect is a redox (NADH) problem rescued by NADH sinks such as acetoin. No source points to NADPH supply (oxPPP) as the cause.

### Cited Findings
- **Björkqvist 1997:** gpd1Δ gpd2Δ grows at about half the parental rate aerobically. It shows a drastic drop in fermentation rate on shift to anaerobic conditions. Acetoin restores CO2 evolution to or above aerobic levels by acting as an electron acceptor (reduced to butanediol). "Glycerol formation is necessary as a redox sink" anaerobically. Abstract only; not opened. — [Björkqvist et al. 1997 Appl Environ Microbiol 63:128-32, PMID 8979347, PMC168310](https://pmc.ncbi.nlm.nih.gov/articles/PMC168310)
- **Papapetridis 2016 strains (anaerobic, 20 g/L glucose + 3 g/L acetic acid):**
  - IMX888: gpd1Δ gpd2::eutE.
  - IMX860: gnd2Δ gnd1::gndA ald6Δ gpd1Δ gpd2::eutE. It grew at 0.20 h-1 vs 0.28 for the reference, with ethanol yield 0.489 g/g and acetate consumption 8.90 mmol/g biomass, about 44% higher EutE-dependent acetate reduction than IMX888.
  - Without NADP+-6PGDH and Ald6, NADPH came only from Zwf1 and other minor sources, and the glycerol-free strain still grew.
  - Source: [Papapetridis et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574463)
- **Papapetridis 2017:** Inactivating both GPD1 and GPD2 "has been reported to abolish anaerobic growth". Search snippet; not opened. — [Papapetridis et al. 2017 Biotechnol Biofuels, doi:10.1186/s13068-017-0791-3](https://biotechnologyforbiofuels.biomedcentral.com/track/pdf/10.1186/s13068-017-0791-3)
- **Celton 2012:** Raising anaerobic NADPH oxidation (NADPH-Bdh1 plus acetoin) increased oxPPP up to about 2.9-fold and Ald6/acetate about 2.3-2.6-fold, while glycerol fell from 17.8 to 13.7. The model (not measured) suggested a glycerol-DHA cycle transfers NADH to NADPH at the highest demand. — [Celton et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3431268)

### Inferences
- Real anaerobic cells can raise oxPPP flux about 3-fold when an NADPH sink exists. Without an external acceptor, the real gpd1Δ gpd2Δ mutant still fails. This suggests the model's false-positive growth comes from its NADH-reoxidising threonine-pathway route (its capacity, cofactor specificity or product fate), not from excess oxPPP capacity. That route belongs to another change family.

### Gaps
- Guadalupe Medina et al. 2010 (gpd1Δ gpd2Δ plus mhpF, anaerobic growth only with acetate) and Nissen et al. 2000 (anaerobic batch of gpd mutants) were not opened.
- No paper was found measuring threonine or glycine excretion or PPP flux in gpd1Δ gpd2Δ.

## Q7. Overall verdict on each family P change

### Takeaway
None of the oxPPP blocks (r_0466, r_0091, r_0889) or forward-direction bans on the non-oxidative PPP (r_0984, r_1048, r_1049, r_1050) has biological support. All contradict measured anaerobic 13C fluxes and mutant phenotypes. Closing 6PG export (r_4458 reverse / r_4538) is supported but insufficient on its own. Closing water or proton export has no biological basis; I did not source this point.

### Cited Findings
- **Block r_0466 (Zwf1): against.** Measured anaerobic oxPPP flux is 5-11% of glucose ([Jouhten 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709); [Celton 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3431268)). zwf1Δ is viable with an acetate (Ald6) bypass ([Jeppsson 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC123863)).
- **Block r_0091 (Sol3/Sol4): against.** Lactonase activity is present, and even the sol1-4 quadruple mutant is viable ([Stanford 2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC1448090)). sol3Δ fitness is 0.71 in minimal medium ([Blank 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)).
- **Block r_0889 (Gnd1/Gnd2): against.** gnd1Δ toxicity on glucose comes from 6PG accumulation, not loss of NADPH ([Blank 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969); [Jeppsson 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC123863)). NAD-linked 6PGDH strains grow anaerobically at 94% of wild type ([Papapetridis 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5574463)).
- **Forbid forward r_0984, r_1048, r_1049, r_1050: against.** Net forward flux is measured ([Frick & Wittmann 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1291395); [Jouhten 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2507709)). Reverse flux occurs in zwf1Δ ([Blank 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1175969)). Transketolase makes ribose from F6P/GAP ([Clasquin 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3163394)).
- **Close 6PG export (r_4458 reverse, r_4538): supported, weak and indirect.** There is no excretion or transporter evidence ([issue #434](https://github.com/SysBioChalmers/yeast-GEM/issues/434)). The Biolog phosphorus-source growth that justified the reaction is explained by secreted Pho5 phosphomonoesterase ([UniProt P00635](https://rest.uniprot.org/uniprotkb/P00635.txt)).

### Inferences
- **What family P can deliver:** At most a removal or import-only restriction of r_4458, ideally replaced by extracellular phosphatase hydrolysis and applied class-wide to the Biolog phosphoester symporters. It cannot deliver a justified structural fix for gpd1Δ gpd2Δ.
- **Why the oxPPP blocks "work":** They kill the model double mutant only by making the wild type a zwf1/gnd mutant. That moves the wild type away from measured anaerobic fluxes.

### Gaps
- No literature was collected on water or proton export. S. cerevisiae is generally known to export protons through the plasma-membrane H+-ATPase and to exchange water freely, but this was not sourced here.
