# The gpd1Δ gpd2Δ phenotype benchmark, family E (ethanol formation and export) and family Other (Pdc and maintenance ATP)

Scope: S. cerevisiae only, unless marked. Access status of each source: **[FT]** full text read (partly, where noted); **[ABS]** abstract only; **[DB]** database record; **[SGD]** SGD curated locus summary; **[SNIPPET]** seen only as a search-result snippet, not opened. Model facts (yeast-GEM 9.1.2 in this repo) describe the model and its modelling conventions. They are not biological evidence.

Model state checked in `model/yeast-GEM.yml`:

| Reaction | Name | Bounds | Gene rule |
|---|---|---|---|
| r_2115 | alcohol dehydrogenase, (acetaldehyde to ethanol) | lb 0, ub 1000 | `YBR145W or YOL086C` (ADH5 or ADH1); pubmed 12499363; confidence 3 |
| r_0163 | alcohol dehydrogenase (ethanol to acetaldehyde) | lb 0, ub 1000 | `YMR303C` (ADH2) |
| r_1762 | ethanol transport, cytosol to extracellular | lb −1000, ub 1000 | none; confidence 0 |
| r_1761 | ethanol exchange | lb 0, ub 1000 | none |
| r_0959 | pyruvate decarboxylase | lb 0, ub 1000 | `YGR087C or YLR044C or YLR134W` (PDC6, PDC1, PDC5); confidence 2 |
| r_4046 | non-growth associated maintenance reaction | lb 0.7, ub 0.7 (fixed) | none; ATP + H2O → ADP + phosphate + H+ |

Three further model facts, from a scan of every reaction that carries cytosolic (s_0680) or extracellular (s_0681) ethanol. r_2115 is the only reaction that reduces acetaldehyde to ethanol; the reverse direction is a separate reaction (r_0163) with a different gene rule. r_1762 is the only reaction that moves ethanol between cytosol and extracellular space. r_1761 is the only ethanol exchange. The remaining cytosolic ethanol reactions are ester synthesis and ester hydrolysis (r_0159, r_0369, r_4711 to r_4721).

---

## Verdict per option

### Takeaway
Both families remove reactions that carry the main anaerobic catabolic flux of wild-type yeast, and both are contradicted. The real gpd1Δ gpd2Δ mutant keeps intact PDC1, PDC5, PDC6, ADH1 and ADH5 genes and still dies anaerobically, so neither family describes its lesion. Three measurements make this concrete. The anaerobic double mutant stops forming ethanol as well as growing (Björkqvist 1997, Fig. 7), so ethanol formation is a consequence of the block and not its cause. A Pdc-negative strain carrying a heterologous lactate dehydrogenase, which keeps a complete redox-balanced fermentation route, still cannot grow anaerobically (van Maris 2004b). The measured anaerobic maintenance requirement is about 1 mmol ATP per gram of biomass per hour (Boender 2009), which is higher than the 0.7 the model fixes, so setting r_4046 to zero moves the parameter away from the measurement rather than toward it.

### Cited Findings
| Option | Verdict | Key evidence |
|---|---|---|
| r_2115 block (acetaldehyde + NADH → ethanol; ADH5 or ADH1) | **Contradicted** | Adh1 is the only isoenzyme that efficiently reduces acetaldehyde to ethanol, and strains without ADH1 make glycerol as a major product plus acetaldehyde ([de Smidt et al. 2012, DOI 10.1111/j.1567-1364.2011.00760.x](https://doi.org/10.1111/j.1567-1364.2011.00760.x)) [FT]. In adh0 cells the residual ethanol comes from mitochondrial acetaldehyde dismutation and stops at once under antimycin A, so it requires electron transport and cannot run anaerobically ([Drewke et al. 1990, PMID 2193925](https://doi.org/10.1128/jb.172.7.3909-3917.1990)) [ABS]. The acetaldehyde rescue that defines the gpd1Δ gpd2Δ lesion depends on this reduction ([Ansell et al. 1997](https://link.springer.com/article/10.1093/emboj/16.9.2179)) [FT] |
| r_1762 forbid forward (ethanol transport out of the cell, no gene) | **Contradicted** | Ethanol permeates the plasma membrane by simple diffusion, with first-order uptake and outflow kinetics that are insensitive to structural analogues, to pH changes and to amino-group and thiol-group reagents; intracellular and medium concentrations were similar under all conditions tested ([Guijarro & Lagunas 1984, PMID 6389514](https://doi.org/10.1128/jb.160.3.874-878.1984)) [ABS]. An independent method based on [14C]sorbitol exclusion found extracellular ethanol less than or equal to intracellular ethanol, with no accumulation during the most active stages of batch fermentation ([Dombek & Ingram 1986, PMID 3513699](https://pmc.ncbi.nlm.nih.gov/articles/PMC238838/)) [ABS] |
| r_1761 block (ethanol exchange) | **Contradicted** | Same evidence. Ethanol is the main anaerobic product of the organism, at 0.36 to 0.38 g per g glucose in the parent and in all three gpd mutants ([Björkqvist et al. 1997, Table 1](https://journals.asm.org/doi/epdf/10.1128/aem.63.1.128-132.1997)) [FT] |
| r_0959 block (pyruvate decarboxylase; PDC1, PDC5, PDC6) | **Contradicted** | Without pyruvate decarboxylase the cell has no route to reoxidise cytosolic NADH other than respiration ([van Maris et al. 2004a, Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC321313/)) [FT]. A Pdc-negative strain that restores a redox-balanced, ATP-yielding fermentation through a heterologous lactate dehydrogenase still cannot grow anaerobically ([van Maris et al. 2004b](https://pmc.ncbi.nlm.nih.gov/articles/PMC404449/)) [FT] |
| r_4046 block (non-growth-associated maintenance set to zero) | **Contradicted** | The measured anaerobic maintenance coefficient is 0.50 mmol glucose per gram of biomass per hour, which the authors convert to 1 mmol ATP per gram of biomass per hour ([Boender et al. 2009](https://repository.tudelft.nl/file/File_344fc2d1-e096-4cb8-ae27-7293f92cde2b)) [FT] |

### Inferences
- The benchmark that families E and Other must reproduce has four parts, each from a source read in full: anaerobic gpd1Δ gpd2Δ does not grow in defined medium and does not grow in rich YPD medium either (Ansell 1997); the aerobic double mutant grows at 0.27 h⁻¹ against 0.51 h⁻¹ for the parent (Björkqvist 1997); 10 mM acetaldehyde or 0.5 g/L acetoin restores anaerobic metabolic activity and growth (Ansell 1997; Björkqvist 1997); and 2 g/L acetate restores anaerobic growth at 0.14 h⁻¹ when E. coli mhpF is expressed, but not without it (Guadalupe Medina et al. 2010).
- Blocking r_2115 or r_1762 in the model removes the wild type's ability to ferment, since each is the only reaction of its kind in the network (model facts above). That contradicts the organism, whose defining property is fast anaerobic growth on glucose.
- The real double mutant keeps both genes of the r_2115 rule and all three genes of the r_0959 rule. Any change that kills the knockout by removing these reactions therefore acts on a part of metabolism that is intact in the strain being modelled.

### Gaps
- No anaerobic growth test of an adh1Δ or adh0 strain was found in a source that could be opened. The de Smidt 2012 cultures are aerobic, and the Drewke 1990 abstract reports aerobic glucose growth.
- The full text of Guijarro & Lagunas 1984 could not be retrieved. PubMed Central serves the article as scanned page images and a PDF behind a download challenge; the abstract was read in full.

---

## Q1. Ansell et al. 1997: strains, media, growth, NADH and the acetaldehyde rescue

### Takeaway
The full text was read through the Springer copy of the EMBO Journal article. Strains are an isogenic tetrad in the W303-1A background. In defined YNB medium the anaerobic double mutant does not grow at all, and the block is not relieved in rich YPD medium. Anaerobic NAD(P)H reaches about 10 times the wild-type level, and 10 mM acetaldehyde restores both growth and the NAD(P)H level. Ansell gives no numeric aerobic growth rate; it reports a reduced aerobic growth rate in YNB that returns to wild-type behaviour in YPD.

### Cited Findings
| Claim | Evidence |
|---|---|
| Strain background: a tetra-type tetrad (wild type, gpd1Δ, gpd2Δ, gpd1Δ gpd2Δ) constructed in W303-1A. "a linearized fragment containing the disrupted GPD2 gene ... was transformed into the wild-type strain W303-1A ... and mated with a previously constructed GPD1 null mutant of opposite mating type in W303-1A background" | [Ansell et al. 1997, EMBO J 16:2179-2187, PMID 9171333, DOI 10.1093/emboj/16.9.2179](https://link.springer.com/article/10.1093/emboj/16.9.2179), Material and methods [FT] |
| Media: 30 °C, defined minimal medium (0.7% Bacto Yeast Nitrogen Base without amino acids) with 2% glucose and 120 µg/ml of the appropriate nutrients, or complex YP medium with 2% glucose and 120 µg/ml adenine. Anaerobic media were supplemented with ergosterol (10 mg/l) and Tween 80 (420 mg/l), and were flushed with nitrogen containing less than 5 p.p.m. oxygen | Same, Material and methods [FT] |
| Anaerobic growth: "Growth of the gpd1Δgpd2Δ strain was completely inhibited under anoxic conditions." The block persisted in rich medium: "the growth inhibition of the double mutant under anaerobic conditions was not relieved in rich medium" | Same, Results, Growth under anaerobic conditions, Fig. 1B [FT] |
| Aerobic growth: no rate is given. "the reduced growth rate of the double mutant observed under aerobic conditions was reverted to wild-type behaviour in YPD medium." The double mutant also failed to grow aerobically with antimycin A present, at a concentration printed as 10 mM | Same, Results [FT] |
| Single mutants anaerobically: the gpd1Δ mutant grew like the wild type, the gpd2Δ mutant grew more slowly in YNB, and the gpd2Δ defect was absent in rich YPD | Same, Results, Fig. 1B and Fig. 5 [FT] |
| Glycerol: "The gpd1Δgpd2Δ strain showed no detectable glycerol production under any of the conditions tested" | Same, Results, Fig. 2 [FT] |
| NADH: "The NAD(P)H levels attained by the double mutant under anaerobic conditions were ∼10-fold higher than in wild-type cells." Measurement was a luciferase / NAD(P)H:FMN oxidoreductase bioluminescence assay on cells extracted anaerobically with degassed KOH in methanol | Same, Results and Material and methods, Fig. 3 [FT] |
| Acetaldehyde rescue: 10 mM acetaldehyde, added to an anaerobic YNB culture, restored growth and brought NAD(P)H back to wild-type levels. In the Fig. 3 experiment it was added after 3 h of anaerobic incubation and sampled 2 h later | Same, Results, Fig. 1C and Fig. 3 [FT] |
| The authors' reading of the rescue: "the excess of reduced pyridine nucleotide in the cell is NADH rather than NADPH, since the reduction of acetaldehyde to ethanol occurs via alcohol dehydrogenase which is strictly dependent on NADH" | Same, Results [FT] |
| Kinetics of the isoenzymes: Gpd2 KmNADH 0.018 mM and KmDHAP 0.86 mM, against 0.018 to 0.023 mM and 0.37 to 0.54 mM reported for Gpd1 | Same, Results, Km values of Gpd1 and Gpd2 [FT] |

### Inferences
- The rich-medium result constrains any curation. A model change that kills the anaerobic knockout only when biosynthesis is heavy will not reproduce the phenotype, because the block holds in YPD, where amino acids are supplied and the NADH surplus from amino acid synthesis is smaller.
- The acetaldehyde rescue works through r_2115 in model terms. A curation that blocks r_2115 cannot reproduce the rescue and therefore fails one part of the benchmark.

### Gaps
- Ansell reports no aerobic specific growth rate, so the "about half" figure rests on Björkqvist 1997 (Q2) and Nissen 2000 (Q3).
- PubMed Central (PMC1169820) carries only the abstract of this article. The full text came from the Springer copy at the same DOI.

---

## Q2. Björkqvist et al. 1997: the aerobic rate, the medium, the shift to anaerobiosis and the acetoin rescue

### Takeaway
The full text was read through the ASM reader view. The report's statement is correct and can now be given exactly: the parent grew at 0.51 h⁻¹ and the double mutant at 0.27 h⁻¹, in a semisynthetic medium with 20 g/L glucose. After the step change to nitrogen, growth and carbon dioxide evolution of the double mutant stopped, and so did ethanol formation. A pulse of 0.5 g/L acetoin restored metabolic activity, and the acetoin was reduced to butanediol.

### Cited Findings
| Claim | Evidence |
|---|---|
| Growth rates, Table 1 (aerobic batch, 20 g/L glucose): W303-1A parent µmax 0.51 h⁻¹, gpd1Δ 0.48, gpd2Δ 0.46, gpd1Δ gpd2Δ 0.27 h⁻¹ | [Björkqvist et al. 1997, Appl Environ Microbiol 63:128-132, PMID 8979347, DOI 10.1128/aem.63.1.128-132.1997](https://journals.asm.org/doi/epdf/10.1128/aem.63.1.128-132.1997), Table 1 [FT] |
| Yields, Table 1: ethanol 0.38, 0.38, 0.37 and 0.36 g/g glucose; biomass 0.15, 0.15, 0.14 and 0.15 g/g; glycerol 0.013, 0.004, 0.006 and none for the double mutant | Same, Table 1 [FT] |
| Medium: semisynthetic, prepared as in Verduyn et al. 1992 but with (NH4)2SO4 7.5 g/l, KH2PO4 3.5 g/l, MgSO4·7H2O 0.75 g/l and doubled trace metals, plus 0.5 g/l yeast extract, 120 mg/l each of leucine, histidine and tryptophan, and 120 mg/l of adenine and uracil. "Unsaturated fatty acids, in the form of Tween 80 (420 mg/liter) and ergosterol (10 mg/liter) were used in all cultivations, even the fully aerobic batch cultivations" | Same, Materials and methods [FT] |
| Conditions: 5-litre BioFlo III bioreactor, 30 °C, pH 5.0, 500 rpm, gas 1.5 l/min, nitrogen with a guaranteed oxygen content below 5 ppm | Same, Materials and methods [FT] |
| Fermentation rate after the shift: "both the growth (Fig. 3) and the metabolic activity, as evidenced by the carbon dioxide evolution rate, CER (Fig. 4), of the double-mutant strain completely stopped under anaerobic conditions" | Same, Results [FT] |
| Ethanol stopped too: "However, the formation of ethanol also stopped in the double-mutant strain under anaerobic conditions (Fig. 7)" | Same, Discussion [FT] |
| Acetoin rescue: a pulse of acetoin (0.5 g/liter) under anaerobic conditions restored metabolic activity and raised the cell concentration; on-line analysis showed acetoin consumed and butanediol produced; "After complete consumption of the added acetoin, metabolic activity again stopped" | Same, Results, Fig. 3 and Fig. 7 [FT] |
| Aerobic acetoin effect: "a small addition of acetoin (0.5 g/liter) caused an increase in the specific growth rate of the double mutant from 0.27 to 0.35 h⁻¹" | Same, Results [FT] |
| Anaerobic glycerol yields of the viable strains: 0.09 g/g for the parent, 0.10 for gpd1Δ and 0.07 for gpd2Δ | Same, Results [FT] |
| Products assayed by HPLC: glucose, glycerol, ethanol, pyruvate, acetate, succinate, acetoin and butanediol | Same, Materials and methods [FT] |

### Inferences
- The ethanol result bears directly on family E. In the strain the curation is meant to reproduce, ethanol formation stops as a consequence of the redox block. A curation that instead removes the capacity to form ethanol inverts cause and effect, and it would also stop the wild type from fermenting.
- The aerobic defect is present in a medium that already contains ergosterol and Tween 80, so it is not a sterol or fatty-acid supply effect.
- Aerobic acetoin addition raising µ from 0.27 to 0.35 h⁻¹ shows that the aerobic defect is itself partly a cytosolic NADH problem, not only an anaerobic one.

### Gaps
- Concentrations of acetate, succinate and pyruvate for the double mutant under anaerobic conditions are not given in the text; the anaerobic figures for the double mutant show ethanol, acetoin and butanediol only.

---

## Q3. Nissen et al. 2000: the anaerobic result for the gpd1 gpd2 mutant

### Takeaway
The abstract was read on the publisher page; the full text is behind a paywall. Strain TN6 (gpd1-Δ1 gpd2-Δ1) was unable to grow under anaerobic conditions. Adding a cytoplasmic transhydrogenase did not change that. The anaerobic single-mutant results are the opposite of the aerobic ones: gpd2Δ falls from 0.41 h⁻¹ to 0.08 h⁻¹ anaerobically, while the GPD1 deletion has a modest anaerobic effect.

### Cited Findings
| Claim | Evidence |
|---|---|
| "Strain TN6 (gpd1-Δ1 gpd2-Δ1) was unable to grow under anaerobic conditions due to the inability of the strain to reoxidize NADH to NAD+ by synthesis of glycerol" | [Nissen et al. 2000, Yeast 16:463-474, DOI 10.1002/(SICI)1097-0061(20000330)16:5<463::AID-YEA535>3.0.CO;2-3](https://onlinelibrary.wiley.com/doi/10.1002/%28SICI%291097-0061%2820000330%2916%3A5%3C463%3A%3AAID-YEA535%3E3.0.CO%3B2-3), abstract [ABS] |
| Transhydrogenase did not rescue: "strain TN23 (gpd1-Δ1 gpd2-Δ1 YEp24-PGKp-cth-PGKt) was unable to grow anaerobically, leading to the conclusion that the NAD+ pool became limiting in biomass synthesis before the nucleotide levels favoured a transhydrogenase reaction" | Same, abstract [ABS] |
| Anaerobic gpd2Δ: "In anaerobic batch fermentations of strain TN5 (gpd2-Δ1), formation of glycerol was significantly impaired, which resulted in reduction of the maximum specific growth rate from 0.41/h in the wild-type to 0.08/h." The authors add that "Gdh2p is the important factor in glycerol formation during anaerobic growth" | Same, abstract [ABS] |
| Aerobic double mutant: "Deletion of both GPD1 and GPD2 in strain TN6 ... resulted in a dramatic reduction in the maximum specific growth rate and in biomass formation", with aerobic µmax 0.17 h⁻¹ for TN6 and 0.09 h⁻¹ for TN23 | Same, abstract [ABS] |
| Byproducts: "Deletion of GPD2 also resulted in a reduced biomass yield, but did not affect formation of the remaining products." The products are not named in the abstract | Same, abstract [ABS] |

### Inferences
- Three independent laboratories and two strain backgrounds (W303-1A in Ansell and Björkqvist, the Nissen strains, and CEN.PK in Guadalupe Medina) give the same anaerobic result for the double mutant. The benchmark does not depend on one background.
- The aerobic µmax of 0.17 h⁻¹ for TN6 is in the same range as Björkqvist's 0.27 h⁻¹ when each is read against its own parent, so "about half of the parental rate" is a fair summary across studies.

### Gaps
- Which products Nissen measured, and their values for the anaerobic cultures, could not be read. The Wiley full text and PDF are not accessible from this session.
- The strain background of the TN series is not stated in the abstract.

---

## Q4. gpp1Δ gpp2Δ, and the anaerobic phenotypes of frd1Δ and osm1Δ

### Takeaway
The gpp1Δ gpp2Δ mutant is not the same phenotype as gpd1Δ gpd2Δ. Its anaerobic growth is severely inhibited but resumes on prolonged incubation, and the authors attribute the inhibition to glycerol 3-phosphate accumulating to about 100 times the wild-type level rather than to the absence of a redox sink alone. Acetaldehyde at 10 mM halves the glycerol 3-phosphate pool and restores growth. For the fumarate reductases, no source found states that the frd1Δ single mutant fails to grow anaerobically. Arikawa reports that the double mutant cannot grow anaerobically and that the osm1Δ single mutant grows poorly, and Camarasa measured fumarate reductase activity in both single mutants during anaerobic growth.

### Cited Findings
| Claim | Evidence |
|---|---|
| "Growth of the gpp1Δ/gpp2Δ mutant was severely inhibited by transfer to anaerobiosis and only on prolonged incubation growth occurred in liquid medium" | [Påhlman et al. 2001, J Biol Chem 276:3555-3563, PMID 11058591, DOI 10.1074/jbc.M007164200](https://www.jbc.org/article/S0021-9258(18)46540-4/fulltext), Results, Fig. 2A [FT] |
| Glycerol 3-phosphate accumulation: "In the gpp1Δ/gpp2Δ mutant, the G3P pool was about 40-fold increased in aerobically grown cells irrespective of salinity, whereas anaerobic incubation provoked a progressive further accumulation to a level about 100-fold higher than that of the wild type" | Same, Results, Fig. 7A [FT] |
| Acetaldehyde: "After addition of acetaldehyde, the G3P level decreased to about 50% and growth resumed. Following incubation, G3P levels increased again and growth gradually declined. These effects were clearly due to consumption of added acetaldehyde, because repeated addition released growth inhibition." The concentration was 10 mM | Same, Results, Fig. 7B [FT] |
| The authors' conclusion: "the anaerobic accumulation of NADH causes glycerol 3-phosphate to reach growth-inhibiting levels" | Same, abstract [FT] |
| gpp1Δ alone: "cells lacking GPP1 displayed a much prolonged lag phase and a decreased exponential growth rate, whereas gpp2Δ mutants grew like the wild type strain" | Same, Results, Fig. 2 [FT] |
| Fumarate reductase double mutant: "Simultaneous disruption of the FRDS and OSM1 genes resulted in the inability of the yeasts to grow anaerobically on glucose as a carbon source, and disruption of the OSM1 gene caused poor growth under anaerobic conditions" | [Arikawa et al. 1998, FEMS Microbiol Lett 165:111-116, PMID 9711846](https://doi.org/10.1111/j.1574-6968.1998.tb13134.x), abstract [ABS] |
| No aerobic or hypertonic effect: "the disruption of both the FRDS and/or OSM1 genes had no effect on aerobic growth or growth under hypertonic conditions" | Same, abstract [ABS] |
| Both single mutants were assayed during anaerobic growth: "During anaerobic growth, FRDS1 expression was two to eight times higher than that of OSM1, and fumarate reductase activity was higher in the osm1 mutant than in the frds1 mutant" | [Camarasa et al. 2007, Yeast 24:391-401, DOI 10.1002/yea.1467](https://onlinelibrary.wiley.com/doi/10.1002/yea.1467), abstract [ABS] |
| The lesion is FAD, not NADH: the osm1 frds1 mutant "is unable to grow anaerobically, even with glutamate as a sole nitrogen source", its "growth ... is not restored by adding acetoin", and it is "at least partly restored by the addition of oxygen or menadione, which can oxidize FADH2 in addition to NADH" | Same, abstract [ABS] |

### Inferences
- A model test that makes frd1Δ alone anaerobically lethal is a false positive against the literature. Arikawa names only the double disruption as lethal and the osm1 single disruption as poor; Camarasa measured enzyme activity in both single mutants during anaerobic growth, which they could not have done if the frds1 single mutant did not grow. Neither source states a growth rate for the frds1 single mutant, so this reading is an inference rather than a quoted result.
- Camarasa's acetoin result separates the fumarate reductase requirement from the glycerol requirement. Acetoin rescues the gpd1Δ gpd2Δ mutant (Q2) and does not rescue the osm1 frds1 mutant, so the two lethalities act through different cofactors.
- The gpp1Δ gpp2Δ phenotype is a toxicity phenotype, not a redox-sink phenotype. A model has no representation of the glycerol 3-phosphate pool size, so the gpp double mutant is not a usable second benchmark for a structural curation.

### Gaps
- The Camarasa 2007 and Arikawa 1998 full texts are paywalled. Growth rates for the frd1Δ and osm1Δ single mutants were not obtained.
- Camarasa's abstract does not state the strain background or the medium.

---

## Q5. Byproducts other than glycerol and ethanol in glycerol-negative strains

### Takeaway
No measurement of n-propanol, glycine, threonine or any other amino acid exists for gpd1Δ gpd2Δ or for any other glycerol-negative strain, under anaerobic or oxygen-limited conditions, in any source reachable here. The byproducts that have been measured in glycerol-negative strains are acetate, succinate and lactate, and they were reported as similar to the reference strain without numbers. The study's proposed experiment has no published precedent that could be found.

### Cited Findings
| Claim | Evidence |
|---|---|
| In the acetate-reducing gpd1Δ gpd2Δ mhpF strain IMZ132: "Ethanol was the major organic product, and the small amounts of succinate and lactate produced were similar to those observed in cultures of the reference strain grown under the same conditions (data not shown)." The analytes were glucose, acetic acid, succinic acid, lactic acid, glycerol and ethanol | [Guadalupe Medina et al. 2010, Appl Environ Microbiol 76:190-195, PMID 19915031, DOI 10.1128/AEM.01772-09](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634/), Results and Materials and methods [FT] |
| The bare double mutant does not grow, so it has no byproduct profile to measure: "an isogenic gpd1Δ gpd2Δ strain ... was completely unable to grow anaerobically (data not shown)", and "Acetate addition did not rescue the anaerobic growth defect of a congenic gpd1Δ gpd2Δ S. cerevisiae reference strain that did not express the E. coli mhpF gene" | Same, Results [FT] |
| The mhpF strain grew at 0.14 h⁻¹ against 0.32 h⁻¹ for the reference, with biomass yields of 14.8 ± 1.6 and 15.0 ± 0.1 g/mol and glycerol below 0.002 mol/mol | Same, Table 2 [FT] |
| Papapetridis 2017 measured glycerol, ethanol and acetate, and reports neither succinate nor any alcohol other than ethanol. It states the benchmark: "Complete elimination of glycerol production by inactivation of both GPD1 and GPD2 has been reported to abolish anaerobic growth and to greatly increase osmosensitivity" | [Papapetridis et al. 2017, Biotechnol Biofuels 10:107, DOI 10.1186/s13068-017-0791-3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5406903/), Background [FT, body text searched for every byproduct name] |
| The adaptive-evolution study of a Gpd-negative, acetate-reducing strain reports glycerol (0.64 ± 0.33 g/l) and ethanol yields, and reports no succinate, lactate, pyruvate, butanediol or propanol | [Guadalupe-Medina et al. 2014, Microb Biotechnol, PMC3896938](https://pmc.ncbi.nlm.nih.gov/articles/PMC3896938/), abstract and body text searched [FT, searched] |
| Wild-type anaerobic byproducts in a glucose-limited chemostat, for scale: acetate 0.4 to 0.9 mM, pyruvate 0.13 to 0.7 mM, succinate 1 to 2 mM, malate 0.8 down to 0.2 mM, fumarate and 2-oxoglutarate below 0.15 mM, acetaldehyde 40 to 120 µM, glycerol 9.1 to 11.6 mmol per gram of biomass. No alcohol other than ethanol and no amino acid was assayed | [Verduyn et al. 1990, J Gen Microbiol 136:395-403, DOI 10.1099/00221287-136-3-395](https://www.microbiologyresearch.org/content/journal/micro/10.1099/00221287-136-3-395), Results and Table 1 [FT] |
| Björkqvist measured acetate and succinate by HPLC in the gpd mutants, and used the acetate difference between gpd1Δ and gpd2Δ to account for 80% of their glycerol difference | [Björkqvist et al. 1997](https://journals.asm.org/doi/epdf/10.1128/aem.63.1.128-132.1997), Results, Fig. 6 [FT] |

### Inferences
- The absence of these data is structural, not accidental. The bare gpd1Δ gpd2Δ strain does not grow anaerobically, so there is no anaerobic culture in which to measure its products. Any measurement of n-propanol, glycine and threonine would have to be made on a non-growing cell suspension after a shift, which is the experiment the report proposes.
- Every published glycerol-negative culture that does grow anaerobically carries an engineered electron sink (mhpF or eutE plus acetate). In those strains the surplus NADH goes to acetate reduction, so they cannot show whether the threonine route would carry flux in its absence.
- The model's propanol flux corresponds to a titre far above anything reported. At 2.8 mmol propanol per 20 mmol glucose, a culture on 20 g/l glucose (111 mmol/l) would end with about 15.5 mmol/l of n-propanol, which is 930 mg/l (arithmetic done here from the catalogue flux, not from a source). Published wild-type titres are 27 to 71 mg/l in synthetic must (family G note). None of the studies above could have detected such a titre, because propanol was not among the analytes in any of their HPLC or enzymatic panels.

### Gaps
- No exometabolome study of a gpd1Δ gpd2Δ strain after an anaerobic shift was found.
- Nissen 2000 may contain anaerobic byproduct data for the single mutants, and its full text could not be read (Q3).

---

## Q6. Anaerobic phenotype of adh mutants, and the r_2115 gene rule

### Takeaway
Adh1 is the isoenzyme that carries acetaldehyde reduction in vivo. Strains lacking ADH1 grow on glucose aerobically at roughly 40% of the parental rate and shift their carbon to glycerol and acetaldehyde. A strain lacking all four classical Adh isoenzymes still makes ethanol aerobically, but that residual route runs through mitochondrial acetaldehyde dismutation and stops immediately under antimycin A, so it depends on electron transport. No anaerobic growth test of an adh mutant was found in a source that could be opened.

### Cited Findings
| Claim | Evidence |
|---|---|
| "Cultivation with glucose or ethanol as carbon substrate revealed that Adh1 was the only alcohol dehydrogenase capable of efficiently catalysing the reduction of acetaldehyde to ethanol" | [de Smidt, du Preez & Albertyn 2012, FEMS Yeast Res 12:33-47, DOI 10.1111/j.1567-1364.2011.00760.x](https://doi.org/10.1111/j.1567-1364.2011.00760.x), abstract [FT] |
| "Growth of strains lacking the ADH1 gene resulted in the production of glycerol as a major fermentation product, concomitant with the production of a significant amount of acetaldehyde" | Same, abstract [FT] |
| Aerobic µmax on glucose, Table 3: parent W303-1A 0.44 h⁻¹, Q1 (ADH1 only) 0.45, Q2 (ADH2 only) 0.21, Q3 (ADH3 only) 0.19, Q4 (ADH4 only) 0.18, Q5 (ADH5 only) 0.17 h⁻¹ | Same, Table 3 [FT] |
| "Strains Q4 and Q5 grew poorly on glucose and produced ethanol, but were neither able to utilise the produced ethanol nor grow on added ethanol." Their transcription profiles "suggested that participation of these gene products in ethanol production from glucose was unlikely" | Same, abstract and Results [FT] |
| Adh1's role: it "is regarded as primarily responsible for the regeneration of NAD+ from NADH by catalysing the reduction of acetaldehyde to produce ethanol" | Same, Introduction [FT] |
| adh0 residual ethanol needs respiration: "Treatment of glucose-growing adh0 cells with the respiratory-chain inhibitor antimycin A leads to an immediate cessation of ethanol production, demonstrating that ethanol production in adh0 cells is dependent on mitochondrial electron transport" | [Drewke, Thielen & Ciriacy 1990, J Bacteriol 172:3909-3917, PMID 2193925](https://journals.asm.org/doi/10.1128/jb.172.7.3909-3917.1990), abstract [ABS] |
| adh0 product shift: "the lack of all known ADH isozymes results in the formation of glycerol as a major fermentation product, accompanied by a significant production of acetaldehyde and acetate" | Same, abstract [ABS] |
| The mechanism of the residual route: "mitochondrial ethanol formation requires functional electron transport", and the activity "is associated with the inner mitochondrial membrane and also is unable to carry out ethanol oxidation" | [Thielen & Ciriacy 1991, J Bacteriol 173:7012-7017, PMID 1938903](https://pmc.ncbi.nlm.nih.gov/articles/PMC209057/), abstract [ABS] |

### Inferences
- The two genes in the r_2115 rule do not have equal roles in vivo. Adh5 alone supports 0.17 h⁻¹ aerobic growth with high glycerol and acetaldehyde, so a model in which ADH5 fully substitutes for ADH1 overstates Adh5. This is a separate gene-rule question from the catalogue's proposal, which blocks the reaction outright.
- Because the adh0 residual ethanol route needs electron transport, it cannot operate anaerobically. Anaerobic lethality of an adh-null strain is therefore likely, but no experiment showing it was found, so this stays an inference.
- Blocking r_2115 is not equivalent to any real adh genotype. The real strains keep a partial ethanol route; the model change removes the only one.

### Gaps
- No anaerobic growth data for adh1Δ, adh0 or any quadruple deletion strain were obtained. A search result pointed to Paquin & Williamson 1986 as reporting severe anaerobic growth retardation of an adh1 strain, but that source was not opened and is not cited here.
- The 2008 de Smidt review (FEMS Yeast Res 8:967-978) was not read. The 2012 research article by the same group was read instead.

---

## Q7. Ethanol transport across the plasma membrane

### Takeaway
The abstract of Guijarro & Lagunas 1984 sets out four independent lines of evidence for simple diffusion and reports that intracellular and medium concentrations were similar under every condition tested. A later study using a different method for cell volume reached the same conclusion. No measurement contradicting diffusion was found in a source that could be opened; the earlier reports of accumulation are the ones Guijarro & Lagunas attribute to artefacts.

### Cited Findings
| Claim | Evidence |
|---|---|
| "we found that this accumulation does not occur and that ethanol permeates the yeast cell plasma membrane by simple diffusion." The supporting points are first-order uptake and outflow kinetics; insensitivity "to the presence of structural analogs of ethanol, to drastic pH changes, and to the action of reagents of amino and thiol groups"; an outflow rate that "seems greater than the ability of this organism to produce ethanol"; and "The intracellular concentration of ethanol found was similar to the concentration in culture media in all tested conditions" | [Guijarro & Lagunas 1984, J Bacteriol 160:874-878, PMID 6389514, DOI 10.1128/jb.160.3.874-878.1984](https://pmc.ncbi.nlm.nih.gov/articles/PMC215790/), abstract [ABS] |
| The authors' reading of the conflicting reports: "the inadequacy of the cell-sampling procedure and of the chromatographic conditions used by those authors suggests that the discrepancy may be due to artifacts in the measurements of ethanol" | Same, abstract [ABS] |
| An independent later measurement: "We used a new method for the determination of intracellular ethanol based on the exclusion of [14C]sorbitol to estimate the aqueous cell volume ... Our results indicate that the extracellular concentrations of ethanol in fermenting suspensions of S. cerevisiae are less than or equal to those in the intracellular environment and do not increase to the high levels previously reported even during the most active stages of batch fermentation" | [Dombek & Ingram 1986, Appl Environ Microbiol 51:197-200, PMID 3513699, DOI 10.1128/aem.51.1.197-200.1986](https://pmc.ncbi.nlm.nih.gov/articles/PMC238838/), abstract [ABS] |
| Model convention for comparison, not evidence: r_1762 is gene-less with confidence score 0, which is the convention yeast-GEM uses for a passive transport step | `model/yeast-GEM.yml` |

### Inferences
- A gene-less, reversible diffusion step with confidence 0 is the correct representation of what these papers measured. Forbidding its forward direction imposes a constraint that the measurements exclude.
- Dombek & Ingram's wording leaves room for a small inward gradient, so the two studies agree that no outward barrier exists, which is what the family E change would impose.

### Gaps
- The Guijarro & Lagunas full text was not retrievable, so the rate constants and the strain were not obtained.
- The reports of accumulation (Navarro & Durand 1978; D'Amore and colleagues) were not opened, and their measurements were not assessed.

---

## Q8. Phenotypes of Pdc-negative strains

### Takeaway
Pdc-negative strains have two aerobic defects: they need a C2 compound in glucose-limited chemostats, and they cannot grow in batch culture on synthetic medium with glucose even when the C2 requirement is met. Their only route for reoxidising cytosolic NADH is respiration. A Pdc-negative strain that was given back a complete, redox-balanced and in principle ATP-yielding fermentation, through a heterologous lactate dehydrogenase, still could not grow anaerobically, and its anaerobic lactate rate was about 36 times lower than the wild type's ethanol rate.

### Cited Findings
| Claim | Evidence |
|---|---|
| "Growth of pyruvate decarboxylase-negative (Pdc−) S. cerevisiae in aerobic glucose-limited chemostat cultures on synthetic media required a supply of acetate or ethanol corresponding to ca. 5% of the carbon fed to the cultures." The requirement reflects the role of Pdc in making cytosolic acetyl-CoA for lysine and fatty acid synthesis | [van Maris et al. 2004a, Appl Environ Microbiol 70:159-166, PMID 14711638, DOI 10.1128/AEM.70.1.159-166.2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC321313/), Introduction [FT] |
| "even in the presence of a C2 compound, these strains cannot grow in batch cultures on synthetic medium with glucose", and "When Pdc− strains are exposed to the glucose concentrations normally applied in batch cultures, they excrete significant amounts of pyruvate but are completely unable to grow" | Same, abstract and Introduction [FT] |
| Redox consequence: "In the absence of alcoholic fermentation, which is blocked in Pdc− S. cerevisiae, cells rely on respiration (Fig. 1) for the reoxidation of cytosolic NADH." Fig. 1 states that with Pdc deleted "reoxidation of cytosolic NADH via alcohol dehydrogenase (reaction b) is blocked" and "Cytosolic NADH must therefore be oxidized by the mitochondria" | Same, Introduction and Fig. 1 [FT] |
| Evolution lifts the aerobic defects but was done aerobically: the evolved TAM strain "could grow in batch cultures (μmax = 0.20 h−1) on synthetic medium, with glucose as the sole carbon source" | Same, abstract [FT] |
| The anaerobic result: a pdc1Δ pdc5Δ pdc6Δ strain expressing Lactobacillus casei lactate dehydrogenase "could not grow anaerobically, and lactate production was strongly stimulated by oxygen" | [van Maris et al. 2004b, Appl Environ Microbiol 70:2898-2905, PMID 15128549, DOI 10.1128/AEM.70.5.2898-2905.2004](https://pmc.ncbi.nlm.nih.gov/articles/PMC404449/), abstract [FT] |
| The rate gap: "the highest specific lactate production rate observed under anaerobic conditions in the presence of excess glucose (0.8 mmol g of biomass−1 h−1) was almost 36-fold lower than the specific ethanol production rate" of up to 29 mmol g⁻¹ h⁻¹ for the isogenic wild type | Same, Discussion [FT] |
| Anaerobic control experiments with the supplements supplied: "combined addition of ethanol, Tween 80 (as a source of oleate), and ergosterol in anaerobic control experiments did not result in growth or enhanced lactate production after up to 7 days of incubation" | Same, Results [FT] |
| The isogenic wild type under the same aeration gradient "still grew in the absence of aeration, with a biomass yield on glucose of 0.09 g of biomass g of glucose−1" | Same, Results [FT] |
| Glucose-grown Pdc-negative strains in complex medium grow about three times more slowly than the wild type, and cannot grow in batch on defined mineral medium with glucose as sole carbon source | [Flikweert et al. 1996, Yeast 12:247-257, PMID 8904337](https://pubmed.ncbi.nlm.nih.gov/8904337/) [SNIPPET] |

### Inferences
- Blocking r_0959 removes fermentation from every strain in the model, wild type included. The model's own wild type falling to 8% (a catalogue number) matches what the organism does, which makes the change a statement about yeast in general rather than a correction to the gpd1Δ gpd2Δ strain.
- The lactate experiment is the strongest argument against family Other. It shows that a Pdc-negative cell with a working redox-balanced fermentation still fails anaerobically, so the family does not even isolate a redox mechanism; it removes central catabolism.
- Pdc1, Pdc5 and Pdc6 are also the enzymes that decarboxylate 2-oxobutanoate to propanal (family G note). Blocking r_0959 does not close that route, because the model gives 2-oxobutanoate decarboxylation its own reaction, r_4651.

### Gaps
- The Flikweert 1996 full text was not opened; its result is recorded from a search summary only and should be verified before it is cited in the report.
- No anaerobic test of a Pdc-negative strain without a heterologous dehydrogenase was found. The van Maris 2004b strain carries LDH.

---

## Q9. Measured anaerobic maintenance ATP requirement

### Takeaway
The model fixes r_4046 at 0.7 mmol ATP/gDW/h. The best available anaerobic measurement gives 0.50 mmol glucose/gDW/h, which the authors convert to 1 mmol ATP/gDW/h at 2 ATP per glucose. The model value is therefore about 30% below the measured one, and setting it to zero moves it further away. Verduyn et al. 1990 is sometimes cited for this parameter, and it states that no anaerobic maintenance coefficient could be estimated from its data.

### Cited Findings
| Claim | Evidence |
|---|---|
| "The maintenance energy coefficient ms calculated from these experiments was 0.50 mmol of glucose g−1 of biomass h−1. Since the anaerobic dissimilation of glucose via alcoholic fermentation yields 2 mol of ATP per mole of glucose, this is equivalent to a maintenance requirement for ATP (mATP) of 1 mmol of ATP g−1 of biomass h−1" | [Boender et al. 2009, Appl Environ Microbiol 75:5607-5614](https://repository.tudelft.nl/file/File_344fc2d1-e096-4cb8-ae27-7293f92cde2b), Results, Maintenance energy requirement in anaerobic chemostat cultures, Fig. 1 [FT, from the repository PDF] |
| Conditions: anaerobic glucose-limited chemostats of CEN.PK113-7D at specific growth rates of 0.025 to 0.20 h⁻¹, with a linear relation between growth rate and glucose consumption rate. The maximum biomass yield corrected for maintenance was 0.097 g biomass per g glucose | Same, Results [FT] |
| The value holds at near-zero growth: "in contrast to the situation in several prokaryotes, maintenance energy requirements in S. cerevisiae do not substantially change at near-zero specific growth rates" | Same, abstract [FT] |
| Verduyn 1990 gives no anaerobic maintenance coefficient: "The yield steadily declined with increasing dilution rates, so a maintenance coefficient for anaerobic growth could not be estimated" | [Verduyn et al. 1990, J Gen Microbiol 136:395-403, DOI 10.1099/00221287-136-3-395](https://www.microbiologyresearch.org/content/journal/micro/10.1099/00221287-136-3-395), abstract [FT] |
| A lower figure is in circulation: van Maris et al. cite "the estimated maintenance energy requirement of 0.5 mmol of ATP g of biomass−1 h−1" for the same purpose, attributing it to two earlier sources | [van Maris et al. 2004b](https://pmc.ncbi.nlm.nih.gov/articles/PMC404449/), Discussion [FT] |
| The aerobic value, for comparison: "The maintenance requirement for ATP (mATP) was estimated at 0.63 ± 0.04 mmol ATP (g biomass)−1 h−1", from an aerobic retentostat with an assumed in vivo P/O ratio of 1.0 | [Vos et al. 2016, Microb Cell Fact 15:111, DOI 10.1186/s12934-016-0501-z](https://pmc.ncbi.nlm.nih.gov/articles/PMC4912818/), abstract and Results [FT] |

### Inferences
- The model's 0.7 mmol ATP/gDW/h sits between the two published anaerobic figures (0.5 and 1.0) and close to the aerobic measurement of 0.63. It is a defensible value, and it is not the quantity that is wrong about the gpd1Δ gpd2Δ prediction.
- Setting r_4046 to zero removes an ATP drain that is real under exactly the conditions being modelled. The only effect in a flux balance model is to free ATP for growth, which is why the catalogue change raises the changed wild type's growth from below the screen's threshold to a value above it (a catalogue number).
- r_4046 has no gene, no direction and no cofactor assignment, so there is nothing in it for a structural curation to correct. Changing it is a change of a fitted physiological parameter.

### Gaps
- The two sources behind van Maris's 0.5 mmol ATP/gDW/h figure were not traced, so the reason for the difference from Boender's 1.0 is unresolved.
- No measurement of the maintenance requirement of a gpd1Δ gpd2Δ strain exists, aerobic or anaerobic.

---

## Corrections and additions for the report

| Statement in the report | What the sources say |
|---|---|
| "Aerobically on glucose it grows at **about half the parental rate of 0.5 h⁻¹**" with Björkqvist cited as *abstract* | Correct, and now from the full text: 0.27 h⁻¹ against 0.51 h⁻¹ (Table 1), in a semisynthetic medium with 20 g/L glucose, with ergosterol and Tween 80 present in all cultivations. The citation tag changes to full text |
| Ansell et al. 1997 cited as *abstract*, linked to PMC1169820 | Full text read. PMC carries only the abstract; the full text is at the Springer copy of the same DOI. The citation should carry that link and the full-text tag |
| "A later paper repeats that losing both genes abolishes anaerobic growth ([Papapetridis et al. 2017, snippet])" | Full text read. The sentence in it is "Complete elimination of glycerol production by inactivation of both GPD1 and GPD2 has been reported to abolish anaerobic growth and to greatly increase osmosensitivity". The tag changes to full text and the link should be PMC5406903 |
| Gaps table: "Track 1 (phenotype benchmark, families E and Other) was not completed. Only abstracts of Ansell 1997 and Björkqvist 1997 were read, and Nissen et al. 2000 was not opened. ... The aerobic growth rate ('about half') and the media are unverified." | This row should be replaced. Ansell 1997 and Björkqvist 1997 were read in full, Nissen 2000 was read at abstract level, and the aerobic growth rate and the media are verified. What remains open is the Nissen full text and the byproduct panels |
| Family Other: "The planned literature check was not done: anaerobic phenotypes of Pdc-negative strains and measured maintenance requirements." | Both are now available. Pdc-negative strains rely on respiration for cytosolic NADH reoxidation and a Pdc-negative strain with a heterologous lactate dehydrogenase cannot grow anaerobically (van Maris 2004a, 2004b, both full text). The anaerobic maintenance requirement is 1 mmol ATP/gDW/h (Boender 2009, full text) |
| r_4046 row: "Maintenance ATP has no gene, direction or cofactor to correct. Removing it sets a physiological energy parameter to zero." | Correct, and it can be quantified. The model's 0.7 is about 30% below the measured 1.0 mmol ATP/gDW/h, so setting it to zero moves the parameter further from the measurement |
| Family E: "Ethanol is the main fermentation product and crosses the membrane by diffusion ([Guijarro & Lagunas 1984, abstract])" | Correct at abstract level, and a second independent measurement can be added: Dombek & Ingram 1986 found no accumulation using [14C]sorbitol exclusion. A stronger argument for the same verdict is available from Björkqvist: in the real anaerobic double mutant, ethanol formation stops together with growth, so removing the capacity to form ethanol inverts cause and effect |
| Family H row: "frd1Δ osm1Δ cannot grow anaerobically ([Arikawa 1998, abstract])" | Accurate as written. Separately, the model test that makes frd1Δ alone anaerobically lethal has no support. Arikawa names only the double disruption as lethal, and the osm1 single disruption as poor; Camarasa 2007 measured fumarate reductase activity in both single mutants during anaerobic growth |
| Benchmark paragraph: "It is highly osmosensitive and cannot grow anoxically, and it accumulates strong intracellular NADH." | Correct, and two details can be added. The anaerobic block was not relieved in rich YPD medium, and the anaerobic NAD(P)H level was about 10-fold the wild-type level, restored to wild type by 10 mM acetaldehyde |
| "A valid curation must therefore kill the anaerobic knockout ... and leave three things alive" | A fourth condition can be added from Ansell: the anaerobic block must also hold in a rich medium, where the NADH surplus from amino acid synthesis is smaller |
| "The most decisive missing experiment is simple: measure n-propanol, glycine and threonine in gpd1Δ gpd2Δ after a shift to anaerobiosis." | No such measurement exists in any reachable source, for this strain or for any glycerol-negative strain. The byproducts measured in glycerol-negative strains are acetate, succinate and lactate; succinate and lactate appear only as "data not shown" in Guadalupe Medina 2010. The report's statement that these data are missing is confirmed |
