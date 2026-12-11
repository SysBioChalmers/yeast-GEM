# Family G: threonine catabolism to glycine and n-propanol in S. cerevisiae, and how glycine and n-propanol leave the cell

Scope: S. cerevisiae only, unless marked. Access status of each source: **[FT]** full text read (partly, where noted); **[ABS]** abstract only; **[SGD]** SGD curated locus summary (read through the SGD API); **[SNIPPET]** seen only as a search-result snippet, not opened. Model facts (yeast-GEM 9.1.2 in this repo, BiGG) are given only to describe modelling conventions. They are not used as biological evidence.

Model state checked in `model/yeast-GEM.yml`: r_1040 (Gly1) lb 0 / ub 1000 (already irreversible, cleavage direction); r_1173 (glycine H+ symport) lb -1000 / ub 1000; r_1810 (glycine exchange) lb 0 / ub 1000; r_4651 (2-oxobutanoate → propanal + CO2; PDC1/PDC5/PDC6) irreversible; r_4652 (propanal + NADH → 1-propanol; ADH1/ADH5/SFA1) irreversible; r_4657 (propanol c⇌e, no gene) reversible; r_4659 (propanol exchange) lb 0 / ub 1000. r_1173 is the only reaction in the model that moves glycine between cytosol and the extracellular space.

---

## Verdict per Family G option (objective)

### Takeaway
On the glycine side, the only option the evidence supports is making r_1173 (and, applied class-wide, the other amino-acid/H+ symporters) import-only. Blocking Gly1 (r_1040) is contradicted. Closing the glycine exchange (r_1810) is a flux cap at zero and has no structural basis. On the propanol side, every option is contradicted. n-Propanol is a well-documented product of wild-type S. cerevisiae: Pdc1/5/6 decarboxylate 2-oxobutanoate, ADH reduces propanal, and short alcohols cross the plasma membrane by diffusion. So no Family G pair (one glycine exit plus one propanol exit) can be justified as a whole.

### Cited Findings
| Option | Verdict | Key evidence |
|---|---|---|
| Block r_1040 (Gly1, threonine → glycine + acetaldehyde) | **Contradicted** | Gly1 is a real cytosolic threonine aldolase with measurable activity, and it is a major glycine source on glucose — [Monschau et al. 1997, PMID 9163906](https://pubmed.ncbi.nlm.nih.gov/9163906/) [ABS]; [Liu et al. 1997, PMID 9151955](https://pubmed.ncbi.nlm.nih.gov/9151955/) [ABS]; [van Maris et al. 2003, PMID 12676688](https://pubmed.ncbi.nlm.nih.gov/12676688/) [ABS]; [Woldman & Appling 2002, PMID 12009796](https://pubmed.ncbi.nlm.nih.gov/12009796/) [ABS]; [Crépin et al. 2017, PMC5311416](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311416) [FT] |
| r_1173 import-only (glycine/H+ symport, AGP1/GAP1/TAT2/PUT4/AGP3) | **Supported** (as a class-wide reversibility curation) | Glycine uptake by Gap1 brings in ~2 H+ per glycine; the permeases are PMF-driven importers; they limit excretion by re-uptake; dedicated amino-acid exporters belong to a different family (DHA1 H+ antiporters Aqr1/Qdr2/Qdr3) — [Seaston et al. 1973, PMID 4587071](https://pubmed.ncbi.nlm.nih.gov/4587071/) [ABS]; [Eddy & Hopkins 1988, PMID 2839155](https://pubmed.ncbi.nlm.nih.gov/2839155/) [ABS]; [Ballarin-Denti et al. 1984, PMID 6093875](https://pubmed.ncbi.nlm.nih.gov/6093875/) [ABS]; [Velasco et al. 2004, PMID 15590823](https://pubmed.ncbi.nlm.nih.gov/15590823/) [FT]; [Kapetanakis et al. 2021, PMID 34887841](https://pubmed.ncbi.nlm.nih.gov/34887841/) [ABS]. Caveat: once the PMF is dissipated, most amino acids leave through APC permeases down their gradient — [Bianchi et al. 2016, doi:10.1038/srep31443](https://doi.org/10.1038/srep31443) [FT] |
| Block r_1810 (glycine exchange) | **Not supported** (flux cap at zero; glycine is a detectable, low-level excretion product) | Glycine was among the most abundant amino acids in medium conditioned by static yeast cultures — [Ponomarova et al. 2017, PMID 28964698](https://pubmed.ncbi.nlm.nih.gov/28964698/) [FT, partly]; it was below detection in aerobic batch — [Paczia et al. 2012, PMID 22963408](https://pubmed.ncbi.nlm.nih.gov/22963408/) [FT] |
| Block r_4652 (propanal + NADH → propanol) | **Contradicted** | Wild-type yeast forms n-propanol (≈27–71 mg/L in synthetic must; 0.2–0.7 mM in lab shake flasks). Endogenous ADH/KDC activity converts fed 2-ketobutyrate to 1-propanol. Yeast ADH oxidises propan-1-ol with NAD+ — [Godillot et al. 2022, PMC8902367](https://pmc.ncbi.nlm.nih.gov/articles/PMC8902367/) [FT]; [Romagnoli et al. 2012, PMC3485725](https://pmc.ncbi.nlm.nih.gov/articles/PMC3485725) [FT]; [Nishimura et al. 2018, PMC5844117](https://pmc.ncbi.nlm.nih.gov/articles/PMC5844117/) [FT]; [Dickinson & Monger 1973, PMID 4352908](https://pubmed.ncbi.nlm.nih.gov/4352908/) [ABS] |
| Block r_4657 (propanol c ⇌ e, gene-less) | **Contradicted** | Ethanol crosses the yeast plasma membrane by simple diffusion with no carrier, and intracellular and extracellular concentrations are equal — [Guijarro & Lagunas 1984, PMID 6389514](https://pubmed.ncbi.nlm.nih.gov/6389514/) [ABS]. n-Propanol is found in the medium (refs above). Blocking it would be a flux cap on a known product |
| Block r_4659 (propanol exchange) | **Contradicted** (flux cap at zero on a known product) | Same as above |
| Block r_4651 (2-oxobutanoate → propanal + CO2, Pdc1/5/6) | **Contradicted** | Pdc1, Pdc5 and Pdc6 each decarboxylate 2-oxobutanoate (Km ≈ 1.0–1.2 mM, lower than for pyruvate). Aro10 and Thi3 are inactive. A pdc1Δ pdc5Δ pdc6Δ strain makes no n-propanol — [Romagnoli et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3485725) [FT] |

### Inferences
- A pair that closes one glycine exit and one propanol exit cannot be justified as a whole, because every propanol-side option removes a pathway or an export that is documented in wild-type yeast.
- The model's flaw on the propanol side is magnitude, not topology. Model: 2.8 mmol propanol per 20 mmol glucose = 0.14 mol/mol. Observed:
  - Wine synthetic must: ≈0.0005–0.0012 mol/mol hexose (26.9–70.8 mg/L = 0.45–1.18 mM from 180 g/L sugar ≈ 1.0 M hexose, assuming the sugar was fully consumed).
  - Lab shake flasks: ≈0.002 mol/mol (Romagnoli: ~0.25 mM on ammonium, inferred from 0.7 mM on threonine ÷ 2.8-fold; Nishimura: 12 mg/L ≈ 0.20 mM from 20 g/L glucose).
  - So the model's propanol yield is roughly 60–300 times the observed yields. Fixing that with a structural curation needs a target upstream of the exit (threonine synthesis cofactors, e.g. Hom6 NADH use, or threonine/2-oxobutanoate supply). That is outside Family G.
- Making r_1173 import-only is a reversibility change, which is structural, not a flux cap. Under the class-wide rule it should cover all amino-acid/H+ symporters. In yeast-GEM 9.1.2, 86 simple H+[e]→H+[c] symport reactions are reversible and 19 are irreversible. The reversible ones include those for glycine, alanine, arginine, asparagine, aspartate, cystine, glutamate, glutamine, histidine, isoleucine, leucine, lysine, methionine, phenylalanine, proline, serine, threonine, tryptophan, tyrosine, valine and ornithine (count from the repo model file, not evidence). The class-wide change would remove the model's only route for any amino-acid export. If excretion of Ala, Glu, Asp, Thr or homoserine is needed, it would have to come from Aqr1/Qdr2/Qdr3 H+-antiport reactions (YNL065W is already in the model, but only for non-amino-acid substrates).
- Conventions in other models (not evidence): iMM904 (yeast, BiGG) has `GLYt2r` "Glycine reversible transport via proton symport", bounds −999999/999999. E. coli iML1515 has `GLYt2pp` "Glycine transport in via proton symport", bounds 0/1000 (import-only). Source: BiGG API (bigg.ucsd.edu/api/v2/models/iMM904/reactions/GLYt2r and .../iML1515/reactions/GLYt2pp).

### Gaps
- No quantitative glycine excretion rate for strictly anaerobic glucose cultures of wild-type S. cerevisiae was found.
- No direct in vivo test of glycine efflux through Gap1/Agp1/Put4/Tat2/Agp3 in growing cells was found.

---

## Gly1: function, direction, contribution to glycine on glucose, gly1Δ phenotype, any reverse activity

### Takeaway
GLY1 encodes a cytosolic, low-specificity L-threonine aldolase that cleaves L-threonine (and L-allo-threonine) to glycine + acetaldehyde. It contributes substantially to glycine supply on glucose; estimates range from "more important than SHM1/SHM2" to 25–35% of glycine. gly1Δ is viable but grows slowly. No evidence was found that the reverse reaction (glycine + acetaldehyde → threonine) supports threonine synthesis in vivo, and thr1Δ is a threonine auxotroph.

### Cited Findings
- Gly1 has threonine aldolase activity. A knock-out mutant that was auxotrophic for glycine had no detectable activity, and GLY1 on a multicopy plasmid gave 16-fold higher activity. "Growth experiments using glucose as the sole carbon source showed that GLY1 is more important for glycine biosynthesis than SHM1 and SHM2." On ethanol, the gly1 shm1 shm2 triple mutant was not auxotrophic, because glycine is made via alanine:glyoxylate aminotransferase. — [Monschau et al. 1997, FEMS Microbiol Lett, PMID 9163906, doi:10.1111/j.1574-6968.1997.tb10349.x](https://doi.org/10.1111/j.1574-6968.1997.tb10349.x) [ABS]
- Purified Gly1, expressed in E. coli, is a ~170 kDa homotetramer with PLP. It "catalyzes the cleavage of not only L-allo-threonine to glycine but also L-threonine" and was named a low-specific L-threonine aldolase. The abstract describes cleavage only; no synthesis (aldol condensation) activity is reported in it. — [Liu et al. 1997, Eur J Biochem, PMID 9151955, doi:10.1111/j.1432-1033.1997.00289.x](https://doi.org/10.1111/j.1432-1033.1997.00289.x) [ABS]
- shm1, shm2 and shm1 shm2 mutants had the same growth requirements as the parent. Complete glycine auxotrophy required inactivation of SHM1, SHM2 and GLY1. — [McNeil et al. 1994, J Biol Chem, PMID 8132653](https://pubmed.ncbi.nlm.nih.gov/8132653/) [ABS]
- 13C-NMR split-pathway analysis (labelled aspartate for the threonine aldolase branch and labelled serine for the SHMT branch): in cells with both pathways, "the serine hydroxymethyltransferase pathway contributes 65-75% of the total glycine production", which leaves 25–35% via threonine aldolase. — [Woldman & Appling 2002, Metab Eng, PMID 12009796, doi:10.1006/mben.2001.0221](https://doi.org/10.1006/mben.2001.0221) [ABS]. This is a partial conflict with Monschau 1997 ("GLY1 more important").
- In anaerobic wine fermentation (EC1118, 240 g/L glucose, 180 mg N/L), with 13C4-threonine as the single labelled N source: 7% of consumed threonine was converted to proteinogenic glycine, attributed to Gly1. The authors note that the SER3/SER33 (serine) route supplies most glycine on glucose, but that their data show a substantial threonine contribution. — [Crépin et al. 2017, Appl Environ Microbiol, PMC5311416](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311416) [FT, first ~100k of 134k characters]
- Gly1 is cytosolic. Overexpressing GLY1 let a Pdc-negative strain grow in glucose-limited chemostats, because the acetaldehyde it formed fed cytosolic acetyl-CoA. "The absence of glycine in these cultures indicates that all glycine produced by threonine aldolase was either dissimilated or assimilated." — [van Maris et al. 2003, Appl Environ Microbiol, PMID 12676688, doi:10.1128/aem.69.4.2094-2099.2003](https://doi.org/10.1128/aem.69.4.2094-2099.2003) [ABS] (aerobic, glucose-limited)
- SGD: GLY1 is a "Threonine aldolase; catalyzes the cleavage of L-allo-threonine and L-threonine to glycine". It is non-essential; null mutants "are viable, grow slowly", with decreased rate of fermentative growth (large-scale data, e.g. Steinmetz et al. 2002, PMID 12134146). SGD describes Gly1 as a "cytosolic threonine aldolase involved in glycine biosynthesis and threonine catabolism". — [SGD GLY1/YEL046C](https://www.yeastgenome.org/locus/S000000772) [SGD]
- Deleting GLY1 raised 1-propanol titres in an engineered strain (68.3 vs 42.6 mg/L), so Gly1 competes for threonine with the propanol route. The authors call Gly1 "the main pathway to produce glycine from threonine in yeast". — [Nishimura et al. 2018, Microb Cell Fact, PMID 29523149](https://pmc.ncbi.nlm.nih.gov/articles/PMC5844117/) [FT]
- thr1Δ (homoserine kinase) "displays auxotrophy for L-threonine". — [SGD THR1/YHR025W](https://www.yeastgenome.org/locus/YHR025W) [SGD]

### Inferences
- The model's irreversible r_1040 (lb 0) is consistent with the evidence. thr1Δ auxotrophy shows that glycine + acetaldehyde condensation through Gly1 cannot meet the cell's threonine requirement, even in fermenting cells with acetaldehyde present. Gly1 reversibility is therefore not a lever.
- Blocking r_1040 contradicts Monschau 1997, Woldman & Appling 2002 and Crépin 2017, which all show real flux through Gly1 on glucose. It would also stop the model from reproducing the GLY1-dependent phenotypes (glycine auxotrophy of shm1 shm2 gly1; growth of GLY1-overexpressing Pdc- strains).

### Gaps
- The Liu 1997 full text (Km values; whether aldol synthesis activity and equilibrium were measured) was not opened. No in vivo data on the reverse direction were found.
- The gly1Δ growth defect under anaerobiosis has not been quantified (SGD only lists "decreased rate of fermentative growth" from competitive-fitness screens).
- Maaheimo et al. 2001 (13C fractional labelling) was not retrieved, so its glycine-origin estimate is not included.

---

## Does S. cerevisiae excrete glycine (or other amino acids) during glucose growth? Measured levels

### Takeaway
Yeast excretes amino acids at micromolar levels. Glycine was below detection in an aerobic glucose batch, below detection in glucose-limited chemostats even with GLY1 overexpression, and among the more abundant amino acids in medium from static (oxygen-limited) cultures in amino-acid-containing medium. No strictly anaerobic glycine excretion rate was found. All reported levels are orders of magnitude below what the model's glycine exit would need.

### Cited Findings
- Exometabolome of CEN.PK113-7D in an aerobic glucose (16 g/L) batch bioreactor: amino acids reached at most µM levels (e.g. Arg 76.8 µM, Glu 28.3 µM, Val 7.7 µM, Ala 5.5 µM). Glycine, threonine, homoserine and tryptophan were "< LOD" (Table 1). — [Paczia et al. 2012, Microb Cell Fact, PMID 22963408, doi:10.1186/1475-2859-11-122](https://doi.org/10.1186/1475-2859-11-122) [FT; supplementary time courses not read]
- Prototrophic S. cerevisiae grown "statically" at 30 °C in CDM35 (glucose, ammonium plus 8 amino acids) secretes amino acids as a regulated nitrogen-overflow process (NCR/TORC1-dependent, not lysis). Threonine, glutamine, alanine, glutamate, serine and glycine are the most abundant amino acids in conditioned medium at OD600 ≈ 1 (Fig. 3B). Alanine was ~20,000-fold above the level expected from cell lysis, which implies ≈0.07 mM (my calculation from their leakage estimate). — [Ponomarova et al. 2017, Cell Syst, PMID 28964698, doi:10.1016/j.cels.2017.09.002](https://doi.org/10.1016/j.cels.2017.09.002) [FT, first 100k of 151k characters; the glycine value is in a figure only]
- Glucose-limited chemostats of a GLY1-overexpressing Pdc- strain contained no glycine. — [van Maris et al. 2003](https://doi.org/10.1128/aem.69.4.2094-2099.2003) [ABS]
- "Excretion of amino acids by yeast cells was reported long ago", and it "is typically favored by overproduction of the amino acid and/or impairment of its uptake". In a Thr/Hom-overproducing wild-type background on proline, external Thr was only 3.2 ± 0.5 nmol/mg DW against 210 nmol/mg DW intracellular. — [Velasco et al. 2004, Eukaryot Cell, PMID 15590823, doi:10.1128/ec.3.6.1492-1503.2004](https://doi.org/10.1128/ec.3.6.1492-1503.2004) [FT]
- Yeast colonies keep a rich exometabolome and prefer to take up extracellular metabolites over making them. — [Campbell et al. 2015, eLife, PMID 26499891](https://doi.org/10.7554/elife.09943) [ABS]

### Inferences
- Glycine excretion by wild-type yeast is real but small (µM). For scale: an export of 1 mmol/gDW/h for 10 h at 5 gDW/L would put about 50 mM glycine in the medium, roughly 3–4 orders of magnitude above anything reported. A model in which glycine export is an NADH-balancing sink at mmol/gDW/h rates has no support.
- Because a small amount of glycine excretion does exist, closing r_1810 entirely is a zero flux cap on a (minor) known product. The structural route (r_1173 import-only) is more defensible, but it also removes all glycine export unless an exporter reaction is added.

### Gaps
- No measurement of glycine in strictly anaerobic glucose batch or chemostat supernatants of wild-type S. cerevisiae was found.
- The glycine concentration in Ponomarova Fig. 3B could not be read from the text.

---

## Proton-coupled amino acid permeases: uptake-only in vivo? Evidence of efflux; which exporters exist; thermodynamics; model conventions

### Takeaway
Gap1 and related APC permeases are H+ symporters that accumulate amino acids against steep gradients using the proton-motive force. In energised cells they work as net importers and recapture amino acids that leak out. Physiological amino-acid excretion goes through a different class: DHA1-family H+ antiporters (Aqr1, Qdr2, Qdr3), and possibly vesicle exocytosis. The symporters are not strictly irreversible, though: when the PMF is dissipated, most amino acids leave down their gradient through them (lysine via Lyp1 being the exception). In growing anaerobic cells the PMF is maintained, so treating proton symporters as import-only is a thermodynamically grounded approximation, not a flux cap.

### Cited Findings
- Fast glycine uptake through the general amino acid permease (Gap1) was accompanied by ~2 extra H+ per glycine; uptake through specific permeases by ~1 H+. "protons were co-substrates in the systems transporting the amino acids". — [Seaston, Inkson & Eddy 1973, Biochem J, PMID 4587071, doi:10.1042/bj1341031](https://doi.org/10.1042/bj1341031) [ABS]
- The intrinsic carrier stoichiometry of the glycine–proton symport was 2.25 ± 0.13 H+ per glycine (S. carlsbergensis, a lager yeast now classed as S. pastorianus, so not strictly S. cerevisiae). — [Eddy & Hopkins 1988, Biochem J, PMID 2839155, doi:10.1042/bj2510115](https://doi.org/10.1042/bj2510115) [ABS]
- S. cerevisiae NCYC 239 has two glycine uptake systems (K½ ≈ 14 and 0.4 mM). The data fit a carrier scheme in which "2 or more protons are transported along with glycine", which needs a finite membrane potential. Glycine influx depends strongly on cytoplasmic pH. — [Ballarin-Denti et al. 1984, Biochim Biophys Acta, PMID 6093875, doi:10.1016/0005-2736(84)90442-5](https://doi.org/10.1016/0005-2736(84)90442-5) [ABS]
- In glucose-fermenting S. cerevisiae, the cytosine gradient (a proxy for the H+ electrochemical gradient) was ≈260 mV at pH 4–5 and ≈194 mV at pH 7. The H+ electrochemical gradient was estimated to be up to 25 mV larger. — Eddy & Hopkins 1996, Microbiology 142:449, [doi:10.1099/13500872-142-3-449](https://doi.org/10.1099/13500872-142-3-449) [SNIPPET; not opened — confirm numbers before citing]
- "The APCs of yeast are driven by the proton motive force (PMF)". "Dissipation of the PMF leads to solute export down the concentration gradient", shown in yeast for most amino acids. "Little or no export of basic amino acids is observed in S. cerevisiae when the PMF is dissipated". Lyp1 shows a large in vivo asymmetry between the KM for inward and outward transport, which makes lysine flux nearly unidirectional. — [Bianchi et al. 2016, Sci Rep 6:31443, PMID via PMC4993999, doi:10.1038/srep31443](https://doi.org/10.1038/srep31443) [FT]
- "Excretion is generally more pronounced if cells are defective in the permeases that mediate high-affinity uptake" (citing Grenson 1973). Permeases "have the capability to limit excretion of amino acids, most likely by catalyzing their re-uptake once the amino acids have leaked out of the cell". Gap1, Agp1 and Gnp1 are the main Thr/Hom uptake systems, and deleting them gave net excretion. — [Velasco et al. 2004](https://doi.org/10.1128/ec.3.6.1492-1503.2004) [FT]
- Aqr1 (YNL065W), an MFS/DHA1-family transporter "thought to mediate H+ antiport", is involved in homoserine and threonine excretion. Overexpressing it increases excretion of alanine, aspartate and glutamate. It cycles between internal membranes and the plasma membrane, and an exocytosis model is proposed. — [Velasco et al. 2004](https://doi.org/10.1128/ec.3.6.1492-1503.2004) [FT]
- Aqr1, Qdr2 (YIL121W) and Qdr3 (YBR043C), all DHA1 H+ antiporters, have overlapping roles in Thr and Hom excretion. An aqr1 qdr2 qdr3 triple mutant supports less cross-feeding of Lactobacillus fermentum. — [Kapetanakis et al. 2021, Front Microbiol, PMID 34887841, doi:10.3389/fmicb.2021.752742](https://doi.org/10.3389/fmicb.2021.752742) [ABS]
- SGD: AQR1 is a "Plasma membrane transporter of the major facilitator superfamily; involved in the excretion of excess amino acids; member of the 12-spanner drug:H(+) antiporter DHA1 family". GAP1 is a "General amino acid permease; involved in uptake of all L-amino acids"; the gap1 mutant "takes up reduced levels of methionine, glycine, and glutamine". AGP1 is a "Broad-specificity, low-affinity amino acid permease" regulated by the SPS sensor (Ssy1-Ptr3-Ssy5). Ssy1 is a sensor, not an exporter. — [SGD AQR1](https://www.yeastgenome.org/locus/YNL065W), [SGD GAP1](https://www.yeastgenome.org/locus/YKR039W), [SGD AGP1](https://www.yeastgenome.org/locus/YCL025C) [SGD]

### Inferences
- Thermodynamic argument (my calculation, not from a source). For an nH+:1 symport, equilibrium gives [AA]in/[AA]out = 10^(n·Δp/59 mV) at 30 °C (≈60 mV per decade). Taking Δp ≈ 150–200 mV (consistent with the ≈194–285 mV range above, which has not been verified), outward net flux needs an intracellular/extracellular ratio above ~10^2.5–10^3.4 for n = 1, or ~10^5–10^7 for n = 2 (Gap1–glycine). Glycine is excreted at most at µM levels while cytosolic amino acid pools are mM, so the ratio is far below this threshold in energised cells and net flux through the symporter must be inward. So lb = 0 on r_1173 is a reversibility (thermodynamic) curation, not a flux cap.
- The same argument holds for every amino-acid/H+ symporter. Following the project rule of class-wide curation, the change should go to the whole class (≈21 amino-acid H+ symporters in yeast-GEM 9.1.2, all now reversible), with amino-acid export (where needed) represented separately through Aqr1/Qdr2/Qdr3-type H+-antiport reactions.
- The caveat from Bianchi 2016 (efflux through APCs after PMF dissipation) matters only for de-energised cells. It does not apply to a growing culture.

### Gaps
- No yeast-GEM documentation or paper was found stating a class-wide rule on symporter reversibility. The counts above come from inspecting the model file.
- No study testing glycine efflux specifically through Agp1, Put4, Tat2 or Agp3 was found.
- Whether Aqr1, Qdr2 or Qdr3 export glycine is unknown. Velasco 2004 Fig. 6 measured glycine, but the value was not available in the text.

---

## n-Propanol formation: pathway, measured yields, threonine response, Pdc kinetics on 2-oxobutanoate

### Takeaway
n-Propanol comes from threonine: deamination to 2-oxobutanoate (Cha1 catabolically, or Ilv1), then decarboxylation to propanal by Pdc1/Pdc5/Pdc6 only (not Aro10 or Thi3), then reduction to 1-propanol by ADH. In wine fermentation it is almost entirely threonine-derived, and most of that threonine is newly synthesised. It is a consistent but minor product (≈27–71 mg/L in synthetic must; 0.2–0.7 mM in lab flasks) and responds strongly to nitrogen. Every step of the pathway as the model represents it (r_4651, r_4652) has direct biological support.

### Cited Findings
- Cha1, the catabolic L-serine/L-threonine deaminase, lets yeast grow on serine or threonine as sole nitrogen source. CHA1 mRNA is abundant on Ser/Thr but not detected on ammonium or proline. Under induction, CHA1 can replace the biosynthetic threonine deaminase Ilv1. — [Petersen et al. 1988, Genetics, PMID 2841185, doi:10.1093/genetics/119.3.527](https://doi.org/10.1093/genetics/119.3.527) [ABS]; [Bornaes et al. 1992, Genetics, PMID 1628804](https://doi.org/10.1093/genetics/131.3.531) [ABS]; [SGD CHA1](https://www.yeastgenome.org/locus/YCL064C), [SGD ILV1](https://www.yeastgenome.org/locus/YER086W) ("Threonine deaminase, catalyzes first step in isoleucine biosynthesis") [SGD]
- Decarboxylase kinetics with 2-oxobutanoate, measured in extracts of single-decarboxylase strains (Table 4; aerobic, carbon-limited chemostats):

  | Enzyme | Km (mM) | Vmax (µmol/mg/min) | Hill coefficient |
  |---|---|---|---|
  | Pdc1 | 1.0 ± 0.1 | 0.5 | 2.5 |
  | Pdc5 | 1.2 ± 0.1 | 0.4 | 3.2 |
  | Pdc6 | 1.0 ± 0.1 | 0.5 | 4.3 |
  | Aro10, Thi3 | not detected (< 0.02) | | |

  For comparison, the Km for pyruvate is 2.8–5.1 mM, so Km is lower for 2-oxobutanoate but Vmax is lower too. — [Romagnoli et al. 2012, Appl Environ Microbiol 78:7538–7548, PMID 22904058, PMC3485725](https://pmc.ncbi.nlm.nih.gov/articles/PMC3485725) [FT, first 100k of 103k characters]
- In the same study, CEN.PK113-7D made up to 0.7 mM n-propanol in shake flasks (20 g/L glucose + 3 g/L ethanol) with threonine as N source, only 2.8-fold more than on ammonium. Significant n-propanol was made without threonine, which the authors attribute to the high affinity of Pdc for 2-oxobutanoate. aro10Δ made similar amounts. pdc1Δ pdc5Δ pdc6Δ made no n-propanol on ammonium, threonine or norvaline, and grew poorly on threonine. — [Romagnoli et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3485725) [FT]
- In anaerobic synthetic-must fermentation, propanol came "entirely" from intracellular threonine catabolism (via α-ketobutyrate). 19% was from consumed threonine and 81% from newly synthesised threonine (aspartate pathway). 35% of consumed threonine was recovered in propanol plus isoleucine. Propanol was made only during growth. — [Crépin et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311416) [FT; absolute propanol titres are in supplementary Data Set S6, not read]
- In synthetic must (EC1118, 90 g/L glucose + 90 g/L fructose, 70–210 mg N/L initial plus 50–150 mg N/L added), final propanol was 26.9–70.8 mg/L (Table 4; central point 51.0 ± 1.6 mg/L). Propanol "can be considered as a marker of assimilable nitrogen availability" (citing Mouret et al. 2014b), and it is "highly stimulated following an inorganic nitrogen addition whereas the concentration of the other higher alcohols remains unchanged" (citing Seguinot et al. 2018). — [Godillot et al. 2022, Front Microbiol, PMC8902367, doi:10.3389/fmicb.2022.829786](https://doi.org/10.3389/fmicb.2022.829786) [FT]
- A non-engineered control strain (YPH499 background) made 12 mg/L 1-propanol from 20 g/L glucose in SD medium. Feeding 8 g/L 2-ketobutyrate gave ~400 mg/L 1-propanol whether or not KDC/ADH genes were overexpressed, so endogenous decarboxylase and ADH activity are enough. — [Nishimura et al. 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5844117/) [FT]
- Yeast alcohol dehydrogenase oxidises propan-1-ol with NAD+ and reduces aldehydes (acetaldehyde, butyraldehyde) with NADH. — [Dickinson & Monger 1973, Biochem J, PMID 4352908](https://doi.org/10.1042/bj1310261) [ABS]. ADH I/II/III kinetics with longer-chain alcohols are given in [Ganzhorn et al. 1987, J Biol Chem, PMID 3546317](https://doi.org/10.1016/s0021-9258(18)61419-x) [ABS]
- Threonine supplementation response: switching the sole N source from ammonium to threonine raised n-propanol only 2.8-fold (Romagnoli 2012, above).

### Inferences
- r_4651's GPR (PDC1/PDC5/PDC6) and direction match Romagnoli 2012, so blocking it is contradicted. r_4652 (NADH-dependent propanal reduction) matches the known ADH chemistry. The GPR (ADH1/ADH5/SFA1) is plausible: ADH1 is supported by Dickinson & Monger, assuming the commercial yeast ADH they used is mainly Adh1. ADH5 and SFA1 were not checked.
- The pathway topology in the model is right. What is wrong is the magnitude of propanol flux in the gpd1Δ gpd2Δ simulation (≈0.14 mol/mol glucose against ≈0.0005–0.002 mol/mol observed).
- Propanol yields respond strongly to nitrogen regime (Godillot 2022). This fits with propanol tracking the threonine biosynthetic flux (Crépin 2017) rather than acting as a redox sink.

### Gaps
- No n-propanol data from strictly anaerobic, glucose-only, ammonium-based laboratory batch or chemostat cultures of a lab strain (e.g. CEN.PK) were found.
- No data were found on n-propanol in gpd1Δ gpd2Δ or other redox-stressed mutants.
- ADH5 and SFA1 activity on propanal was not verified.
- The Ilv1 localisation and isoleucine feedback inhibition were not re-checked in this pass.

---

## How n-propanol leaves the cell

### Takeaway
No propanol transporter is known. The best yeast evidence (for ethanol) shows carrier-independent simple diffusion across the plasma membrane, with intracellular and extracellular concentrations equal. n-Propanol, a slightly more lipophilic C3 homologue, is expected to behave the same way. A gene-less reversible diffusion reaction (r_4657) is therefore the right representation, and blocking it, or the exchange r_4659, would be a flux cap on a documented product.

### Cited Findings
- "Ethanol permeates the yeast cell plasma membrane by simple diffusion": uptake and outflow follow first-order kinetics, are insensitive to structural analogues, pH and amino/thiol reagents, and "the intracellular concentration of ethanol found was similar to the concentration in culture media in all tested conditions". — [Guijarro & Lagunas 1984, J Bacteriol, PMID 6389514, doi:10.1128/jb.160.3.874-878.1984](https://doi.org/10.1128/jb.160.3.874-878.1984) [ABS]
- n-Propanol accumulates in culture media and wine (Godillot 2022; Romagnoli 2012; Nishimura 2018 — see above), so it does leave the cell.

### Inferences
- By homology with ethanol, and because propanol is more lipophilic (Overton behaviour, general membrane biophysics, not yeast-specific data), n-propanol should diffuse at least as readily as ethanol.

### Gaps
- No S. cerevisiae-specific measurement of n-propanol permeability or intracellular/extracellular partitioning was found.
- No transporter (e.g. an aquaglyceroporin such as Fps1) has been shown to carry propanol in yeast.
