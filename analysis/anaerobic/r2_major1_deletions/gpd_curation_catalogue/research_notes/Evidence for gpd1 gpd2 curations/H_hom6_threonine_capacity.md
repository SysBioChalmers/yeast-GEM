# Family H, track 2: Hom6 cofactor use, and the capacity and regulation of the threonine pathway

Scope: S. cerevisiae only, unless a statement is marked as being about another organism. Access status of each source: **[FT]** full text read (partly, where noted); **[ABS]** abstract only; **[DB]** database record; **[SGD]** SGD locus page read in a browser; **[SNIPPET]** seen only as a search-result snippet, not opened. Statements taken from files in this repository are marked **[repo]**. Repository facts describe the model and are not biological evidence.

Model facts checked in this repository (yeast-GEM 9.1.2) [repo]:

- `r_0546` (cytosol): L-aspartate 4-semialdehyde (s_0978) + NADH (s_1203) + H+ → L-homoserine (s_1014) + NAD+ (s_1198); lower bound 0, upper bound 1000; GPR `YJR139C`; PubMed annotations 8500624 and 11341914.
- `r_0547` (cytosol): the same reaction with NADPH (s_1212) and NADP+ (s_1207); lower bound 0, upper bound 1000; GPR `YJR139C`; PubMed annotation 8500624.
- `r_0215` aspartate kinase, GPR `YER052C` (Hom3), irreversible, is the only reaction in the model that produces 4-phospho-L-aspartate (s_0295). `r_0219` aspartate-semialdehyde dehydrogenase, GPR `YDR158W` (Hom2), irreversible, is its only consumer and the only producer of L-aspartate 4-semialdehyde (s_0978). `r_0546` and `r_0547` are the only consumers of s_0978. The segment `r_0215` to `r_0219` to `r_0546`/`r_0547` is therefore a linear chain: any flux through `r_0546` requires the same flux through `r_0215` and `r_0219`.
- Downstream, `r_0548` homoserine kinase (`YHR025W`), `r_1041` threonine synthase (`YCR053W`), `r_0692` cytosolic threonine deaminase (`YCL064C`, Cha1), `r_0693` mitochondrial threonine deaminase (`YER086W`, Ilv1) and `r_1040` threonine aldolase (`YEL046C`, Gly1) are all irreversible in the forward direction.
- The protein pseudoreaction `r_4047` consumes 0.235173 mmol Thr-tRNA(Thr), 0.081497 mmol Met-tRNA(Met) and 0.265490 mmol Ile-tRNA(Ile) per gram of dry weight, and the biomass pseudoreaction `r_4041` consumes one unit of the protein pseudo-metabolite per gram of dry weight. The amino acid ratios come from `data/physiology/aminoAcid_Bjorkeroth2020.tsv` (threonine 5.611 aerobic, 5.608 anaerobic), applied by `code/otherChanges/changeAminoAcidRatio.m`, which names Björkeroth et al. 2020 (doi:10.1073/pnas.1921890117) as the source. That paper was not opened here.

Flux values quoted for the anaerobic gpd1Δ gpd2Δ model (3.0 mmol/gDW/h through `r_0546`, 0.19 in the wild type, 2.8 mmol/gDW/h of n-propanol, growth about 0.29 h⁻¹, glucose uptake 20 mmol/gDW/h) were supplied with the task and were not recomputed here.

---

## Overall verdict

The report's Family H verdict stands, and the primary literature strengthens it. Hom6 reduces aspartate semialdehyde with NADH and with NADPH, in the reductive direction, at pH 7.5, and the reverse direction is three orders of magnitude slower. Removing `r_0546` remains contradicted.

What the literature adds is a bottleneck one step further upstream. Aspartate kinase (Hom3) is the only entry into the pathway, its measured turnover number is 55 s⁻¹, and its abundance across twenty-five proteome studies is about 1.6 × 10⁴ molecules per cell. Those two numbers give a maximum capacity near 0.27 mmol/gDW/h, about eleven times less than the 3.0 mmol/gDW/h the model sends through Hom6. Across the full range of reported Hom3 abundances the capacity stays below 1.1 mmol/gDW/h. On top of that, Hom3 is inhibited by threonine with an IC50 of 5.4 mM while the intracellular threonine pool is 4 to 6 mM. The model's biomass needs 0.58 mmol per gram of threonine, methionine and isoleucine from this pathway, 0.19 mmol/gDW/h at the anaerobic wild-type growth rate of 0.33 h⁻¹, so the uninhibited ceiling is 1.4 times the biosynthetic need and the half-inhibited estimate falls below it. Hom6 itself is not the limiting step: its measured turnover number is high enough to carry 3 mmol/gDW/h at its measured abundance.

The measured capacity constraint therefore belongs on `r_0215`, not on `r_0546`. It is a numerical bound, not a structural change, and the measurements behind it (one turnover number, one IC50, one abundance distribution) carry the uncertainties set out under Q5.

---

## Q1. Direction, pH and transcription of the Hom6 cofactor parameters

### Takeaway
All four values quoted in the report (kcat 368 with NADH, 521 with NADPH, Km 7 µM for NADH, 28 µM for NADPH) are transcribed correctly from UniProt P31116, which attributes them to Jacques et al. 2001 (PMID 11341914). They belong to one of two series: the cofactor was the variable substrate and aspartate semialdehyde was saturating, at pH 7.5 and 25 °C, in the reductive direction. In the companion series, with aspartate semialdehyde variable and the cofactor saturating, kcat is 563 with NADH and 530 with NADPH, within 6 % of each other. The oxidative direction was measured at a different pH (9.5 in UniProt, 9.0 in the paper's abstract) and is far slower. No other primary measurement of yeast homoserine dehydrogenase cofactor kinetics was found.

### Cited Findings
| Claim | Evidence |
|---|---|
| UniProt records, for pH 7.5 and 25 °C with L-aspartate semialdehyde as the saturating substrate: KM 0.007 mM for NADH and 0.028 mM for NADPH as the variable substrate; kcat 368 for NADH and 521 for NADPH. All are attributed to PubMed:11341914. | [UniProt P31116 flat file](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB] |
| The same block records, for the same conditions with the cofactor saturating and L-aspartate semialdehyde variable: KM 0.234 mM with NADH and 0.186 mM with NADPH; kcat 563 with NADH and 530 with NADPH. | [UniProt P31116 flat file](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB] |
| For the reverse direction at pH 9.5 and 25 °C: KM 1.034 mM for L-homoserine with NAD+ saturating and 1.704 mM with NADP+ saturating; KM 0.052 mM for NAD+ and 0.743 mM for NADP+ with L-homoserine saturating; kcat between 16.6 and 21.9 in the four combinations. | [UniProt P31116 flat file](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB] |
| UniProt gives the pH optimum as 7.5 in the forward direction and 9.5 in the reverse direction, both from PubMed:11341914. No unit is given for kcat and no Vmax is recorded. | [UniProt P31116 flat file](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB] |
| The primary paper reports that the enzyme reduces aspartate semialdehyde to homoserine "using either NADH or NADPH with kcat/Km in the order of 10(6-7) M(-1) x s(-1) at pH 7.5", and that homoserine oxidation gave kcat/Km of about 10(4-5) M(-1) s(-1) at pH 9.0 and was minimal at pH 7.5. The abstract names no preference between the two cofactors and gives no individual constants. | [Jacques et al. 2001, Biochim Biophys Acta 1544:28-41, PMID 11341914, doi:10.1016/S0167-4838(00)00203-X](https://doi.org/10.1016/S0167-4838(00)00203-X) [ABS] |
| The companion paper reports an ordered Bi Bi mechanism in which NAD(P)H binds before aspartate semialdehyde and homoserine leaves before NAD(P)+. Isotope and viscosity experiments indicate a very rapid catalytic step and point to nicotinamide release as primarily rate limiting. Hydride is transferred from the pro-S face. No Km or kcat values appear in the abstract. | [Jacques et al. 2001, Biochim Biophys Acta 1544:42-54, PMID 11341915, doi:10.1016/S0167-4838(00)00202-8](https://doi.org/10.1016/S0167-4838(00)00202-8) [ABS] |
| UniProt also records mutant effects from the same paper: H79A reduces kcat 2-fold, H309A reduces kcat 40-fold and affects dimer formation. | [UniProt P31116 flat file](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB] |
| A hyperthermophilic archaeal homoserine dehydrogenase has "a strong preference for NADP", and NADP acts there as an inhibitor rather than a cofactor. This is another organism and does not transfer to yeast. | [Hayashi et al. 2015, Sci Rep 5:11674, PMID 26154028, doi:10.1038/srep11674](https://pmc.ncbi.nlm.nih.gov/articles/PMC4495429/) [ABS] |

### Inferences
- Units of kcat. The abstract gives kcat/Km of 10⁶ to 10⁷ M⁻¹ s⁻¹ for the reductive direction. Dividing the UniProt kcat values by the UniProt Km values reproduces that range only if kcat is in s⁻¹: 368 / 7 µM = 5.3 × 10⁷ M⁻¹ s⁻¹, 521 / 28 µM = 1.9 × 10⁷, 563 / 234 µM = 2.4 × 10⁶, 530 / 186 µM = 2.8 × 10⁶. The unit of kcat is therefore s⁻¹, which UniProt leaves out.
- Catalytic efficiency. 5.3 × 10⁷ against 1.9 × 10⁷ M⁻¹ s⁻¹ is a 2.8-fold advantage for NADH, which matches the figure the report computed.
- Saturation changes the comparison. At saturating cofactor the two forms turn over at 563 and 530 s⁻¹, a difference of 6 %. The 2.8-fold advantage applies only where the cofactor is below saturation. Which case holds in vivo is the subject of Q2.
- Direction. Both reactions in the model are irreversible in the reduction direction. The 20- to 30-fold lower kcat of the oxidative direction, measured at pH 9.0 to 9.5 and reported as minimal at pH 7.5, supports that choice for both `r_0546` and `r_0547` on primary evidence rather than on a database record alone.
- pH. The forward values were measured at pH 7.5, close to a cytosolic pH of 7.0 to 7.4 in growing cells. The reverse values were measured at pH 9.0 or 9.5, which is not a cytosolic pH, so the reverse constants describe the enzyme and not an in vivo rate.

### Gaps
- The full texts of both 2001 papers are behind a subscription and were not read. The buffer, the assay temperature given in the paper itself and the enzyme preparation were not verified against the paper.
- The abstract gives pH 9.0 for the reverse direction and UniProt gives 9.5. The discrepancy was not resolved.
- The BRENDA kinetic tables for EC 1.1.1.3 did not render in the fetch tool, so BRENDA holds 89 Km values, 35 kcat/Km values and 25 turnover numbers for this EC number that were not checked for S. cerevisiae entries. BRENDA's substrate tables confirm only that S. cerevisiae rows exist for both reaction directions and for the NADPH-specific form.
- Black & Wright 1955 was not located in Europe PMC and was not read. The McMaster University thesis behind the Jacques papers is blocked by bot protection.

---

## Q2. Which cofactor carries the flux in vivo

### Takeaway
No in vivo measurement of Hom6 cofactor use exists in the sources found: no 13C study, no cofactor-balance study and no sensor measurement addresses it. What is available is indirect. The free cytosolic NAD+/NADH ratio in aerobic glucose-limited yeast is 101 to 320, so free NADH is a small fraction of the cytosolic NAD pool, whereas NADPH is reported as almost always saturating at enzyme sites. On the measured constants this favours NADPH use at ordinary NADH levels and NADH use when NADH accumulates, which is the condition in the gpd1Δ gpd2Δ mutant. The model's use of `r_0546` as the NADH-consuming route is therefore not contradicted by cofactor availability.

### Cited Findings
| Claim | Evidence |
|---|---|
| In aerobic glucose-limited steady state the cytosolic free NAD+/NADH ratio is "between 101(+/-14) and 320(+/-45), assuming the cytosolic pH is between 7.0 and 6.5", while the whole-cell total NAD+/NADH ratio is 7.5 ± 2.5. After a glucose pulse the free couple became more reduced within seconds, and acetaldehyde reversed that, while total NAD+ and NADH did not change significantly. | [Canelas, van Gulik & Heijnen 2008, Biotechnol Bioeng 100:734-743, PMID 18383140, doi:10.1002/bit.21813](https://doi.org/10.1002/bit.21813) [ABS] |
| In exponentially growing yeast on 2 % glucose with yeast nitrogen base, NADPH "was almost always saturating" at enzyme active sites, while NADP+ "was not reliably saturating". The paper's yeast conversion factors are 1.0 OD600 = 0.62 gCDW/L, 1.9 × 10⁻¹¹ gCDW per cell and 5.6 × 10⁻¹⁴ L aqueous volume per cell. Compared with mammalian cells, yeast had a higher NAD+/NADH ratio. | [Park et al. 2016, Nat Chem Biol 12:482-489, PMID 27159581, doi:10.1038/nchembio.2077](https://pmc.ncbi.nlm.nih.gov/articles/PMC4912430/) [FT, main text and Methods; Supplementary Table 5, which holds the absolute concentrations, could not be opened] |
| gpd1Δ gpd2Δ cells make no detectable glycerol, fail to grow anoxically and show strong intracellular NADH accumulation, which acetaldehyde relieves. | [Ansell et al. 1997, EMBO J 16:2179, PMID 9171333, doi:10.1093/emboj/16.9.2179](https://europepmc.org/article/MED/9171333) [ABS; established earlier in this project, see `H_partner_sinks.md`] |
| Searches of Europe PMC for in vivo cofactor use of yeast homoserine dehydrogenase, and for dual-cofactor specificity of yeast dehydrogenases in vivo, returned no record on this question. | Europe PMC REST searches on "homoserine dehydrogenase" with Saccharomyces and NADH or NADPH (132 hits, no yeast enzymology record in the parts read), and on dual cofactor specificity (one hit, the archaeal enzyme above) [DB] |

### Inferences
- The two Km values straddle the likely free NADH concentration. Km for NADH is 7 µM and for NADPH 28 µM. A free NAD+/NADH ratio of 101 to 320 puts free NADH one-hundredth to one-three-hundredth of the free NAD+ level. Without an absolute cytosolic NAD+ concentration this cannot be turned into a micromolar NADH value, so the comparison stops here. This is the single number that would settle the question.
- Two regimes follow from the constants. Where NADPH is saturating and NADH is below its Km, the NADPH reaction carries most of the flux, because the two kcat values at saturation are nearly equal. Where NADH rises to its Km or above, the NADH reaction gains, because its Km is four times lower. The gpd1Δ gpd2Δ mutant is in the second regime by the NADH accumulation Ansell et al. report.
- The model carries both reactions with identical bounds and the same gene rule, so flux balance analysis is free to choose either. No literature source was found that discusses how stoichiometric models should assign Hom6 between the two, and the assignment the model makes is a solver outcome rather than a curated statement.
- The cofactor question does not decide the lethality question. Both `r_0546` and `r_0547` draw on the same upstream carbon, and the capacity limit found under Q5 sits on `r_0215`, upstream of the branch between them. Closing one reaction moves flux to the other.

### Gaps
- No absolute cytosolic concentration of free NADH, NADPH, NAD+ or NADP+ was obtained. Park et al. 2016 hold them in a supplementary table that would not open, and Canelas et al. 2008 is behind a subscription. The Canelas abstract gives no anaerobic value either, so the ratio quoted applies to aerobic glucose-limited chemostats only.
- No in vivo measurement of Hom6 cofactor use was found, by any method.
- No cofactor-balance or 13C study was found that resolves NADH from NADPH use at this step.

---

## Q3. Feedback regulation of the pathway

### Takeaway
The pathway's only quantified feedback control is at its first step. Threonine inhibits Hom3 with an IC50 of 5.4 mM, against an intracellular threonine pool of 4 to 6 mM, so the enzyme sits near its half-inhibition point during ordinary growth. No feedback inhibition of Thr1 or of Hom6 by threonine or methionine was found in any source. Ilv1 is inhibited by isoleucine, with no constant reported. Cha1 transcription needs serine or threonine as inducer and no CHA1 mRNA is detected on ammonium or proline. Gcn4 controls amino acid biosynthetic genes broadly, but the specific target list for this pathway was not verified.

### Cited Findings
| Claim | Evidence |
|---|---|
| For wild-type Hom3 with threonine, "the half-maximal inhibitory concentration (IC50) was determined to be 5.4 ± 0.12 mM". The authors call this in agreement with previously reported IC50 values. No Ki is reported. | [Isogai et al. 2024, Appl Environ Microbiol 90:e00155-24, PMID 38456673, doi:10.1128/aem.00155-24](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022571/) [FT, Results, Methods and Table 1] |
| The same paper gives intracellular threonine in yeast as "approximately 4 to 6 mM", citing an earlier study that was not read here. | [Isogai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022571/) [FT, citing an unread reference] |
| Wild-type Hom3 kinetics without threonine (mean ± SE, three experiments): for aspartate, Km 3.8 ± 0.36 mM, kcat 55 ± 1.5 s⁻¹, kcat/Km 15 s⁻¹ mM⁻¹; for ATP, Km 0.83 ± 0.044 mM, kcat 54 ± 0.78 s⁻¹, kcat/Km 65. Specific activity without threonine is 41.3 U/mg. The theoretical monomer mass is 60.2 kDa, and 10 mM threonine shifts the enzyme from about 130 kDa to about 350 kDa on blue native PAGE. | [Isogai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022571/) [FT, Table 1 and Fig. 3 legend] |
| The A462T variant found in a threonine-accumulating mutant is "completely insensitive to Thr feedback inhibition even in the presence of 50 mM Thr" and keeps wild-type turnover (kcat 55 s⁻¹ for aspartate). | [Isogai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022571/) [FT] |
| CHA1 transcription is induced by serine or threonine, and CHA1 mRNA is not detected in cells grown on ammonium or on proline. Induced haploid ilv1 CHA1 strains do not require isoleucine, so Cha1 can replace Ilv1 when it is induced. | [Petersen et al. 1988, Genetics 119:527-534, PMID 2841185, doi:10.1093/genetics/119.3.527](https://pmc.ncbi.nlm.nih.gov/articles/PMC1203438/) [ABS] |
| The CHA1 polypeptide is homologous with other serine and threonine dehydratases. A separate study identifies a promoter element that confers serine and threonine inducibility on other genes, and an Abf1 binding site. Neither abstract gives fold-induction values. | [Bornaes et al. 1992, Genetics 131:531-539, PMID 1628804](https://pmc.ncbi.nlm.nih.gov/articles/PMC1205027/) [ABS]; [Bornaes et al. 1993, Mol Cell Biol 13:7604-7611, PMID 8246977](https://pmc.ncbi.nlm.nih.gov/articles/PMC364832/) [ABS] |
| A His480Tyr variant of Ilv1 is "markedly insensitive to feedback inhibition by Ile, but was not upregulated by valine". No constant is given. | [Isogai et al. 2022, Appl Environ Microbiol 88:e02130-21, PMID 35020456, doi:10.1128/aem.02130-21](https://pmc.ncbi.nlm.nih.gov/articles/PMC8904041/) [ABS] |
| For Thr1 the only regulatory statement found is a phenotype: "increasing levels of threonine, but not other amino acids, overcome the homoserine toxicity of thr1Delta mutants". This is rescue of toxicity, not enzyme inhibition. | [Kingsbury & McCusker 2010, Eukaryot Cell 9:717-728, PMID 20305002, doi:10.1128/EC.00044-10](https://pmc.ncbi.nlm.nih.gov/articles/PMC2863960/) [ABS] |
| Accumulation of aspartate semialdehyde, the substrate of Hom6, "attenuates the GAAC transcriptional response by accelerating degradation of Gcn4". | [Rawal, Qiu & Hinnebusch 2014, PLoS Genet 10:e1004534, PMID 25079372, doi:10.1371/journal.pgen.1004534](https://pmc.ncbi.nlm.nih.gov/articles/PMC4117449/) [ABS] |
| Gcn4p is required for full induction by 3-aminotriazole of "at least 539 genes", and "Genes in every amino acid biosynthetic pathway except cysteine" were Gcn4p targets. | [Natarajan et al. 2001, Mol Cell Biol 21:4347-4368, PMID 11390663](https://pmc.ncbi.nlm.nih.gov/articles/PMC87095/) [FT, abstract and the first part of the text read verbatim] |

### Inferences
- The brake is at the entrance. Hom3 is the only aspartate kinase in the model's representation of this pathway and the only producer of 4-phospho-L-aspartate [repo]. With an IC50 of 5.4 mM and a pool of 4 to 6 mM, threonine holds the enzyme near half activity in a growing cell. Any route that pushes 3 mmol/gDW/h of carbon into homoserine would raise the threonine pool further and tighten that inhibition, unless the threonine is removed as fast as it is made.
- The model has no representation of this control. The feedback is a property of the enzyme, not of the network, so flux balance analysis cannot express it except as a bound.
- Cha1 cannot be assumed active on ammonium. The task's model facts have threonine leaving through `r_0692` (Cha1) or `r_0693` (Ilv1). On ammonium, which is the nitrogen source in the anaerobic simulation, CHA1 mRNA is not detected, so the cytosolic deamination route is not expressed. Ilv1 remains, in the mitochondrion. This repeats the structural lead the report already raised, now with the regulation stated from the primary abstract.
- Isoleucine inhibition of Ilv1 adds a second brake on the catabolic exit, because the 2-oxobutanoate that Ilv1 makes is the precursor of isoleucine as well as of propanal.
- Hom6 itself carries no known feedback inhibition. Control of this branch acts at Hom3 and, for the exits, at Cha1 and Ilv1.

### Gaps
- No Ki for Hom3 inhibition by threonine was found, only the IC50. The earlier IC50 values that Isogai et al. cite were not read.
- No numeric constant for Ilv1 inhibition by isoleucine or activation by valine was found.
- Whether HOM3, HOM2, HOM6, THR1 and THR4 are individually Gcn4 targets was not verified in the primary text of Natarajan et al. 2001. Only the abstract-level statement about amino acid pathways was read verbatim.
- No fold-induction value for CHA1 on serine or threonine was obtained.
- No study was found on how any of this regulation behaves anaerobically.

---

## Q4. What feedback-resistant HOM3 alleles achieve

### Takeaway
Deregulating aspartate kinase raises the threonine pool 8 to 30 times, and the authors who pushed it hardest put the ceiling at about 400 nmol per mg of dry weight, summed over cells and medium, with excretion as the suspected limit. Expressed per gram of dry weight that ceiling is 0.4 mmol, which the model's propanol route would produce in about nine minutes. No paper in this set reports a specific excretion rate, and none ran anaerobically.

### Cited Findings
| Claim | Evidence |
|---|---|
| Hydroxynorvaline-resistant mutants "produce between 15 and 30 times more threonine than the wild type does", carrying a HOM3 allele whose aspartate kinase is totally or partially insensitive to threonine feedback. | [Ramos & Calderón 1992, Appl Environ Microbiol 58:1677-1682, PMID 1622238, doi:10.1128/aem.58.5.1677-1682.1992](https://pmc.ncbi.nlm.nih.gov/articles/PMC195657/) [ABS] |
| A HOM3-R2 allele accumulates "14-times and 8-times more threonine than the wild-type" on a multicopy plasmid and when integrated. | [Martín-Rendón et al. 1993, Curr Genet 24:465-471, PMID 8299165, doi:10.1007/BF00351707](https://doi.org/10.1007/BF00351707) [ABS] |
| With HOM3-R2 under a galactose promoter, intracellular threonine reached 355 nmol/mg dry weight with 72 nmol/mg extracellular at 38 h, while the control strain accumulated "less than 35 and 85 nmol of threonine/mg (dry weight)" in glucose and galactose media. Maximum growth rates were 0.26 ± 0.03 h⁻¹ in glucose and 0.18 ± 0.01 h⁻¹ in galactose medium, at 30 °C with shaking at 200 rpm. | [Farfán, Aparicio & Calderón 1999, Appl Environ Microbiol 65:110-116, PMID 9872767, doi:10.1128/aem.65.1.110-116.1999](https://pmc.ncbi.nlm.nih.gov/articles/PMC90990/) [FT, tables read as flattened text; the figures are images and were not read] |
| The same paper puts the ceiling for all its gene manipulations at "around 400 nmol/mg (dry weight)" summed over cells and medium, and attributes it to the efflux system: "this seems to be the upper limit, which may be influenced by the efflux system for this amino acid". Overproducers reached lower final cell densities, and threonine overproduction also raises homoserine. | [Farfán, Aparicio & Calderón 1999](https://pmc.ncbi.nlm.nih.gov/articles/PMC90990/) [FT] |
| Cha1 lowers threonine accumulation, mainly in stationary phase; a Cha1-negative strain reached about twofold higher threonine at 38 h. | [Farfán, Aparicio & Calderón 1999](https://pmc.ncbi.nlm.nih.gov/articles/PMC90990/) [FT] |
| Threonine overproduction "affects other cellular functions such as the accumulation of other amino acids, the cell growth and metabolite excretion", and the cha1 mutation "is only effective when a certain amount of threonine is reached". | [Farfán & Calderón 2000, Enzyme Microb Technol 26:763-770, PMID 10862883, doi:10.1016/S0141-0229(00)00169-1](https://doi.org/10.1016/S0141-0229(00)00169-1) [ABS] |
| In a survey of gene amplifications, "only the amplification of the HOM3 alleles leads to threonine and, in some instances, to homoserine overproduction", and "the main control is exerted by inhibition of the aspartate kinase". | [Farfán, Martín-Rendón & Calderón 1996, Biotechnol Bioeng 49:667-674, PMID 18626862, doi:10.1002/(SICI)1097-0290(19960320)49:6<667::AID-BIT8>3.0.CO;2-M](https://doi.org/10.1002/(SICI)1097-0290(19960320)49:6%3C667::AID-BIT8%3E3.0.CO;2-M) [ABS] |

### Inferences
- The ceiling in model units. 400 nmol per mg of dry weight is 0.4 mmol per gram of dry weight, accumulated over 38 to 65 h of batch culture in cells and medium together. The model's 2.8 mmol/gDW/h of propanol would pass that quantity of threonine in 0.14 h, about nine minutes. The comparison is between an accumulated pool and a rate, so it bounds the magnitude rather than measuring one: no specific rate can be derived from these papers, because they report neither biomass per litre nor a time-resolved excretion rate.
- Removing the feedback is not enough. Strains in which aspartate kinase is fully insensitive to threonine still stop at this ceiling, and their authors name efflux, not the kinase, as the next limit. The model has no efflux limit for threonine, and the route it uses avoids the question by converting threonine to propanol inside the cell.
- Overproduction costs growth. Lower final cell densities and the authors' statement about a deleterious effect are consistent with the pathway not being free to run far above its biosynthetic setting.
- Direction of the comparison. These experiments raise threonine by removing a brake while the carbon supply is unchanged. The model's knockout instead pulls carbon through the pathway to dispose of NADH. Neither matches the other exactly, so the 8- to 30-fold figures bound what deregulation alone achieves, not what the pathway could do under a redox pull.

### Gaps
- No threonine excretion rate in mmol/gDW/h exists in any of these papers.
- None of the cultures was anaerobic; the 1999 paper does not state its aeration, and shaking at 200 rpm suggests aerobic growth without confirming it.
- Ramos & Calderón 1992, Farfán & Calderón 2000 and Farfán et al. 1996 were read as abstracts only, so their pool values and conditions are unknown here.
- The figures of the 1999 paper, which carry the time courses, are images and were not read.

---

## Q5. Enzyme amount, turnover number and the capacity of each step

### Takeaway
Aspartate kinase is the limiting step, and its capacity falls about eleven times short of what the model asks of the pathway. Using the median abundance across untreated proteome studies (1.6 × 10⁴ molecules per cell), a measured turnover number of 55 s⁻¹ and a dry weight of 1.9 × 10⁻¹¹ g per cell, Hom3 can carry about 0.27 mmol/gDW/h before any inhibition. The threonine the model needs for protein is 0.068 mmol/gDW/h at a growth rate of 0.29 h⁻¹, and 0.169 mmol/gDW/h counting the methionine and isoleucine branches, so the measured capacity is about 1.6 times the biosynthetic requirement and half-inhibition would bring it below the requirement. Hom6 is not limiting: at 2.8 × 10⁴ molecules per cell and 563 s⁻¹ it reaches about 5 mmol/gDW/h. For the other six enzymes no yeast turnover number was found, so only the abundance side of their capacity is known.

### Cited Findings
| Claim | Evidence |
|---|---|
| Median abundance of untreated cultures, in molecules per cell, computed here from the rows SGD lists for each locus (all attributed to Ho et al. 2018, which unified 21 datasets into molecules per cell): Hom3 15,784 (17 untreated rows of 25); Hom2 30,848 (19 of the rows read); Hom6 27,971 (20 of 30); Thr1 10,860 (19 of 28); Thr4 50,015 (19 of the rows read); Ilv1 12,010 (18 of 25); Cha1 8,233 (13 of 21); Gly1 31,252 (18 of the rows read). | [SGD protein pages](https://www.yeastgenome.org/locus/YJR139C/protein) for YER052C, YDR158W, YJR139C, YHR025W, YCR053W, YER086W, YCL064C and YEL046C [SGD]; source dataset [Ho, Baryshnikova & Brown 2018, Cell Syst 6:192-205, PMID 29361465, doi:10.1016/j.cels.2017.12.004](https://doi.org/10.1016/j.cels.2017.12.004) [ABS] |
| Reported abundances span more than an order of magnitude per gene. For Hom6 the untreated rows run from 3,210 (Mazumder 2013) to 221,042 (Lahtvee 2017, CEN.PK); for Hom3 from 5,615 to 60,987. | [SGD protein pages](https://www.yeastgenome.org/locus/YER052C/protein) [SGD] |
| Protein half-lives: Hom3 16.3 h, Hom2 17.3 h, Hom6 11.7 h, Thr1 12.4 h, Thr4 10.3 h, Ilv1 8.2 h, Gly1 7.2 h, Cha1 1.5 h. | [SGD protein pages](https://www.yeastgenome.org/locus/YCL064C/protein), citing Christiano et al. 2014 [SGD] |
| Under nitrogen starvation, abundance rises for Hom2 (21,465 to 35,066) and Thr1 (7,739 to 14,638) and falls for Gly1 (136,602 to 40,343) and Cha1 (12,892 to 6,538), all in the Breker et al. 2013 dataset. No anaerobic condition appears in any row. | [SGD protein pages](https://www.yeastgenome.org/locus/YDR158W/protein) [SGD] |
| Hom3 turnover number: 55 ± 1.5 s⁻¹ for aspartate and 54 ± 0.78 s⁻¹ for ATP, with a specific activity of 41.3 U/mg, all without threonine. | [Isogai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11022571/) [FT, Table 1 and Fig. 3 legend] |
| Hom6 turnover number: 563 s⁻¹ with aspartate semialdehyde variable and NADH saturating, 530 s⁻¹ with NADPH saturating, 368 s⁻¹ with NADH variable, 521 s⁻¹ with NADPH variable, all at pH 7.5 and 25 °C. | [UniProt P31116](https://rest.uniprot.org/uniprotkb/P31116.txt) [DB], from [Jacques et al. 2001, PMID 11341914](https://doi.org/10.1016/S0167-4838(00)00203-X) [ABS] |
| Conversion factor for yeast: 1.9 × 10⁻¹¹ g cell dry weight per cell, and 5.6 × 10⁻¹⁴ L aqueous volume per cell. | [Park et al. 2016, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4912430/) [FT] |
| No turnover number from a yeast enzyme was found for Hom2, Thr1, Thr4, Ilv1, Cha1 or Gly1. | Europe PMC and BRENDA searches [DB]; BRENDA's kinetic tables did not render, so this is an absence in what was read, not a check of BRENDA |

### Inferences
Assumptions used in every line below, stated once: cell dry weight 1.9 × 10⁻¹¹ g per cell (Park et al. 2016, exponential growth on 2 % glucose with yeast nitrogen base); abundance equal to the median of the untreated rows listed above, which come from aerobic cultures in SD, SC, YEPD or F1 medium and from several strain backgrounds; every molecule of the protein catalytically active; the enzyme saturated with its substrates; and no feedback inhibition. Each of these pushes the estimate upward, so the numbers are ceilings.

Conversion: 1 g dry weight holds 1 / (1.9 × 10⁻¹¹) = 5.26 × 10¹⁰ cells, so N molecules per cell is N × 5.26 × 10¹⁰ / 6.022 × 10²³ mol/gDW, which is N × 8.74 × 10⁻¹¹ mmol/gDW.

| Enzyme | Gene | Median molecules/cell | mmol enzyme/gDW | Measured yeast kcat | Vmax (mmol/gDW/h) | kcat needed for 3.0 mmol/gDW/h |
|---|---|---|---|---|---|---|
| Hom3 | YER052C | 15,784 | 1.38 × 10⁻⁶ | 55 s⁻¹ | **0.27** | 604 s⁻¹ |
| Hom2 | YDR158W | 30,848 | 2.70 × 10⁻⁶ | not found | not computable | 309 s⁻¹ |
| Hom6 | YJR139C | 27,971 | 2.44 × 10⁻⁶ | 563 s⁻¹ | **4.96** | 341 s⁻¹ |
| Thr1 | YHR025W | 10,860 | 9.49 × 10⁻⁷ | not found | not computable | 878 s⁻¹ |
| Thr4 | YCR053W | 50,015 | 4.37 × 10⁻⁶ | not found | not computable | 191 s⁻¹ |
| Ilv1 | YER086W | 12,010 | 1.05 × 10⁻⁶ | not found | not computable | 794 s⁻¹ |
| Cha1 | YCL064C | 8,233 | 7.20 × 10⁻⁷ | not found | not computable | 1,159 s⁻¹ |
| Gly1 | YEL046C | 31,252 | 2.73 × 10⁻⁶ | not found | not computable | 305 s⁻¹ |

- Hom3 arithmetic: 15,784 × 8.74 × 10⁻¹¹ = 1.38 × 10⁻⁶ mmol/gDW; 55 s⁻¹ × 3600 s/h = 1.98 × 10⁵ h⁻¹; product 0.273 mmol/gDW/h. A second route gives the same answer: 1.38 × 10⁻⁶ mmol/gDW × 60,200 g/mol = 0.083 mg enzyme per gDW, and 41.3 µmol min⁻¹ mg⁻¹ × 0.083 mg × 60 min/h = 0.21 mmol/gDW/h. The two estimates bracket 0.21 to 0.27.
- Hom6 arithmetic: 27,971 × 8.74 × 10⁻¹¹ = 2.44 × 10⁻⁶ mmol/gDW; 563 s⁻¹ × 3600 = 2.03 × 10⁶ h⁻¹; product 4.96 mmol/gDW/h. Using the cofactor-limited turnover number of 368 s⁻¹ instead gives 3.24 mmol/gDW/h.
- The spread in abundance does not rescue Hom3. At the highest untreated value reported for Hom3 (60,987 molecules per cell, Lahtvee 2017) the ceiling is 1.06 mmol/gDW/h, and at the lowest (5,615) it is 0.10. Across the whole reported range, and with no feedback inhibition, Hom3 never reaches 3.0 mmol/gDW/h.
- Feedback inhibition removes the remaining margin. With an IC50 of 5.4 mM and an intracellular threonine pool of 4 to 6 mM (Q3), the in vivo rate is near half of the uninhibited ceiling, about 0.14 mmol/gDW/h. That is below the biosynthetic requirement of the next point, so either the enzyme in a growing cell is inhibited less than half, or it is more abundant than the aerobic median.
- The biosynthetic requirement. The protein pseudoreaction needs 0.235173 mmol threonine, 0.081497 mmol methionine and 0.265490 mmol isoleucine per gram of dry weight [repo]. Isoleucine is made from threonine through 2-oxobutanoate (Ilv1). At the knockout's growth rate of 0.29 h⁻¹ that is 0.068 mmol/gDW/h of threonine, 0.024 of methionine and 0.077 of isoleucine, so 0.169 mmol/gDW/h through Hom6 and through Hom3. The uninhibited Hom3 ceiling is 1.6 times that, and the inhibited rate about 0.8 times it. A pathway that runs near its regulated ceiling in the wild type is consistent with the 8- to 30-fold gains that deregulating alleles produce (Q4) and with the ceiling those alleles hit.
- What the model asks for. 3.0 mmol/gDW/h through `r_0546` requires the same flux through `r_0215` and `r_0219`, because the chain is linear [repo]. That is 11 times the uninhibited Hom3 ceiling, 21 times the inhibited rate, and 18 times the biosynthetic requirement.
- Hom6 is not the bottleneck. Its measured turnover number clears the 341 s⁻¹ that its abundance implies for 3 mmol/gDW/h, with the NADH-saturated value of 563 s⁻¹ and with the cofactor-variable value of 368 s⁻¹. This is a second, independent reason not to curate `r_0546`: the enzyme has both the right cofactor and enough capacity. The shortfall is upstream.
- The other six steps cannot be sized. Their required turnover numbers run from 191 s⁻¹ (Thr4) to 1,159 s⁻¹ (Cha1). Those are high but not impossible values, so nothing can be concluded about them without measurements.
- Cha1 carries a further limit beyond abundance. Its half-life is 1.5 h, the shortest of the eight, and its gene is not transcribed on ammonium (Q3), so its 8,233 molecules per cell is an upper bound for a condition in which it is expressed at all.

### Gaps
- Every abundance comes from an aerobic culture. No anaerobic proteome value exists in the SGD rows for any of the eight genes, and the glucose-excess, oxygen-free condition the model simulates is not represented.
- Ho et al. 2018 is behind a subscription. The medians above were computed here from the per-study rows SGD displays, not taken from the paper's own unified value, and SGD does not display that value.
- The abundance tables for Hom2, Thr4 and Gly1 were truncated in reading after the Tkach et al. rows, so one or two untreated rows per gene were not included in those medians.
- Turnover numbers for Hom2, Thr1, Thr4, Ilv1, Cha1 and Gly1 were not found for the yeast enzymes. BRENDA holds 89 Km and 25 turnover values for EC 1.1.1.3 alone that could not be rendered, and the other EC numbers were not searched there.
- The 55 s⁻¹ for Hom3 is for the purified enzyme with aspartate as the variable substrate. In vivo the aspartate pool relative to its Km of 3.8 mM was not established, so the enzyme may work below saturation and the ceiling may be lower still.
- No independent measurement of cell dry weight per cell was obtained. The 1.9 × 10⁻¹¹ g per cell is a conversion factor stated in the Methods of Park et al. 2016 and cited there to another paper, which was not read. Lahtvee et al. 2017, which would give both abundance and dry weight from one dataset, is behind a subscription.
- The model's wild-type `r_0546` flux of 0.19 mmol/gDW/h equals the threonine, methionine and isoleucine requirement at the wild-type growth rate of 0.33 h⁻¹ (0.58 mmol/gDW × 0.33 h⁻¹) [repo].

---

## Q6. Measured flux into n-propanol, and whether threonine catabolism answers a redox demand

### Takeaway
The quantity of n-propanol wild-type yeast makes, and the fact that it comes from threonine, were established in `G_glycine_propanol.md` and are not repeated here. What this question adds is the control signal. In anaerobic wine fermentation propanol is made only during growth and before nitrogen runs out, and the published work frames fusel alcohol formation as nitrogen catabolism through the Ehrlich pathway. No study was found that tests whether this route responds to a redox demand. The one place where redox is raised, the discussion of Crépin et al. 2017, is a suggestion without an experiment behind it.

### Cited Findings
| Claim | Evidence |
|---|---|
| In anaerobic synthetic grape-juice fermentation (strain EC1118, 240 g/L glucose, 180 mg N/L, 28 °C, fermentation locks to maintain anaerobiosis), propanol "is produced exclusively during growth, before nitrogen depletion in the medium". It originates entirely from the catabolism of intracellular threonine, 19 % from consumed threonine and 81 % from threonine newly made from the aspartate pathway. | [Crépin et al. 2017, Appl Environ Microbiol 83:e02617-16, PMID 28115380, doi:10.1128/AEM.02617-16](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311416/) [FT, main text, Results, Discussion and Methods; Data Set S6, which holds the volatile concentrations, could not be opened] |
| The same paper states that "the main role of the catabolism of most of the consumed amino acids is to supply nitrogen" for de novo amino acid synthesis, and raises redox only as a possibility: making amino acid precursors from glucose affects "yeast energetic and redox states through the demand for ATP, NAD, and NADPH cofactors", and product formation "may be modulated depending on the extent of the synthesis of amino acid precursors from glucose". | [Crépin et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5311416/) [FT, Discussion] |
| A 2026 review describes higher alcohol formation as shaped collectively by nutrient sensing, respiratory metabolism, redox homeostasis and end-product stress, naming transcription factors that act through membrane integrity, redox balance and stress tolerance. It reports no experiment separating redox demand from nitrogen status. | [Chen et al. 2026, Front Microbiol 17, doi:10.3389/fmicb.2026.1980949, PMID 43042180](https://doi.org/10.3389/fmicb.2026.1980949) [ABS] |
| Two Europe PMC searches, one for higher alcohols with redox in Saccharomyces fermentation (290 hits) and one for fusel alcohol with NADH in yeast (42 hits), returned no study testing whether fusel alcohol formation responds to redox demand rather than to nitrogen status. The records that mention redox do so in a metabolic engineering context, where NAD(P)H is rebalanced deliberately. | Europe PMC REST searches, first result page of each [DB] |

### Inferences
- The measured control signal is nitrogen, not redox. Propanol tracks the growth phase and nitrogen availability. The report already notes, from Godillot et al. 2022 in `G_glycine_propanol.md`, that propanol serves as a marker of assimilable nitrogen and responds to inorganic nitrogen addition while other higher alcohols do not. Nothing found here links the route to NADH status.
- This bears directly on the model's escape route. The model uses the threonine route as an NADH sink that scales with the redox burden. In the published data the route scales with nitrogen and with growth, and in the real double mutant anaerobic growth stops altogether. A sink that is not regulated by redox cannot expand to meet a redox demand.
- No specific rate can be derived. The propanol concentrations and the biomass of Crépin et al. 2017 are in supplementary data sets that could not be opened, so a value in mmol/gDW/h is not available from that paper. The yield comparison in `G_glycine_propanol.md` (roughly 60 to 300 times the observed yields) remains the quantitative statement of the gap.
- An internal comparison is available instead. At a growth rate of 0.29 h⁻¹ the model's biomass needs 0.068 mmol/gDW/h of threonine [repo], while 2.8 mmol/gDW/h leaves as propanol. The overflow is about 41 times the threonine the cell builds into protein. This is arithmetic on model and repository numbers, not a measurement.

### Gaps
- No absolute propanol concentration, biomass concentration or fermentation duration was obtained from Crépin et al. 2017, so no specific rate in mmol/gDW/h was derived from a measurement.
- No experiment was found that imposes an NADH surplus and measures propanol or threonine catabolism. That experiment, in a gpd1Δ gpd2Δ strain, remains the decisive missing measurement the report already names.
- Only the first result page of each Europe PMC search was examined.

---

## Q7. What enzyme-constrained yeast models report about this knockout

### Takeaway
No enzyme-constrained yeast model paper was found that reports anaerobic gpd1Δ gpd2Δ lethality, or that claims enzyme capacity constraints correct anaerobic gene-essentiality false positives. GECKO, Yeast8 and pcYeast simulate anaerobic conditions, but none of the parts read mentions GPD1, GPD2 or glycerol-3-phosphate dehydrogenase in a knockout context. This is an absence in the sources read, not a demonstration that the question has been asked and answered negatively.

### Cited Findings
| Claim | Evidence |
|---|---|
| The GECKO paper simulates anaerobic conditions by blocking oxygen uptake, reports "a small Janusian region at high growth rates during anaerobic conditions" with a slight tradeoff between ethanol and glycerol production, and modified some reaction reversibilities for proper glycerol production. Its only knockout case study is NDI1. Gene essentiality is not evaluated, and GPD1 and GPD2 are not mentioned. | [Sánchez et al. 2017, Mol Syst Biol 13:935, PMID 28779005, doi:10.15252/msb.20167411](https://pmc.ncbi.nlm.nih.gov/articles/PMC5572397/) [FT, abstract and the first part of the text verbatim; the remainder read as a page summary] |
| Yeast8 generates ecYeast8 with the GECKO framework, compares Yeast7 and Yeast8 on gene essentiality accuracy, and simulates aerobic and anaerobic growth under glucose and nitrogen limitation. Its essential gene list comes from the Yeast Deletion Project. GPD1, GPD2 and glycerol-3-phosphate dehydrogenase do not appear in the parts read. | [Lu et al. 2019, Nat Commun 10:3586, PMID 31395883, doi:10.1038/s41467-019-11581-3](https://pmc.ncbi.nlm.nih.gov/articles/PMC6687777/) [FT, abstract and the first part of the text verbatim; the remainder read as a page summary, and the final section unread] |
| pcYeast reports that under glucose limitation a mitochondrial constraint limits growth at the onset of ethanol formation. Anaerobic conditions, gene essentiality, GPD1 and GPD2 are not mentioned in the parts read. | [Elsemman et al. 2022, Nat Commun 13:801, PMID 35145105, doi:10.1038/s41467-022-28467-6](https://pmc.ncbi.nlm.nih.gov/articles/PMC8831649/) [FT, abstract and the first part of the text verbatim; the remainder read as a page summary] |
| GECKO 2.0 produces a catalogue of enzyme-constrained models. Its abstract makes no statement about anaerobic gene essentiality. | [Domenzain et al. 2022, Nat Commun 13:3766, PMID 35773252, doi:10.1038/s41467-022-31421-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9246944/) [ABS] |

### Inferences
- The question appears to be open. Enzyme-constrained yeast models are evaluated on growth rates, overflow metabolism and aggregate gene-essentiality accuracy, not on individual anaerobic false positives, so a result on this knockout would not be expected in these papers even if the models produced one.
- Nothing in these papers establishes that an enzyme-constrained formulation would close the gpd1Δ gpd2Δ escape. It would do so only if the capacity constraint it assigns to aspartate kinase were near the measured value computed under Q5, which depends on the turnover number and abundance the model's own parameter files carry.

### Gaps
- Full texts of Yeast8, GECKO and pcYeast were read only in part, so a statement about GPD1 or GPD2 in a later section would have been missed.
- GECKO 2.0, Yeast9 and more recent enzyme-constrained models were read as abstracts only.
- No search was made of the supplementary gene-essentiality tables of these papers, which is where a per-gene result would sit.

---

## Verdict on the report's Family H statements

The Hom6 NADH verdict holds. The correction is an addition rather than a reversal.

The report states: "By the kcat/Km ratio, computed here, NADH is the more efficient cofactor by about 2.8-fold."

Corrected: by the kcat/Km ratio NADH is the more efficient cofactor by about 2.8-fold where the cofactor is below saturation (5.3 × 10⁷ against 1.9 × 10⁷ M⁻¹ s⁻¹). In the companion series, with the cofactor saturating and aspartate semialdehyde as the variable substrate, kcat is 563 s⁻¹ with NADH and 530 s⁻¹ with NADPH, so at saturating cofactor the two forms are within 6 % of each other. All of these values are for the reductive direction at pH 7.5 and 25 °C; the oxidative direction was measured at pH 9.0 to 9.5 and is three orders of magnitude less efficient.

The report also states, in the Gaps table: "Track 2 (Hom6 cofactor use, threonine-pathway capacity and regulation) was not completed. Hom6 rests on one database record of in vitro kinetics."

Corrected: the database record has been checked against the primary abstract, which gives the direction, the pH and the order of magnitude of kcat/Km, and against UniProt's full kinetic block, which carries eight Km values and eight turnover numbers. The remaining gap is in vivo: no measurement of Hom6 cofactor use in a living cell was found, and no absolute cytosolic NADH concentration was obtained.

One further sentence in the report needs no change but gains support. The report says the model's problem is "real biology at the wrong scale, a capacity problem". The capacity shortfall can now be located and sized: it is at `r_0215` (aspartate kinase), it is about elevenfold, and it rests on one measured turnover number, one measured IC50 and one abundance distribution.
