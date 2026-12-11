# Family L: glycerolipid backbone synthesis without Gpd1/Gpd2, and the cytosol-erm / cytosol-lp transport reactions

Scope: S. cerevisiae only unless labelled. Reading status is marked for every source: [full text] = article body read; [abstract] = abstract or record page only; [snippet] = seen only in a search-engine summary, not opened. Model facts come from the local repository (`model/yeast-GEM.yml`, `model/reactions.tsv`, git history). They describe the model and are not biological evidence.

## Q1. How does gpd1Δ gpd2Δ make glycerolipid backbones aerobically, and what is its aerobic phenotype?

### Takeaway
gpd1Δ gpd2Δ makes no detectable glycerol, yet grows aerobically on glucose without any reported supplement, at about half the wild-type rate. It does not grow anoxically because it cannot re-oxidise NADH, and external electron acceptors rescue it. The only route the literature offers for its glycerolipid backbone is acylation of DHAP followed by NADPH-dependent reduction of acyl-DHAP. No paper was found that measured G3P levels, lipid composition or backbone labelling in the double mutant itself.

### Cited Findings
- Deleting both GPD1 and GPD2 abolishes detectable glycerol production. The double mutant is highly osmosensitive and fails to grow under anoxic conditions. The anoxic defect comes with strong intracellular NADH accumulation and is relieved by external acetaldehyde, which oxidises NADH. The authors conclude that glycerol formation is required as a redox sink for excess cytosolic NADH in anaerobic metabolism. Ansell et al. 1997, EMBO J 16:2179-2187, DOI 10.1093/emboj/16.9.2179 [abstract] — [PMC1169820](https://pmc.ncbi.nlm.nih.gov/articles/PMC1169820); [Chalmers record](https://research.chalmers.se/publication/83847)
- In aerobic semisynthetic medium with 20 g/L glucose, the parental strain grew at μ = 0.5 h⁻¹. The gpd1Δ and gpd2Δ single mutants were almost identical to it, and the gpd1Δ gpd2Δ double mutant grew at about half that rate. After a shift to anaerobiosis, the double mutant's CO2 evolution (fermentation) rate fell drastically. Acetoin restored it to aerobic levels and above, acting as an electron acceptor that was reduced to butanediol. Björkqvist et al. 1997, Appl Environ Microbiol 63:128-132, DOI 10.1128/aem.63.1.128-132.1997 [abstract] — [PMC168310](https://pmc.ncbi.nlm.nih.gov/articles/PMC168310)
- Neither abstract reports a supplement needed for aerobic growth of the double mutant. Neither reports G3P levels or lipid composition. — [PMC1169820](https://pmc.ncbi.nlm.nih.gov/articles/PMC1169820); [PMC168310](https://pmc.ncbi.nlm.nih.gov/articles/PMC168310)
- A search summary attributes to the Adler group the point that the double mutant grows aerobically even though its route to G3P, the glycerolipid precursor, is blocked. It does not explain how G3P is supplied. The snippet appeared next to the Påhlman et al. 2001 JBC paper on Gpp1/Gpp2, but the attribution was not verified. [snippet] — [JBC, Påhlman et al. 2001](https://www.jbc.org/article/S0021-9258(18)46540-4/fulltext)
- Guadalupe Medina et al. 2010 state that, without Gpd1 and Gpd2, glycerolipids can be made by reduction of the corresponding dihydroxyacetone (phosphate) esters, citing Athenstaedt et al. 1999. They add that the kinetics of this route have not been studied in anaerobic cultures. They also call G3P a key precursor of glycerolipids and suggest this role may affect the growth kinetics of their glycerol-free strains. Appl Environ Microbiol 76:190-195, DOI 10.1128/AEM.01772-09, PMID 19915031 [full text] — [PMC2798634](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634)
- In S. cerevisiae, both glycerolipid routes operate in vivo. Gat1p accepts G3P and DHAP, and 1-acyl-DHAP is reduced to lysophosphatidic acid by an NADPH-dependent reductase in lipid particles and ER. Without NADPH, acyl-DHAP was not converted further to LPA and PA. Athenstaedt et al. 1999, J Bacteriol 181:1458-1463, DOI 10.1128/jb.181.5.1458-1463.1999, PMID 10049376 [full text] — [PMC93534](https://pmc.ncbi.nlm.nih.gov/articles/PMC93534)
- Athenstaedt et al. 1999 did not use gpd1/gpd2 or gut1 mutants and do not quantify the DHAP-route flux. Their double-label (2-3H/U-14C glycerol) data give ratios, not fluxes, and the strain backgrounds differ. They report that the DHAP pathway is slightly preferred in gat1 and slc1 mutants. [full text] — [PMC93534](https://pmc.ncbi.nlm.nih.gov/articles/PMC93534)
- Separately, extra G3P is not harmful for lipids. In gpp1Δ gpp2Δ cells overexpressing GPD1, intracellular G3P rose more than 20-fold, with only a slight but significant effect on cardiolipin. [snippet] — [search summary pointing to the Påhlman et al. 2001 JBC page](https://www.jbc.org/article/S0021-9258(18)46540-4/fulltext)

### Inferences
- The double mutant grows aerobically on glucose without glycerol in the medium and makes no glycerol of its own. So glycerol kinase (Gut1) on glycerol cannot be its net backbone source, unless a trace of glycerol is present that the cited studies did not detect. Recycling of glycerophosphodiesters (for example glycerophosphocholine from PC turnover, see Zaremberg & McMaster 2002 under Q2) returns backbones that were already made, so it cannot supply net synthesis for growth. That leaves the acyl-DHAP route (Gat1/Gat2 on DHAP, then Ayr1 or an unidentified reductase with NADPH) as the only documented net source. The model's choice of this route for the double mutant therefore agrees with the literature.
- The halved aerobic growth rate could reflect lower backbone supply through the acyl-DHAP route, or a redox or osmotic burden. No source separates these causes.

### Gaps
- No measurement found of intracellular G3P, phospholipid/TAG content or composition, or backbone labelling in gpd1Δ gpd2Δ. The full texts of Ansell 1997 and Björkqvist 1997 were not accessible (PMC served abstract pages only). They may contain aerobic growth tables or a discussion of G3P supply.
- The aerobic growth rate of the double mutant is known only from Björkqvist's abstract ("about half" of 0.5 h⁻¹). No value from the full text and no medium details (for example yeast extract in "semisynthetic" medium, a possible glycerol/G3P source) were obtained.
- No experiment was found that deletes AYR1 (or GAT1/GAT2 singly) in a gpd1Δ gpd2Δ background. That would be the direct test of the acyl-DHAP route as the sole backbone source.

## Q2. Acyl-DHAP pathway enzymes: substrate specificity, cofactor, localisation, deletion phenotypes

### Takeaway
Gat1/Gpt2 (YKR067W) and Gat2/Sct1 (YBL011W) are the two sn-1 acyltransferases of glycerolipid synthesis, and both accept G3P and DHAP. Deleting both is lethal. Ayr1 (YIL124W) is an NADPH-dependent 1-acyl-DHAP reductase found on lipid droplets and in the ER, and also in the mitochondrial outer membrane. ayr1Δ is viable. It loses all lipid-particle ADR activity but keeps some microsomal activity, so at least one other reductase exists.

### Cited Findings
- YKR067w and YBL011w (named GAT1 and GAT2/SCT1) both encode G3P/DHAP dual-substrate sn-1 acyltransferases. Gat2p/Sct1p prefers 16-carbon acyl chains. Null mutations in both genes are synthetically lethal. Zheng & Zou 2001, J Biol Chem 276:41710-41716 [abstract] — [PubMed 11544256](https://pubmed.ncbi.nlm.nih.gov/11544256/)
- GAT1 and GAT2 encode the major G3P acyltransferase activities. Deleting either alone did not change growth, while deleting both stopped it. gat1Δ raised TAG synthesis and gat2Δ lowered it. Glycerophosphocholine production from PC rose about 5-fold in gat1Δ and fell about 10-fold in gat2Δ. Zaremberg & McMaster 2002, J Biol Chem 277:39035-39044 [abstract] — [SGD reference 12167660](https://www.yeastgenome.org/reference/12167660)
- Gat1p and Gat2p are microsomal GPATs, found in both perinuclear and cortical ER of growing cells. gat1Δ (not gat2Δ) was oleate-sensitive and did not accumulate oleate-induced lipid particles. Marr et al. 2012, J Biol Chem 287:10251-10264 [abstract] — [PMC3323052](https://pmc.ncbi.nlm.nih.gov/articles/PMC3323052)
- Relative specific activities (wild type) were as follows. Lipid particles: GAT 31.0, DHAPAT 9.3. 30,000 g microsomes: GAT 5.8, DHAPAT 2.4. 40,000 g microsomes: GAT 5.0, DHAPAT 0.9. Mitochondria: GAT 1.5, DHAPAT 2.6. Lipid particles of the gat1 mutant (TTA1) had neither significant GAT nor DHAPAT activity. ADR activity was found only in lipid particles and 30,000 g microsomes, not in mitochondria, and needed NADPH (NADH was not reported as a substrate). Athenstaedt et al. 1999 [full text] — [PMC93534](https://pmc.ncbi.nlm.nih.gov/articles/PMC93534)
- Ayr1p (YIL124w) is a major lipid-particle protein. Lipid particles and ER both have 1-acyl-DHAP reductase activity. ayr1Δ abolished ADR activity in lipid particles and lowered microsomal activity about 3-fold, implying at least one other microsomal reductase. Ayr1p was detected immunologically in both compartments. Expression in E. coli conferred ADR activity. Overexpressing Ayr1p 5-10-fold arrested growth, and ayr1 spores failed to germinate. Athenstaedt & Daum 2000, J Biol Chem 275:235-240, DOI 10.1074/jbc.275.1.235, PMID 10617610 [abstract; JBC full text returned HTTP 403] — [SGD reference 10617610](https://www.yeastgenome.org/reference/10617610)
- UniProt P40471 (AYR1_YEAST) records the following:
  - It is an NADPH-dependent 1-acyl-DHAP reductase (EC 1.1.1.101) that also acts on alkyl-DHAP. It is also a TAG lipase (EC 3.1.1.3).
  - Its catalytic activity is written with NADPH/NADP+, and NADP(+)-binding residues are annotated.
  - Subcellular location: lipid droplet (PMIDs 10515935, 10617610, 21820081, 24868093), ER (PMIDs 14562095, 28916712) and mitochondrial outer membrane (PMIDs 16407407, 28916712).
  - No transmembrane segments are annotated.
  - [database record] — [UniProt P40471](https://rest.uniprot.org/uniprotkb/P40471.txt)
- Ayr1 also has TAG lipase activity that mobilises lipid-droplet TAG. Ploier et al. 2013 [snippet] — [PMC3861654](https://pmc.ncbi.nlm.nih.gov/articles/PMC3861654)
- A later survey states that residual reductase activity in ayr1Δ shows at least one unidentified counterpart, and that Ayr1 is the only 1-acyl-DHAP reductase identified in yeast. Its localisation table lists Gpt2 and Ayr1 in ER and lipid droplets, and Sct1 in ER only. "Phosphatidic acid biosynthesis in the model organism yeast Saccharomyces cerevisiae - a survey" [snippet; PMC returned a browser-check page] — [PMC7613133](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7613133/)
- Model fact: the lipid-particle DHAP acyltransferase reactions (for example r_2320, 16:0) carry GPR YKR067W only. The ER-membrane ones (for example r_2312) carry YBL011W or YKR067W. AYR1 (YIL124W) is the sole gene for 8 reactions. These assignments agree with Gat1/Gpt2 being the lipid-particle GPAT/DHAPAT and with Ayr1 in both compartments. — local file `C:/Work/GitHub/yeast-GEM/model/yeast-GEM.yml`; [yeast-GEM repository](https://github.com/SysBioChalmers/yeast-GEM)

### Inferences
- The model's cofactor (NADPH) for acyl-DHAP reduction matches the biochemistry. Nothing supports changing it to NADH.
- ayr1Δ is viable (the 2000 abstract reports only a spore-germination defect, plus residual ER reductase). So a model with AYR1 as the only reductase gene overstates how essential AYR1 is in a gpd1Δ gpd2Δ background. Biologically, an unidentified ER reductase could also carry the DHAP-route flux.

### Gaps
- Kinetic constants (Km for DHAP vs G3P) of Gat1/Gat2 were not obtained. The Zheng & Zou and Zaremberg & McMaster full texts were not opened.
- Athenstaedt & Daum 2000 full text was blocked (HTTP 403), so their NADPH-vs-NADH numbers and the vegetative growth and lipid composition of ayr1Δ were not verified beyond the abstract.
- The identity of the residual (non-Ayr1) ER acyl-DHAP reductase is not known in the sources found.

## Q3. Topology: do these enzymes take DHAP and NADPH straight from the cytosol, or is a transporter or membrane barrier implied?

### Takeaway
For the lipid-droplet pool the answer is clear. Lipid droplets have a phospholipid monolayer and no aqueous interior, so LD-bound Ayr1 and Gat1 can only meet DHAP and NADPH in the cytosol, and an "lp transport" step has no physical meaning. The ER is less clear. Topology mapping of Gpt2/Gat1 places its conserved motifs on the luminal side, and the authors suggest the substrates may have to cross the ER membrane. No ER G3P/DHAP or NADPH transporter has been identified in yeast, and this luminal model contrasts with the usual view of cytosolic PA synthesis.

### Cited Findings
- Lipid droplets are a neutral-lipid core bounded by a phospholipid monolayer, with the aqueous cytosol as the continuous phase. Proteins that target LDs cannot have hydrophilic domains on both sides of the monolayer. In the hairpin (class I) topology, both ends of the protein face the cytosol whether in the ER or on LDs. Class II proteins bind the LD surface directly from the cytosol. Kory, Farese & Walther 2016, Trends Cell Biol 26:535-546, DOI 10.1016/j.tcb.2016.02.007 (general review covering yeast and mammalian cells) [full text, first 100k characters] — [PMC4976449](https://pmc.ncbi.nlm.nih.gov/articles/4976449/)
- Pagac et al. 2012 used dual topology reporters, cysteine accessibility to a membrane-impermeant alkylating agent in microsomes, protease protection of epitope tags, and membrane-impermeant lysine reagents on activity. They conclude that the most conserved motifs of Gpt2p/Gat1p, and its functionally relevant lysines, face the ER lumen. They propose that the first step of PA synthesis in yeast seems to occur in the ER lumen and that substrates may have to cross the ER membrane (paraphrased). Mol Microbiol 86:1156-1166, DOI 10.1111/mmi.12047 [abstract] — [Folia Fribourg record](https://folia.unifr.ch/unifr/documents/302541)
- The same group earlier reported that the conserved motif of Slc1p (the second acyltransferase), which holds the presumed active-site histidine, also faces the ER lumen. This contrasts with the assumed cytosolic active sites of bacterial and mammalian AGPATs. [snippet] — [PMC3196135](https://pmc.ncbi.nlm.nih.gov/articles/PMC3196135)
- Athenstaedt et al. 1999 make no statement about cytosolic orientation or about transport of DHAP or NADPH. They suggest that 1-acyl-DHAP is fairly water-soluble and may move between compartments (for example from lipid particles or ER to another membrane for reduction). [full text] — [PMC93534](https://pmc.ncbi.nlm.nih.gov/articles/PMC93534)
- UniProt annotates no transmembrane segment for Ayr1. It lists LD, ER and mitochondrial outer membrane locations, and an NADPH-regulated cation-selective channel activity in the outer mitochondrial membrane. — [UniProt P40471](https://rest.uniprot.org/uniprotkb/P40471.txt)

### Inferences
- **lp:** the model's lp metabolites (DHAP[lp], NADPH[lp], NADP+[lp]) stand for a pool that does not exist physically. A protein on a monolayer droplet sees cytosolic solutes. The transports r_3582/r_3583/r_3584 are bookkeeping for the cytosol-LD interface, not processes that could be absent in vivo. Blocking any of them has no biological justification.
- **erm:** Ayr1 has no annotated TM segment and also sits on LDs, so most likely it uses cytosolic NADPH. Even if the Gpt2 active site is luminal (Pagac et al. 2012), the luminal crossing would apply equally to G3P (model r_3534) and DHAP (r_3535). The crossing would also have to work in wild type, which makes all its PA through Gat1/Gat2 (Zheng & Zou 2001). So a missing transport cannot explain a defect specific to gpd1Δ gpd2Δ. Note too that the model's "erm" is a membrane compartment, separate from the ER lumen ("er"). The Pagac result therefore does not map onto blocking cytosol-erm transport.

### Gaps
- No yeast ER-membrane transporter for G3P, DHAP or pyridine nucleotides was found, and no study showed that the yeast ER membrane is impermeable to them. No full-text discussion of how luminal Gpt2 receives G3P/DHAP and acyl-CoA was accessible.
- Mammalian work (not checked here) suggests the ER lumen keeps a separate pyridine-nucleotide pool. Any such argument would be about another organism, and it concerns the lumen, not the membrane.

## Q4. Where do the erm and lp compartments and the gene-less transports come from in yeast-GEM?

### Takeaway
The compartments and transports are inherited. They were already in the Yeast 7.6 consensus model that started the yeast-GEM repository in 2016. They most likely come from the Yeast 7 lipid revision (Aung, Henry & Walker 2013), but its full text could not be opened to confirm this. In the model they form a large class: 88 gene-less, reversible transports between cytosol and erm or lp, covering acyl-CoAs, CoA, NADH, NADPH/NADP+, G3P and DHAP.

### Cited Findings
- Model compartments include `erm` (endoplasmic reticulum membrane) and `lp` (lipid particle), alongside `er` (lumen), `c` and others. — local `model/yeast-GEM.yml` (compartments block); [yeast-GEM repository](https://github.com/SysBioChalmers/yeast-GEM)
- r_3529 (NADPH c↔erm), r_3530 (NADP+ c↔erm), r_3583 (NADPH c↔lp) and r_3584 (NADP+ c↔lp) all have bounds −1000/1000, no gene, SBO:0000655 and confidence_score 0. r_3535 and r_3582 (DHAP c↔erm and c↔lp) are annotated MNXR97366. — local `model/yeast-GEM.yml`, `model/reactions.tsv`
- The model has 88 reactions named "... transport, cytoplasm-ER membrane" or "... transport, cytoplasm-lipid particle". They include G3P transport into erm (r_3534) and lp (r_3581), NADH into erm (r_3532), CoA (r_3528), malonyl-CoA and C12-C26 acyl-CoAs (r_3514-r_3524, r_3575-r_3580). The G3P and NADH transports are reversible (lower bound −1000). — local `model/reactions.tsv`, `model/yeast-GEM.yml`
- `git log -S r_3583` shows these IDs were already in the repository's first commit (96055ca, 2016-02-29, "Added original model downloaded from the yeast consensus webpage"), i.e. the Yeast 7.6 consensus model. — local git history of [SysBioChalmers/yeast-GEM](https://github.com/SysBioChalmers/yeast-GEM)
- Aung, Henry & Walker 2013 manually revised the fatty acid, glycerolipid and glycerophospholipid pathways of the Yeast 6.0 consensus model against the literature, to make Yeast 7. Their changes were supplied as a COBRA/MATLAB script. Ind Biotechnol 9:215-228, DOI 10.1089/ind.2013.0013 [abstract/search summary; PMC full text blocked by a browser check, Europe PMC timed out] — [PMC3963290](https://pmc.ncbi.nlm.nih.gov/articles/PMC3963290)

### Inferences
- The transports carry no transporter genes and no evidence score. They look like connectors added because the reconstruction placed lipid enzymes in membrane and LD compartments, not because any transport process was observed. Their status matches the topology evidence under Q3: they are representational.
- The six reactions in family L belong to the same class as the G3P, acyl-CoA and NADH transports. Under the class-wide curation rule, blocking DHAP or NADPH/NADP+ transport while keeping G3P and acyl-CoA transport open would be an arbitrary choice within the class. Blocking the whole class would also remove wild-type lipid synthesis.

### Gaps
- Not confirmed from the full text: that Aung et al. 2013 introduced `erm`/`lp` and these transports, and what justification they gave. Supplementary Data S1 (MATLAB script) was not inspected.
- Sánchez et al. 2019 (SLIMEr) and Lu et al. 2019 (Yeast8) were not checked for changes to these compartments or transports. The local git history shows only that the IDs predate the repository.

## Q5. Does anaerobic lipid synthesis (sterol and unsaturated-fatty-acid uptake, Tween 80) change the backbone route?

### Takeaway
No evidence was found that anaerobiosis changes how glycerolipid backbones are made. The strongest evidence comes from engineered and supplemented strains. gpd1Δ gpd2Δ grows anaerobically, with normal biomass yield and no glycerol, once its NADH problem is solved (acetaldehyde, acetoin, or the mhpF/acetate system). So backbone synthesis without Gpd1/Gpd2 works anaerobically, and the anaerobic lethality is a redox problem, not a lipid-backbone problem.

### Cited Findings
- In anaerobic synthetic medium (20 g/L glucose, ergosterol 0.01 g/L, Tween 80 0.42 g/L), gpd1Δ gpd2Δ (IMZ127, empty vector) could not grow, even with acetate. gpd1Δ gpd2Δ expressing E. coli mhpF (IMZ132) grew anaerobically at 0.14 ± 0.01 h⁻¹ with 2.0 g/L acetic acid, against 0.32 h⁻¹ for the GPD1 GPD2 reference. Biomass yield on glucose was 14.8 ± 1.6 vs 15.0 ± 0.1 g/mol. Glycerol yield was below 0.002 mol/mol and G3P dehydrogenase activity below 0.002 µmol mg⁻¹ min⁻¹. Guadalupe Medina et al. 2010 [full text] — [PMC2798634](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634)
- Under anoxia, external acetaldehyde relieves the growth defect of gpd1Δ gpd2Δ (Ansell et al. 1997 [abstract] — [PMC1169820](https://pmc.ncbi.nlm.nih.gov/articles/PMC1169820)). Acetoin restores its fermentation rate (Björkqvist et al. 1997 [abstract] — [PMC168310](https://pmc.ncbi.nlm.nih.gov/articles/PMC168310)).
- The same 2010 paper notes that the kinetics of glycerolipid synthesis from DHAP esters have not been studied in anaerobic cultures. — [PMC2798634](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634)

### Inferences
- Tween 80 (polyoxyethylene sorbitan mono-oleate) and ergosterol provide the oleoyl chains and sterol that anaerobic yeast cannot make. They do not provide a glycerol backbone. Anaerobic cells therefore still need G3P or acyl-DHAP made inside the cell, which is the same requirement as in aerobic cells.
- An anaerobic gpd1Δ gpd2Δ strain grew with wild-type biomass yield (lipid content was not measured). The DHAP route must therefore deliver enough backbone anaerobically to support at least 0.14 h⁻¹. Any curation that removes this route would wrongly predict that IMZ132, and the acetaldehyde- or acetoin-rescued mutants, cannot grow.

### Gaps
- No data on anaerobic expression or activity of GPT2/SCT1/AYR1, or on lipid composition of gpd1Δ gpd2Δ under anaerobic rescue.
- Whether the slower growth of IMZ132 (0.14 vs 0.32 h⁻¹) partly reflects backbone limitation, rather than acetate-reduction capacity, is untested in the sources found.

## Q6. Could blocking any of these transports (family L) be biologically justified?

### Takeaway
No. The evidence argues against family L. Without Gpd1/Gpd2, the acyl-DHAP route is the documented backbone source. Its enzymes sit on the cytosolic face of lipid droplets (no lumen) and in the ER. No transporter whose absence could be modelled has been identified. The double mutant grows aerobically, and anaerobically when given an electron acceptor. A curation that removes lipid-backbone supply contradicts these phenotypes and fixes the anaerobic prediction for the wrong reason.

### Cited Findings
- The acyl-DHAP route (Gat1/Gat2 acylation of DHAP plus NADPH-dependent acyl-DHAP reduction) is active in vivo in S. cerevisiae — [PMC93534](https://pmc.ncbi.nlm.nih.gov/articles/PMC93534). It is cited as the backbone source when Gpd1/Gpd2 are absent — [PMC2798634](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634).
- gpd1Δ gpd2Δ grows aerobically (μ about half of wild type in the abstract) — [PMC168310](https://pmc.ncbi.nlm.nih.gov/articles/PMC168310). It grows anaerobically when NADH is re-oxidised by acetaldehyde — [PMC1169820](https://pmc.ncbi.nlm.nih.gov/articles/PMC1169820) — or by the mhpF/acetate system — [PMC2798634](https://pmc.ncbi.nlm.nih.gov/articles/PMC2798634).
- LD proteins face the cytosol, and LDs have no aqueous compartment — [PMC4976449](https://pmc.ncbi.nlm.nih.gov/articles/4976449/).
- Gpt2 topology may be luminal (Pagac et al. 2012), but this applies to all GPAT substrates and to wild type — [Folia Fribourg record](https://folia.unifr.ch/unifr/documents/302541).

### Inferences
- **r_3582, r_3583, r_3584 (lp):** blocking is not justified. There is no lumen, Gat1 and Ayr1 are documented on LDs, and these reactions are model connectors to the cytosol.
- **r_3529, r_3530 (NADPH/NADP+ erm):** blocking is not justified. Ayr1 has no annotated TM segment, its cofactor is NADPH, and no ER pyridine-nucleotide barrier relevant to a membrane-surface enzyme was found in yeast. The model also has an NADH erm transport (r_3532) and other cofactor connectors in the same class.
- **r_3535 (DHAP erm):** blocking it alone is not justified. Even under the luminal-Gpt2 model, DHAP and G3P would face the same membrane. The model keeps G3P transport (r_3534) open, which wild type needs. A class-wide block would kill wild type.
- Family L would also make the aerobic double mutant lethal, which is contrary to observation. It would make the anaerobic electron-acceptor-rescued strains (acetaldehyde, acetoin, mhpF + acetate) lethal too, against Ansell 1997, Björkqvist 1997 and Guadalupe Medina 2010. The real anaerobic defect is NADH re-oxidation (Ansell 1997), so a structural curation for the anaerobic phenotype should target redox balance, not lipid-backbone transport.
- A defensible structural clean-up, if any is wanted, would merge the lp and erm pools with the cytosol (or the transports into one class representation). Neither change would alter whether the double mutant can make lipids. This is a modelling suggestion, not literature-derived.

### Gaps
- No study was found showing that any of these six transports, or their absence, has a phenotype in yeast. No gene for any of them was found.
- No direct genetic test (gpd1Δ gpd2Δ ayr1Δ, or gpd1Δ gpd2Δ with GPT2/SCT1 variants that cannot use DHAP) was found to prove the acyl-DHAP route is the sole backbone source in the double mutant.
