# Class curation T (irreversible ALD and AMP-forming acyl-CoA ligases) and the propionate loop of family H: thermodynamic, biochemical and provenance evidence

Scope: S. cerevisiae unless labelled otherwise. eQuilibrator values were retrieved on 2026-12-11 from the eQuilibrator web interface (eQuilibrator 3 component contribution) at its default conditions of pH 7.5, ionic strength 0.25 M and pMg 3.0. ΔrG'° is at 1 M standard and ΔrG'm at 1 mM for all reactants. Model facts were read from the local repository (`model/yeast-GEM.yml`, `model/reactions.tsv`, `history.md` and git history) at branch `hpc/anaerobic-sampling-99`. Model reversibility choices are given as curation precedent, not as biological evidence.

How the loop is wired in yeast-GEM 9.1.2 (local model file, `model/yeast-GEM.yml`):
- r_4570 reverse: 2-oxoglutarate[c] + NADH → 2-hydroxyglutarate[c] + NAD+ (gene rule SER3 or SER33). Bounds are -1000 to 1000.
- r_4571 forward: 2-hydroxyglutarate[c] + CoA + H+ → glyoxylate[c] + propionyl-CoA[c] + H2O. It has no gene and bounds -1000 to 1000.
- r_4608: propionyl-CoA[c] + ATP → propionyl-CoA[m] + ADP + Pi. It has no gene, is irreversible and carries the note "unknown transporter".
- r_4681 reverse: propionyl-CoA[m] → propionyl-CoA[p]. It has no gene.
- r_4679 reverse: propionyl-CoA[p] + AMP + PPi → propionate[p] + ATP + CoA (gene rule FAA1-4).
- r_4686 forward: propionate[p] → propionate[c]. It has no gene.
- r_4678 reverse: propionate[c] + NADH → propanal[c] + NAD+ (gene rule ALD2, ALD3 or ALD4).
- r_4652: propanal + NADH → 1-propanol. This step is irreversible.

The loop therefore oxidises up to 3 NADH per 2-oxoglutarate. A related reaction, r_4582 (malate/β-methylmalate synthase, glyoxylate + propionyl-CoA + H2O → (2R,3S)-3-methylmalate + CoA), was added in the same PR as r_4571. It has no gene and is irreversible.

## Q1. Thermodynamics and in-vivo direction of NAD(P)+-dependent aldehyde dehydrogenases (EC 1.2.1.3/1.2.1.4/1.2.1.5)

### Takeaway
Oxidation of an aldehyde to the free carboxylate with NAD(P)+ is one of the most exergonic redox steps in central metabolism. ΔrG'° is about -55 kJ/mol (K'eq about 5 × 10^9), and it is even more favourable at physiological NAD+/NADH ratios. I found no report of any yeast Ald enzyme reducing a free carboxylic acid to an aldehyde. Biochemically, acid reduction requires prior activation (to an acyl-CoA or acyl-phosphate), which a non-acylating Ald cannot do. Forward-only is well supported for all 19 reactions.

### Cited Findings
- eQuilibrator gives these values for acetaldehyde + NAD+ + H2O → acetate + NADH, the reaction listed for EC 1.2.1.3 and 1.2.1.5 — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=acetaldehyde+%2B+NAD%2B+%2B+H2O+%3D+acetate+%2B+NADH):
  - ΔrG'° = -55.6 ± 2.5 kJ/mol
  - ΔrG'm = -55.6 ± 2.5 kJ/mol
  - K'eq = 5.7 × 10^9 (pH 7.5, I = 0.25 M, pMg 3)
- eQuilibrator gives these values for propanal + NAD+ + H2O → propanoate + NADH, the r_4678 reaction — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=propanal+%2B+NAD%2B+%2B+H2O+%3D+propanoate+%2B+NADH):
  - ΔrG'° = ΔrG'm = -55.0 ± 5.1 kJ/mol
  - K'eq = 4.4 × 10^9
- The S. cerevisiae cytosolic free NAD+/NADH ratio was estimated at 101 ± 14 to 320 ± 45 in aerobic glucose-limited chemostats, using a mannitol-1-phosphate dehydrogenase sensor reaction. This is more than 10-fold higher than the whole-cell total ratio of 7.5 ± 2.5. Source: Canelas, van Gulik & Heijnen 2008, Biotechnol Bioeng 100:734-743 — [TU Delft repository record](https://repository.tudelft.nl/record/uuid:bc5c29df-02e2-4360-b751-5d0c68f425f0) (figures taken from the search-result abstract; full text not opened).
- Mechanism: ALDHs form a covalent thiohemiacetal with the catalytic cysteine, transfer the hydride to NAD+ to give a thioester, and then hydrolyse that thioester with water to release the acid. The hydrolysis step is what makes non-acylating ALDHs irreversible — [PMC2529467](https://pmc.ncbi.nlm.nih.gov/articles/PMC2529467) (search snippet only; PMC page blocked by reCAPTCHA, not opened).
- A 2025 review in Appl Microbiol Biotechnol states that reductive (reverse) reactions by aldehyde dehydrogenases occur only when the oxidised product is an activated acid (an acyl-phosphate or acyl-thioester) — [Springer s00253-025-13467-5](https://link.springer.com/10.1007/s00253-025-13467-5) (search snippet only; the page redirected to a cookie wall and was not opened; authors and title not verified).
- yeast-GEM already treats the classical Ald reactions as forward-only (precedent inside this model; local `model/yeast-GEM.yml`):
  - r_0172 (3-aminopropanal, ALD2/ALD3) and r_0173–r_0178 (acetaldehyde and indole-3-acetaldehyde, NAD/NADP, ALD4/ALD5/ALD6)
  - r_0185 (phenylacetaldehyde) and r_0201 (aminobutyraldehyde)
  - r_2116 (acetaldehyde dehydrogenase, HFD1/ALD3/ALD5/ALD4)
  - All of these have lower_bound 0.
- The reversible EC 1.2.1.x reactions are r_4678, r_4718 (isobutyraldehyde), r_4719 (2-methylbutanal) and the YMR110C/HFD1 block r_4291, r_4292, r_4295, r_4297–r_4307. They were added later: r_4678 in PR #190, and r_4718/r_4719 probably in PR #337 (inferred, not checked). Two reactions in the HFD1 block, r_4293 and r_4294, are irreversible. So the model treats the same chemistry inconsistently (local `model/yeast-GEM.yml`).

### Inferences
- For the reverse direction (acid + NADH → aldehyde + NAD+) to become exergonic, [acid]/[aldehyde] × [NADH]/[NAD+] must exceed K'eq, which is about 4–6 × 10^9.
  - With cytosolic NAD+/NADH = 100 (Canelas 2008), [propionate]/[propanal] would need to exceed about 4 × 10^11.
  - For example, 1 mM propionate would require propanal below about 2 fM.
  - Even if NADH/NAD+ rose to 1 in a redox-stressed gpd1Δ gpd2Δ cell, the ratio would still need to exceed 4 × 10^9.
  - This is thermodynamically impossible under any physiological concentrations. Forbidding the reverse of every NAD(P)+-dependent non-acylating Ald (EC 1.2.1.3/4/5 and similar) is therefore a thermodynamic constraint, not a flux cap.
- The 0.25 M / pH 7.5 conditions differ from the yeast cytosol (pH about 6.5–7.0). A lower pH makes ΔrG' slightly less negative because H+ is a product. A shift of about 6 kJ/mol per pH unit is my estimate from the stoichiometry, not an eQuilibrator output. It does not change the conclusion.
- Acylating aldehyde dehydrogenases (EC 1.2.1.10, CoA-dependent) and phosphorylating GAPDH (EC 1.2.1.12) are reversible because their product is a thioester or acyl-phosphate. Curation T should apply only to the non-acylating "aldehyde + NAD(P)+ + H2O → acid" pattern. The caller's definition already does this.

### Gaps
- I could not open a primary or textbook source giving E0' (acetate/acetaldehyde) ≈ -580 mV. This is the Thauer, Jungermann & Decker 1977 value, Bacteriol Rev 41:100–180, PMID 860983 (not opened; Europe PMC timed out). The eQuilibrator value stands on its own.
- I found no study that tested yeast Ald2/Ald3/Ald4/Ald5/Ald6 for carboxylate reduction and reported a negative result. The absence of evidence rests on mechanism, thermodynamics and the lack of any report, not on a dedicated experiment.
- The primary references for yeast ALD nomenclature and for propanal as a substrate were not opened. These are Navarro-Aviño et al. 1999, Yeast (ALD nomenclature), and Wang et al. 1998, J Bacteriol (cytosolic and mitochondrial ALDs). Europe PMC returned 502/503 errors during this session.

## Q2. Thermodynamics of AMP-forming acyl-CoA synthetases (EC 6.2.1.1/6.2.1.3), the role of Ipp1, and evidence on reversal

### Takeaway
Without pyrophosphate hydrolysis, the ligase reaction itself is close to equilibrium. eQuilibrator gives ΔrG'° = -8.2 kJ/mol for acetate and -1.1 ± 5.7 kJ/mol for propionate. It becomes strongly forward-driven only because the essential cytosolic pyrophosphatase Ipp1 removes PPi (ΔrG'm of PPi hydrolysis = -33.6 kJ/mol at 1 mM). Forward-only is the standard biochemical and modelling convention, and yeast-GEM already applies it to ACS. However, the "irreversible" argument rests on low cellular PPi, not on the ligase step alone. I found no in-vivo evidence that Acs1, Acs2 or Faa1–4 run in reverse to make ATP.

### Cited Findings
- eQuilibrator gives these values for acetate + ATP + CoA → acetyl-CoA + AMP + PPi (EC 6.2.1.1) — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=acetate+%2B+ATP+%2B+CoA+%3D+acetyl-CoA+%2B+AMP+%2B+diphosphate):
  - ΔrG'° = ΔrG'm = -8.2 ± 0.8 kJ/mol
  - K'eq ≈ 30
- eQuilibrator gives these values for propanoate + ATP + CoA → propanoyl-CoA + AMP + PPi, the r_4679 reaction — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=propanoate+%2B+ATP+%2B+CoA+%3D+propanoyl-CoA+%2B+AMP+%2B+diphosphate):
  - ΔrG'° = ΔrG'm = -1.1 ± 5.7 kJ/mol
  - K'eq ≈ 2
- eQuilibrator gives these values for PPi + H2O → 2 Pi (EC 3.6.1.1) — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=diphosphate+%2B+H2O+%3D+2+phosphate):
  - ΔrG'° = -16.5 ± 0.4 kJ/mol
  - ΔrG'm (1 mM) = -33.6 ± 0.4 kJ/mol
- IPP1 encodes the cytosolic soluble pyrophosphatase of S. cerevisiae. Loss of pyrophosphatase function is considered inviable:
  - In a conditional ipp1 mutant, respiring cells arrest in S phase when Ipp1 is depleted. They resume growth if the accumulated pyrophosphate is removed.
  - Fermenting cells arrest in G1/G0 and die by autophagy, linked to NAD+ depletion.
  - Source: Serrano-Bueno et al. 2013, J Biol Chem 288:13082, PMID 23479727, DOI [10.1074/jbc.M112.439349](https://doi.org/10.1074/jbc.M112.439349), PMCID PMC3642350 (abstract read via Europe PMC).
- S. cerevisiae has two acetyl-CoA synthetases with different properties — van den Berg et al. 1996, J Biol Chem 271:28953, PMID 8910545, DOI [10.1074/jbc.271.46.28953](https://doi.org/10.1074/jbc.271.46.28953) (abstract read via Europe PMC):
  - The Km of Acs1 for acetate is about 30-fold lower than that of Acs2.
  - Acs1, but not Acs2, uses propionate as a substrate.
  - In anaerobic glucose-limited cultures only ACS2 is expressed.
- Anaerobically grown cells contain only the "non-aerobic" ACS isoform, which was later identified as Acs2 — Klein & Jahnke 1979, J Bacteriol 137:179, PMID 33146, DOI [10.1128/jb.137.1.179-184.1979](https://doi.org/10.1128/jb.137.1.179-184.1979) (abstract read).
- Faa1, Faa2 and Faa3 were purified and assayed with C3:0–C24:0 fatty acids — Knoll, Johnson & Gordon 1994, J Biol Chem 269:16348, PMID 8206942, DOI [10.1016/S0021-9258(17)34014-0](https://doi.org/10.1016/S0021-9258(17)34014-0) (abstract read):
  - Faa1 prefers C12:0–C16:0.
  - Faa2 prefers C9:0–C13:0 and tolerates C7:0–C17:0.
  - Faa3 prefers C16/C18 with a cis-9 double bond.
  - The abstract reports no activity on C3 (propionate) as a preferred substrate.
- In yeast, the acid/acyl-CoA interconversion in the "downhill" direction is not catalysed by reverse ACS. The mitochondrial Ach1 is mainly a succinyl-CoA:acetate CoA-transferase that detoxifies acetate, with only minor acetyl-CoA hydrolase activity. Source: Fleck & Brock 2009, Fungal Genet Biol 46:473–485, DOI [10.1016/j.fgb.2009.03.004](https://doi.org/10.1016/j.fgb.2009.03.004), [SGD reference 19298859](https://www.yeastgenome.org/reference/19298859) (from search summary; full text not opened).
- In yeast-GEM 9.1.2, the AMP-forming ligases are curated inconsistently (local `model/yeast-GEM.yml`):
  - Forward-only already: the acetyl-CoA synthetases r_0112, r_0113 and r_0114 (ACS1/ACS2), and r_4584 (long-chain-fatty-acid-CoA ligase, FAA1–4).
  - Reversible (-1000 lower bound): every Faa long-chain ligase r_0399–r_0412 and r_2194–r_2212, and r_4679.

### Inferences
- Coupled to PPi hydrolysis, the overall acid + ATP + CoA → acyl-CoA + AMP + 2 Pi is strongly exergonic. These are my sums of the eQuilibrator values:
  - Acetate: ΔrG'° ≈ -24.7 kJ/mol and ΔrG'm ≈ -41.8 kJ/mol.
  - Propionate: ΔrG'° ≈ -17.6 kJ/mol and ΔrG'm ≈ -34.7 kJ/mol.
- In a stoichiometric model with no concentrations, a reversible AMP-forming ligase works as an ATP-regenerating "PPi + AMP → ATP" device whenever PPi is produced elsewhere. It does this through acyl-CoA cleavage, which does not happen in vivo because Ipp1 keeps PPi low. The forward-only constraint therefore encodes the physiological PPi sink. This sink is also the textbook justification (see Gaps).
- The r_4679 gene rule (FAA1–4) is not supported for a C3 substrate: Knoll 1994 found no preference for C3 in Faa1–3. Propionyl-CoA synthetase activity in yeast is attributed to Acs1, which is glucose-repressed and not expressed anaerobically (van den Berg 1996). Under the anaerobic conditions modelled here, therefore, no yeast enzyme with demonstrated propionate-CoA ligase activity is expected to be present in either direction.

### Gaps
- No textbook ΔG'° for fatty acyl-CoA synthetase was opened. Lehninger's value is about -32 to -34 kJ/mol overall with PPi hydrolysis, from memory and not verified. The eQuilibrator numbers above replace it.
- I found no measurement of cytosolic PPi concentration in S. cerevisiae during this session.
- Classic in-vitro reversibility of acetyl-CoA synthetase (ATP–PPi exchange and pyrophosphorolysis; Berg 1956, J Biol Chem) was not opened because Europe PMC returned a 503 error. It is likely that the reverse reaction can be shown in vitro when PPi is high. This would not contradict in-vivo irreversibility, but the report writer should not claim "chemically irreversible".
- Faa4 substrate specificity was not checked.

## Q3. Reversibility precedent in other genome-scale models

### Takeaway
Every reference model checked in BiGG makes the NAD(P)+-aldehyde dehydrogenases and the acyl/propionyl-CoA ligases forward-only: S. cerevisiae iMM904 and iND750, E. coli iML1515 and human Recon3D. This includes propanal → propionate (ALDD3y) and propionate → propionyl-CoA (ACCOAL) in iML1515. These are modelling conventions, not biological evidence.

### Cited Findings
These results come from the BiGG API (`https://bigg.ucsd.edu/api/v2/models/{model}/reactions/{id}`), queried 2026-12-11. All lower bounds are 0.
- iMM904 (S. cerevisiae) — [ACS](https://bigg.ucsd.edu/api/v2/models/iMM904/reactions/ACS):
  - ACS (ac + atp + coa → accoa + amp + ppi, YLR153C) and ACSm: lower bound 0.
  - ALDD2y (acetaldehyde + NADP → acetate + NADPH, YPL061W), ALDD2xm, ALDD2ym and ALDD20xm (indole-3-acetaldehyde, YOR374W): lower bound 0.
- iND750 (S. cerevisiae): ACS, ACSm, ALDD2xm, ALDD2y, ALDD2ym and ALDD20xm all have lower bound 0 — [ACS](https://bigg.ucsd.edu/api/v2/models/iND750/reactions/ACS).
- iML1515 (E. coli):
  - ACS: lower bound 0.
  - ALDD2y and ALDD3y "Aldehyde dehydrogenase (propanal, NADP)", h2o + nadp + ppal → nadph + ppa: lower bound 0 — [ALDD3y](https://bigg.ucsd.edu/api/v2/models/iML1515/reactions/ALDD3y).
  - ACCOAL atp + coa + ppa → adp + pi + ppcoa, genes b4069 (acs) and b0335 (prpE): lower bound 0. BiGG writes this as ADP-forming — [ACCOAL](https://bigg.ucsd.edu/api/v2/models/iML1515/reactions/ACCOAL).
  - PPCSCT propanoyl-CoA:succinate CoA-transferase: lower bound 0.
- Recon3D (human): ACS, ACSm, ACCOAL, ALDD2x, ALDD2xm, ALDD2y, ALDD20x and ALDD20xm all have lower bound 0 — [ALDD20x](https://bigg.ucsd.edu/api/v2/models/Recon3D/reactions/ALDD20x).
- yeast-GEM's own ancestry (Yeast7/Yeast8 lineage) already has the core ACS and Ald reactions forward-only (see Q1 and Q2). Only reactions added later (PR #190 and others) and the Faa ligase family are reversible (local model file).

### Inferences
- Making all 19 Ald and 32 AMP-forming ligase reactions forward-only brings yeast-GEM in line with its own core reactions and with iMM904, iND750, iML1515 and Recon3D. It is a class-wide, structural curation consistent with the project's rules.

### Gaps
- I did not inspect the published Yeast8 (Lu et al. 2019) SBML separately. It is an earlier release of the same repository, so the local history serves as a proxy.
- The iML1515/Recon3D ACCOAL is ADP-forming as written in BiGG, so it is precedent for the propionate-CoA ligase direction but not for the AMP-forming stoichiometry.

## Q4. SER3/SER33 2-oxoglutarate reductase (r_4570), and the D-2HG dehydrogenases Dld2 and Dld3

### Takeaway
The only documented yeast activity of Ser3/Ser33 on this substrate pair runs in the reverse of r_4570 as written: 2-oxoglutarate + NADH → D-2-hydroxyglutarate. Ser3/Ser33 are the major cellular source of D-2HG, and that direction is thermodynamically downhill (ΔrG'° -18.2 kJ/mol). D-2HG is re-oxidised not by NAD+ but by FAD-dependent Dld3 (cytosolic, a transhydrogenase to pyruvate that gives D-lactate) and Dld2 (mitochondrial). Forbidding the reverse of r_4570 is therefore contradicted by the literature. If anything, the evidence supports forbidding the forward, NAD+-dependent oxidation.

### Cited Findings
- Becker-Kettern et al. 2016, J Biol Chem 291:6036–6058, PMID 26774271, DOI [10.1074/jbc.M115.704494](https://doi.org/10.1074/jbc.M115.704494), PMCID PMC4813551 (abstract read via Europe PMC; full text not opened because PMC served reCAPTCHA, JBC returned 403 and the Europe PMC full-text endpoint returned 500):
  - S. cerevisiae actively forms the D enantiomer of 2HG.
  - A dld3Δ strain accumulates millimolar D-2HG, while dld2Δ shows only moderate increases.
  - Recombinant Dld2 (mitochondrial) and Dld3 (cytosolic) "efficiently oxidized D-2HG to α-ketoglutarate".
  - Dld3 has an FAD-dependent transhydrogenase activity that uses pyruvate as hydrogen acceptor, producing D-lactate.
  - Ser3 and Ser33 "reduce α-ketoglutarate to D-2HG using NADH and represent major intracellular sources of D-2HG".
  - The authors propose that D-2HG is formed and degraded mainly in the cytosol. This couples to the shuttling of reducing equivalents from cytosolic NADH to the mitochondrial respiratory chain via D-lactate dehydrogenase Dld1.
- A later study confirmed Dld3 and Dld2 as the cytosolic and mitochondrial D-2HG-degrading enzymes in yeast — [PMC10681907](https://pmc.ncbi.nlm.nih.gov/articles/PMC10681907) (search snippet only; not opened; authors and title not verified).
- eQuilibrator gives these values for 2-oxoglutarate + NADH → 2-hydroxyglutarate + NAD+ (it lists phosphoglycerate dehydrogenase, EC 1.1.1.95) — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=2-oxoglutarate+%2B+NADH+%3D+2-hydroxyglutarate+%2B+NAD%2B):
  - ΔrG'° = ΔrG'm = -18.2 ± 3.7 kJ/mol
  - K'eq = 1.6 × 10^3
- How r_4570 entered the model (local git history, commit b89f5ea by F. Li, 2018-09-04, merged in PR #156 / c33298b, release yeast 8.3.1, "Added 21 reactions & 14 metabolites based on metabolomics data"):
  - It was added as MNXR111769, "phosphoglycerate dehydrogenase", EC 1.1.1.95, KEGG R08198, rhea:13449.
  - It was flagged reversible (rev = 1) and written in the 2HG → 2-oxoglutarate direction. The source file is `ComplementaryData/modelCuration/Metabolomics_newRxnProp.tsv` at that commit.
  - The model note is "metabolites observed in metabolomics data (PR #156)".
- yeast-GEM 9.1.2 also contains r_4755, "(R)-2-hydroxyglutarate:pyruvate oxidoreductase": pyruvate[m] + 2HG[m] → D-lactate[m] + 2-oxoglutarate[m]. It is irreversible with gene rule DLD2 or DLD3 and is located in the mitochondrion only (local model file). Becker-Kettern place the Dld3 transhydrogenase in the cytosol.

### Inferences
- At cytosolic NAD+/NADH ≈ 100, ΔrG' of the reductive direction (2OG + NADH → 2HG) is about -18.2 + RT ln(100) ≈ -6.8 kJ/mol at equal 2HG and 2OG. This is my calculation. The reaction is therefore near-equilibrium-ish, but the reductive direction is favoured and is what is observed.
- Forbidding r_4570 reverse has no biological or thermodynamic support. A defensible structural alternative is to forbid r_4570 forward instead (NAD+-dependent D-2HG oxidation is not reported for Ser3/Ser33; yeast oxidises D-2HG via FAD-dependent Dld2/Dld3). The loop can then be broken at r_4571, which has no gene and is thermodynamically uphill (Q5).
- Removing r_4570 reverse would also remove a real, if small, NADH sink. The real sink is NADH → D-2HG → (Dld3) → D-lactate, and anaerobically Dld1 cannot re-oxidise D-lactate through the respiratory chain. Its capacity is evidently insufficient in vivo, since gpd1Δ gpd2Δ does not grow anaerobically.
- If the model is later corrected to put the Dld3 transhydrogenase in the cytosol, a cytosolic NADH → D-lactate route plus D-lactate export could become a new escape. The caller should check this.

### Gaps
- I could not open the full text to obtain Ser3/Ser33 kinetic constants for 2-oxoglutarate, whether NADPH also works, or whether the reverse (D-2HG + NAD+) was tested.
- Not opened: analogous side activities in other organisms — E. coli SerA α-ketoglutarate reductase (Zhao & Winkler 1996, J Bacteriol) and human PHGDH forming D-2HG (Fan et al. 2015, ACS Chem Biol). They are cited from memory and should be verified before use.

## Q5. seed:rxn00681 (r_4571): enzyme, organisms, thermodynamics and provenance in yeast-GEM

### Takeaway
rxn00681 corresponds to EC 2.3.3.11, 2-hydroxyglutarate synthase. This is a Claisen-type condensation, propanoyl-CoA + glyoxylate + H2O → 2-hydroxyglutarate + CoA, described only in Escherichia coli (Reeves & Ajl 1962; Wegener et al. 1968; Kay 1972). It has no known yeast gene. The direction used by the loop (cleavage of 2HG to glyoxylate + propionyl-CoA) is uphill by +42.4 ± 6.9 kJ/mol (K'eq 3.7 × 10^-8). The reaction entered yeast-GEM in release 8.3.1 (PR #156, 2018) as a reversible, gene-less gap-fill reaction to connect 2-hydroxyglutarate observed in metabolomics data. Removing it, or at least forbidding the forward direction, is well supported.

### Cited Findings
- EC 2.3.3.11 has the accepted name "2-hydroxyglutarate synthase" and the reaction propanoyl-CoA + H2O + glyoxylate = 2-hydroxyglutarate + CoA. It was created as EC 4.1.3.9 in 1965 and transferred to 2.3.3.11 in 2002. Reference: Reeves & Ajl 1962, J Bacteriol 84:186–187, PMID 14491016 — [ExplorEnz EC 2.3.3.11](https://www.enzyme-database.org/query.php?ec=2.3.3.11).
- BRENDA lists only Escherichia coli for EC 2.3.3.11, including strain E-26 and mutant E-26V. It lists no fungus and no S. cerevisiae. It describes the enzyme as part of propionate metabolism, an "auxiliary mechanism for the formation of C4 acids" during growth on propionate — [BRENDA EC 2.3.3.11](https://www.brenda-enzymes.org/enzyme.php?ecno=2.3.3.11). References listed there:
  - Wegener, Reeves & Ajl 1968, Arch Biochem Biophys 123:62, PMID 4865808.
  - Kay 1972, Biochim Biophys Acta 264:508, PMID 4554901.
- Reeves & Ajl 1962, "Alpha-hydroxyglutaric acid synthetase", J Bacteriol: DOI [10.1128/jb.84.1.186-187.1962](https://doi.org/10.1128/jb.84.1.186-187.1962), PMCID PMC277798 (no abstract available; not opened).
- MetaNetX MNXR134240 (the identifier stored for r_4571 in `model/reactions.tsv`) is cross-referenced only to seed:rxn00681. It has no EC, KEGG, MetaCyc, Rhea or BiGG reference and is written with a reversible arrow — [MetaNetX MNXR134240](https://www.metanetx.org/equa_info/MNXR134240).
- eQuilibrator gives these values for 2-hydroxyglutarate + CoA → glyoxylate + propanoyl-CoA + H2O (it identifies EC 2.3.3.11) — [eQuilibrator query](https://equilibrator.weizmann.ac.il/search?query=2-hydroxyglutarate+%2B+CoA+%3D+glyoxylate+%2B+propanoyl-CoA+%2B+H2O):
  - ΔrG'° = ΔrG'm = +42.4 ± 6.9 kJ/mol
  - K'eq = 3.7 × 10^-8
- Provenance (local git history):
  - Commit b89f5ea (F. Li, 2018-09-04, "feat-data: add metabolomics related rxns and code"), merged as PR #156 (c33298b, 2018-09-11) and released in yeast 8.3.1.
  - It added MNXR134240 "seed:rxn00681", source "seed:rxn00681", with rev = 1, no EC and no gene. The file is `ComplementaryData/modelCuration/Metabolomics_newRxnProp.tsv` and the script is `addMetabolomicsRxnToGEM.m`.
  - In the same batch, MNXR121603 "malate/β-methylmalate synthase" (metacyc RXN-18333, now r_4582, gene-less and irreversible) consumes glyoxylate + propionyl-CoA.
  - The current r_4571 notes say "metabolites observed in metabolomics data (PR #156) | model.S(...) curated (PR #222)". PR #222 (yeast 8.4.0) only mass- and charge-balanced it.

### Inferences
- With 2HG and CoA at about 1 mM, running r_4571 forward would need glyoxylate × propionyl-CoA below about 3.7 × 10^-14 M², for example both below about 0.2 µM (my calculation from K'eq). Thermodynamics alone therefore does not make the cleavage impossible, but it requires sub-micromolar products. Within the eQuilibrator uncertainty (±6.9 kJ/mol), the direction remains strongly unfavourable.
- The decisive arguments together:
  - There is no gene and no yeast enzyme activity reported.
  - The only characterised enzyme (E. coli) is a synthase in the condensation direction.
  - The reaction was added as a reversible gap-fill purely to give a metabolomics-observed metabolite a fate.
  - Yeast does give D-2HG a fate, through Dld2 and Dld3 (Q4).
- Removal, or forbidding the forward direction, is consistent with all of this.
- Removing r_4571 leaves 2HG with r_4570 and r_4755. That is consistent with the Becker-Kettern biology.

### Gaps
- I did not open the ModelSEED rxn00681 page or MetaCyc for a pathway assignment. MetaNetX lists no EC; eQuilibrator links EC 2.3.3.11 through its own matching.
- I could not open the GitHub PR #156 discussion to see whether rxn00681 was chosen manually or by an automated gap-filling tool (the GitHub MCP connection failed and `gh` was not used for PR pages).

## Q6. Propionate and propionyl-CoA metabolism in S. cerevisiae, and the gene-less transport reactions r_4608, r_4681 and r_4686

### Takeaway
S. cerevisiae does not grow on propionate as its sole carbon source. When propionate is co-fed with glucose aerobically, it is activated to propionyl-CoA (attributed to Acs1, which is not expressed anaerobically) and catabolised through the mitochondrial 2-methylcitrate cycle: Cit3 (methylcitrate synthase), Pdh1 (putative methylcitrate dehydratase) and Icl2 (2-methylisocitrate lyase). Propionyl-CoA also arises from threonine catabolism. I found no evidence that yeast forms propionyl-CoA from 2-hydroxyglutarate, reduces propionate to propanal, or makes propionate by cleaving propionyl-CoA through a ligase. The three gene-less transport steps that close the model loop were added as gap-fills or for the ester pathway and have no transporter evidence.

### Cited Findings
- Pronk et al. 1994, Microbiology 140:717–722, PMID 7912143, DOI [10.1099/00221287-140-4-717](https://doi.org/10.1099/00221287-140-4-717) (abstract read):
  - Aerobic glucose-limited chemostats co-metabolised propionate, which raised biomass and protein yields.
  - Growth on propionate as sole carbon and energy source was "not successful".
  - Propionyl-CoA synthetase activity in cell-free extracts was enough to account for consumption.
  - Propionyl-CoA carboxylase (the methylmalonyl-CoA pathway) was negligible.
  - 2-Methylcitrate synthase activity increased with the propionate:glucose ratio, indicating that the 2-methylcitrate pathway is the major route.
- Luttik et al. 2000, J Bacteriol 182:7007–7013, PMID 11092862, DOI [10.1128/JB.182.24.7007-7013.2000](https://doi.org/10.1128/JB.182.24.7007-7013.2000), PMCID PMC94827 (abstract read):
  - ICL2 (YPR006C) encodes a mitochondrial-matrix 2-methylisocitrate lyase. Icl1 has low activity with 2-methylisocitrate.
  - ICL2 is glucose-repressed.
  - Threonine as nitrogen source induces ICL2 mRNA and activity about threefold, consistent with the 2-methylcitrate cycle acting in threonine catabolism.
- CIT3 (YPR001W) encodes a mitochondrial dual citrate and methylcitrate synthase. Recombinant Cit3 is about equally active with acetyl-CoA and propionyl-CoA, whereas Cit1 uses only acetyl-CoA. Source: Graybill et al. 2007, Arch Biochem Biophys, [SGD reference 17570335](https://www.yeastgenome.org/reference/17570335) and [SGD CIT3 locus](https://www.yeastgenome.org/locus/CIT3) (search snippets only; not opened). In yeast-GEM, r_0028 2-methylcitrate synthase (YPR001W) is mitochondrial and irreversible (local model file).
- KEGG annotates PDH1 as a putative 2-methylcitrate dehydratase (EC 4.2.1.79) in propanoate metabolism — [KEGG sce00640](https://www.kegg.jp/entry/sce00640) (search snippet; not opened).
- Only Acs1 uses propionate, and ACS1 is not expressed in anaerobic glucose-limited cultures (van den Berg 1996, PMID 8910545; see Q2). No Faa enzyme showed a preference for C3 (Knoll 1994, PMID 8206942).
- Provenance of the loop-closing reactions (local `history.md`, git history and `model/yeast-GEM.yml`):
  - r_4608 (propionyl-CoA[c] + ATP → propionyl-CoA[m] + ADP + Pi) was added in PR #185 (merge 3f9dcf0, 2019-05-23, yeast 8.3.4), "gap-filling for connecting 29 dead-end mets, by adding 28 transport rxns". Its note reads "added after Gapfilling (PR #185); unknown transporter".
  - r_4678, r_4679, r_4681 and r_4686 were added in PR #190 (W. Scott; commit 61778a2, 2020-08-28; merged b41004c, 2020-09-02; yeast 8.4.2, "fatty acid ester producing reactions ... for improved simulation of alcoholic fermentation conditions").
  - In the source file `ComplementaryData/modelCuration/FAEnewRxnProp.tsv`, all four are flagged reversible (REV = 1). r_4679 carries the gene rule (YOR317W or YER015W or YIL009W or YMR246W), EC 6.2.1.3 and KEGG pathways including sce04146 Peroxisome. r_4681 and r_4686 have no gene.
  - These reactions serve ethyl propionate formation (r_4680, alcohol acyltransferase EHT1/EEB1, mitochondrial). That route needs propionyl-CoA in the mitochondrion, made from propionate, so it was written in the propionate → propionyl-CoA direction.
- Propanal is formed in the model from 2-oxobutanoate by Ehrlich decarboxylation: r_4651 (PDC1/PDC5/PDC6, irreversible). It is then reduced to 1-propanol by r_4652 and r_4654 (irreversible). These reactions reflect the known threonine → 2-oxobutanoate → propanal → 1-propanol fusel route (local model file; see Gaps for literature).
- In Aspergillus nidulans (not yeast), propionyl-CoA accumulation is toxic because it competitively inhibits CoA-dependent enzymes such as pyruvate dehydrogenase, ATP-citrate lyase and succinyl-CoA synthetase — search summary pointing to a fungal propionate-toxicity study (not opened; citation not verified; label as other organism).

### Inferences
- The biologically supported direction of every reaction in the model loop is opposite to the direction the loop uses:
  - r_4570: Ser3/Ser33 reduce 2OG to D-2HG. The loop uses this direction, so this step is real.
  - r_4571 is biologically a condensation, not a cleavage.
  - r_4679 is biologically propionate activation, not propionyl-CoA → propionate + ATP.
  - r_4678 is biologically propanal oxidation, not propionate reduction.
- The loop is therefore an artefact of reversible bounds on gene-less or poorly assigned reactions added by gap-filling (PR #156, PR #185) and by the ester-pathway expansion (PR #190).
- On structural grounds:
  - Removing r_4571 (no gene, uphill, E. coli-only enzyme) breaks the 2HG → propionyl-CoA link.
  - Making r_4678 and r_4679 forward-only (class T) prevents propionate from being used as an electron acceptor.
  - Neither change touches a demonstrated yeast function. The ester pathway (propionate → propionyl-CoA → ethyl propionate) still works in its intended direction.
- For the transports:
  - r_4608 is irreversible and ATP-driven (c → m). Blocking it removes a gene-less, energy-coupled CoA-ester transport with no known transporter.
  - r_4681 reverse (m → p) and r_4686 forward (p → c) are only needed for the loop. The ester route uses r_4686 reverse (c → p) and r_4681 forward (p → m).
  - The proposed directional restrictions therefore keep the PR #190 design intact. I inferred this from the stoichiometry and did not simulate it.

### Gaps
- I did not obtain primary literature (only search snippets) for:
  - Pdh1 as 2-methylcitrate dehydratase in yeast;
  - propionyl-CoA or methylcitrate toxicity in S. cerevisiae (a search summary claimed CIT2 deletion allows growth on propionate; source not identified, unverified);
  - mitochondrial or peroxisomal CoA-ester transport (no acyl-CoA transporter for C3 is known to me; the carnitine shuttle and Pxa1/Pxa2 were not checked).
- I found no S. cerevisiae measurement of propionate formation from propanal, either in vivo or by purified Ald2/Ald3/Ald4 with propanal. The r_4678 assignment comes from the PR #190 curation file, and its literature basis was not checked.
- The threonine → 1-propanol fusel pathway is assumed from model content. I did not open a primary yeast paper on it in this session.
