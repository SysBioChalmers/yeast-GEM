# Handover: making anaerobic gpd1 gpd2 lethal in yeast-GEM 9.1.2

Status on 2026-12-12. Branch `handover/gpd-dko-curation-2026-12-11`, based on `0ddd0a2`, the head of PR #438 (`fix/biomass-no-nadph`). That commit is the model analysed here.

## Where it stands

No structural curation makes the anaerobic gpd1 gpd2 double knockout lethal without contradicting known biology. An exhaustive screen of single changes and pairs found 106 minimal change sets on 9.1.2 and 50 on 9.1.2 plus the thermodynamic class curation T. A literature check found at least one contradicted change in every set.

The double knockout escapes through real biology at the wrong scale. Hom6 reduces aspartate semialdehyde with NADH. Threonine then leaves as n-propanol or as glycine plus acetaldehyde. Every step of this route is a real enzyme with the right cofactor and direction. But the model runs Hom6 at 16 times the wild-type flux and secretes 60–300 times the n-propanol that yeast makes. The real mutant dies with all of these genes present. That makes it a capacity problem, which blocks, reversibility, cofactors and GPRs cannot express.

Curation T and a handful of other changes are supported on their own. All of them together (set S, section 7) do not make the knockout lethal either: it keeps 87.5% of wild-type growth, and its escape through Hom6 and n-propanol grows rather than shrinks. The supported corrections that the screen did not test (section 8) leave the knockout unchanged.

The capacity limit is located and sized (section 9). Aspartate kinase (Hom3, r_0215) is the only entry into the pathway. Its turnover number (38 to 55 s⁻¹ per subunit in three papers) and its anaerobic absolute abundance (505 µg/g protein, Sjöberg 2024) give a ceiling of 0.54 to 0.77 mmol/gDW/h at full activity and 0.2 to 0.6 with threonine inhibition at the wild-type pool, against 3.0 in the model. With r_0215 bounded at 0.2 to 0.6, T leaves the anaerobic knockout at 6 to 18% of wild type; the 10% lethal threshold lies at a bound of about 0.33. The abundance in aerobic chemostats (Lahtvee 2017) is about twice as high and leaves 11 to 41%. A flux bound is not a structural curation, so adopting it is open decision 2.

The real double mutant is arrested, not immediately dead. Acetaldehyde and acetoin restore its anaerobic growth and fermentation, and NAD(P)H is raised in the arrested cells, which is why NADH accumulation is the accepted cause of the halt. The model's escape through Hom3 is a capacity-limited NADH sink. Its capacity (0.2 to 0.6 mmol/gDW/h) is lower than the sink needed for full growth, which is consistent with NADH accumulating in the real mutant. It does not reproduce the complete halt, which needs regulation that a flux model cannot represent (section 9, "The arrest in the literature").

## The question and the rules

- **Model:** yeast-GEM 9.1.2. That is develop (with #423, #435 and #437) plus #438, which removes NADPH from the biomass reaction r_4041. Anaerobic conditions come from `applyEnvironment(model,'anaerobic')`.
- **Problem:**
  - In the model, the anaerobic gpd1 gpd2 double knockout (YDL022W, YOL059W) grows at 89% of wild type (0.294 vs 0.330 h⁻¹ at glucose uptake 20 mmol/gDW/h).
  - In reality it does not grow anaerobically (Ansell et al. 1997; Björkqvist et al. 1997), while the single knockouts do.
- **Rules agreed during the work:**
  - Lethal means growth below 10% of the (changed) wild type.
  - Curations must be structural: block a reaction, change its reversibility, its cofactor or its GPR. Bounding a reaction to a flux value is not allowed.
  - A curation applied to one reaction is applied to its whole reaction class. This avoids picking single reactions just to fix one knockout.
  - First document every mathematically possible curation, then look for evidence.
  - Run the growth and essentiality tests, aerobic and anaerobic, on any candidate.
  - Use RAVEN 3.0.0b3.

## Findings

### 1. How the double knockout survives

At glucose uptake 20 mmol/gDW/h (pFBA):
- About 3.0 mmol/gDW/h of NADH runs through Hom6 (r_0546). In the wild type it is 0.19.
- 2.8 mmol/gDW/h of n-propanol is secreted.
- The oxidative pentose phosphate pathway supplies 8.1 mmol/gDW/h of NADPH, against 2.7 in the wild type. Hom2 and Gdh need that NADPH for the threonine route.

On 9.1.2 there is a second, smaller sink: a gene-less loop in which 2-oxoglutarate → 2-hydroxyglutarate → propionyl-CoA → propionate → propanal (r_4570, r_4571, r_4679 reversed, r_4678 reversed). It is the exit that the model uses when Hom6-NADH is blocked (knockout at 52% of wild type).

### 2. Thermodynamic class curation T (`classMods('T')`)

T makes 52 changes:
- 19 hydrolytic NAD(P)+ aldehyde dehydrogenases forward-only;
- 32 AMP-forming acyl-CoA ligases forward-only;
- gene-less mitochondrial r_1997 (pantetheine-phosphate adenylyltransferase) blocked.

r_4571 (seed:rxn00681) stays in the model. It was added as a gap-fill in PR #156, and the gap-fill needs its uphill cleavage direction: with r_4571 removed, or restricted to synthesis, 12 reactions can no longer carry flux with every exchange open (r_4570, r_4571, r_4581, r_4582, r_4608, r_0334, r_0966, r_1790, r_1997, r_2039, r_1151, r_0455). Blocking r_1997 removes flux from two reactions (r_1997 and r_0334) and closes the loop together with the two direction rules. The gene-less r_1997 has a cytosolic copy (r_0841, CAB4), and cab4Δ is lethal. With r_4571 kept, the aerobic wild type carries 0.195 mmol/gDW/h from 2-oxoglutarate to 2-oxobutanoate through r_4570, r_4571, r_4582 and r_4581, which does not use Hom3.

T on its own leaves the double knockout at 89%. T plus removing Hom6-NADH (set C1c) kills it. That combination is rejected, because Hom6 uses NADH (point 3).

Validation with the repository tests, from `compareValidation`:

| Set | Growth R² | Essentiality accuracy | TP/TN/FN/FP | Flux MFE | Exchange MRE | NH4/ATPase |
|---|---|---|---|---|---|---|
| 9.1.2 | 0.9014 | 0.9027 | 937/65/14/94 | 1.0618 | 0.0631 | 1.072 |
| T | 0.9014 | 0.9036 | 937/66/14/93 | 1.0618 | 0.0631 | 1.072 |
| C1 = r_0546 + r_4678 forward-only | 0.9113 | 0.9027 | 937/65/14/94 | 1.0678 | 0.0540 | 1.072 |
| C1c = r_0546 + T | 0.9113 | 0.9036 | 937/66/14/93 | 1.0666 | 0.0540 | 1.072 |

- **Essentiality:** with T, YGR277C (CAB4) becomes essential in all four conditions, which is correct. The r_1997 block makes this change.
- **C1c strain panel:** see `results/validation/validate_C1c.txt`.

### 3. Hom6 cofactor and the NADH/NADPH twin audit

- **Twin audit:** 25 reaction pairs differ only in NADH vs NADPH, 9 of them with the same gene. Only Hom6 (r_0546 / r_0547) affects the knockouts (`twins.m`, `twinEffect.m`, `results/twins.tsv`).
- **Hom6 uses both cofactors:** kcat 368 with NADH vs 521 with NADPH, and Km 7 µM vs 28 µM (UniProt P31116, citing Jacques et al. 2001, PMID 11341914). With the cofactor saturating, kcat is 563 with NADH and 530 with NADPH. Removing r_0546 is therefore not supported.

### 4. gpp1 gpp2 (related, unsolved)

The model gpp1 gpp2 double knockout also grows anaerobically (0.89 of wild type with T). In reality its anaerobic growth is severely inhibited and resumes only after prolonged incubation; 10 mM acetaldehyde restores it. The inhibition comes from glycerol 3-phosphate accumulating to about 100 times the wild-type level (Påhlman et al. 2001), a pool-size effect that a flux model does not represent.
- **Bypass:** a lipid futile cycle carries 2.46 mmol/gDW/h. It runs through ER Pah1 (r_2345) and Faa1/Faa4 (r_2202, r_2205), about 150 times the normal glycerolipid flux.
- **No structural fix:** on C1, 259 single changes make gpp1 gpp2 lethal, but every one also kills the wild type; the best keeps the wild type at 0.126 (`screenKO.m`, `results/screen_gpp12.txt`).

### 5. Exhaustive screen (`CATALOGUE.md`)

- **Screens:** `pairScreen3('base' | 'T', nw, w)`.
  - Every change considered blocks a reaction or forbids one direction. Only changes that remove flux used by the current optimum can lower growth, so only those were tested.
  - On 9.1.2: 428 such changes, about 120,000 LPs, 619 lethal sets, 106 minimal.
  - On T: 1016 lethal sets, 50 minimal (14 of them need T).

Family letters: A stops ethanol formation, B blocks pyruvate decarboxylase, C removes Hom6-NADH, D blocks the pentose phosphate pathway, E stops transport into the ER membrane and lipid particles, F closes glycine and propanol exits. The file names in `research_notes/`, the function names `traceP` and `chk`, and the generated page `explainer/index.html` with its source `scripts/page_template.html` keep the earlier letters: E (now A), Other (B), H (C), P (D), L (E), G (F).

| Family | Sets (9.1.2 + need T) | Wild type, anaerobic | Aerobic double knockout grows |
|---|---|---|---|
| A: stop ethanol formation | 3 | 39% | 3 of 3 |
| C: remove Hom6-NADH (+ a partner on 9.1.2) | 24 + 1 | 95–99% | 25 of 25 |
| D: block the pentose phosphate pathway (+ partner) | 60 + 10 | 59–86% | 56 of 70 |
| E: cut NADPH/DHAP transport into ER membrane and lipid particles | 9 | 100% | 0 of 9 |
| F: close a glycine exit and a propanol exit | 9 + 3 | 100% | 12 of 12 |
| B: Pdc block + maintenance block | 1 + 1 | 10% | 2 of 2 |

- **GPR route:** tying a reaction to GPD1 or GPD2 kills the knockout for 257 reactions on 9.1.2 (263 on T). For all but a few of them the wild type also needs the reaction, so the result is trivial.
- **Mechanism of family D:** without the oxidative PPP, NADPH comes from Ald6 (acetaldehyde → acetate). Every acetaldehyde that goes this way is one fewer that takes up NADH as ethanol, so the threonine route stops being a net NADH sink (`traceP.m`).

### 6. Literature check (`reports/Evidence for gpd1 gpd2 curations.md`)

| Family | Verdict |
|---|---|
| A | Contradicted: ethanol is the main fermentation product and leaves by diffusion. In the real double mutant, ethanol formation stops together with growth. |
| C | Contradicted at the anchor: Hom6 uses NADH. 11 of its 24 partners are supported on their own. |
| D | Contradicted: zwf1Δ is viable, anaerobic oxidative PPP flux is measured, and the non-oxidative branch runs both ways. |
| E | Contradicted: the transports are bookkeeping, and the aerobic knockout grows. |
| F | Propanol side contradicted: n-propanol is a wild-type product of Pdc and Adh. |
| B | Contradicted: Pdc is the gateway to fermentation, a Pdc-negative strain with a lactate dehydrogenase still cannot grow anaerobically, and the measured anaerobic maintenance requirement is 1 mmol ATP/gDW/h (model: 0.7). |
| T | Supported: aldehyde oxidation has ΔrG'° ≈ −55 kJ/mol, pyrophosphatase pulls the ligases forward, and r_1997 has no gene while cab4Δ is lethal. |

Changes supported on their own:
- T;
- closing 6-phosphogluconate export (r_4458 / r_4538; weak support);
- blocking the mitochondrial CoA loop (r_0119, r_0334; r_1997 is part of T);
- forbidding CoA export from peroxisomes (r_1700);
- forbidding malate export through Oac1 (r_4784);
- limiting the gene-less propionate transports (r_4608, r_4681, r_4686);
- making amino-acid/H+ symporters import-only.

**Symporter caveat:** the import-only symporter change is the change that #435 reverted. With it, 44 metabolites can no longer be secreted, among them pyruvate and 13 amino acids that yeast excretes. It is only defensible together with exporter reactions (Aqr1/Qdr2/Qdr3-type antiporters).

All seven literature tracks are complete. The notes behind the report are in `research_notes/`; the last two are `E_benchmark_ethanol_pdc.md` (benchmark, families A and B) and `H_hom6_threonine_capacity.md` (Hom6 cofactor use, threonine-pathway capacity and regulation). Results of those two tracks:
- **Benchmark:** the real double mutant does not grow anaerobically at all, in four reports from three laboratories and two strain backgrounds. Its growth stops in YPD as well as in YNB, its NAD(P)H is about 10 times the wild-type level, and the cells stay viable: acetaldehyde or acetoin restarts metabolism hours after the shift. The aerobic growth rate is 0.27 h⁻¹ against 0.51 h⁻¹ for the parent (Björkqvist 1997, full text).
- **No byproduct data:** no measurement of n-propanol, glycine or threonine exists for any glycerol-negative strain.
- **frd1Δ:** only the frd1Δ osm1Δ double mutant is reported anaerobically lethal (Arikawa 1998; Camarasa 2007).
- **Capacity:** Hom6 has enough capacity (about 5 mmol/gDW/h). Aspartate kinase (Hom3) is the limit. Turnover per subunit is 38 s⁻¹ (Marina 2004, who report 228 s⁻¹ per hexamer), 47 to 49 s⁻¹ (Bareich 2003) and 55 s⁻¹ (Isogai 2024). Threonine inhibition is hyperbolic (Hill coefficient 1.0, Ki 1.4 mM; Marina 2004), mixed (Ki 1.9 mM against aspartate, IC50 2.7 mM; Bareich 2003) or IC50 5.4 mM (Isogai 2024). Hom3 abundance is 505 µg/g protein in anaerobic batch cultures (Sjöberg 2024, Supplement S3, 0.45 g protein per gDW) and 4,691 molecules per pg dry weight in aerobic glucose chemostats (Lahtvee 2017, Table S3). The ceiling at full activity is 0.54 to 0.77 mmol/gDW/h anaerobically and 1.1 to 1.5 aerobically. The parental strain holds 3.8 µmol/gDW of total threonine (Isogai 2024), about 1.5 to 2 mM if evenly distributed (arithmetic with 29 to 35 fL per cell and 13 pg dry weight), which leaves 40 to 78% of the activity. Cytosolic aspartate is about 16 mM in rich medium (calculated from Kitamoto 1988, Table 1), above Km (1.1 to 4.6 mM). Fujiwara 2025 fits 0.25 mmol/gDW/h from oxaloacetate to threonine in aerobic wild-type cells, against 0.19 in the model's anaerobic wild type.
- **Biosynthetic need:** the model's biomass needs 0.58 mmol per gram of threonine, methionine and isoleucine from this route, 0.19 mmol/gDW/h at the anaerobic wild-type growth rate.
- **Paper status:** read in full: Marina 2004, Bareich 2003, Kitamoto 1988, de Groot 2007, Guadalupe Medina 2010 and 2013, Sjöberg 2024 (with supplement), Lahtvee 2017 (supplement), Isogai 2024 (with supplement), Fujiwara 2025 (with supplement), Nissen 2000, Ansell 1997, Björkqvist 1997 and Romagnoli 2012. Read only as abstracts or database records: Jacques 2001 (Hom6 kinetics), Ho 2018 (abundances, read through SGD), Arikawa 1998, Camarasa 2007 and Guijarro & Lagunas 1984.
- **Phenotype details:** Nissen 2000 found no anaerobic growth in mineral medium with vitamins only. Björkqvist 1997 found none with yeast extract and amino acids, and CO2 evolution and ethanol formation stopped completely; acetoin restored activity and was reduced to butanediol. Ansell 1997 found NAD(P)H at about 10 times the wild-type level and no relief in YPD. In the evolved acetate-reducing strain of Guadalupe Medina 2013, growth stopped and glucose consumption slowed when the acetate was used up, in cultures of up to 182 h. None of the papers reports threonine, glycine or n-propanol for the unrescued mutant.

### 7. All supported changes together (set S, `supportedSet.m`)

S is T plus every other change the literature check supports:
- the 23 reversible amino-acid/H+ symporters made import-only, which is the symporter class from family F;
- the 9 reversible phosphoester/H+ symporters made import-only: 6-phosphogluconate (r_4458) and 8 other phosphoesters and nucleotide monophosphates with no excretion evidence in #434. With r_4458 import-only, the 6-phosphogluconate exchange r_4538 can carry no flux, so it needs no block. The full list of both classes is in `results/supported_set.txt`;
- r_0119, r_0334 and r_1997 blocked (the mitochondrial CoA loop);
- r_1700 forward forbidden (free CoA out of peroxisomes);
- r_4784 reverse forbidden (malate out through Oac1);
- r_4608 blocked, r_4681 reverse and r_4686 forward forbidden (gene-less transports of the propionate loop);
- r_4570 forward forbidden (NAD+-dependent D-2-hydroxyglutarate oxidation).

The variants add gene-less H+ antiport exporters as test reactions for the 18 amino acids with excretion evidence in #434, then a glycine exporter, then Cha1 (r_0692) switched off. Cha1 is not expressed without serine or threonine in the medium, which makes that last variant an expression assumption rather than a structural curation.

Anaerobic results at glucose uptake 20. Mutant and rescue values are fractions of the same set's wild type; fluxes are those of the double knockout, in mmol/gDW/h.

| Set | Wild type (fraction of 9.1.2) | gpd1, gpd2 | gpd1 gpd2 | gpp1 gpp2 | gpd1 gpd2 aerobic | Rescues: acetaldehyde, acetoin, acetate, mhpF + acetate | Hom6-NADH | n-propanol |
|---|---|---|---|---|---|---|---|---|
| 9.1.2 | 0.330 (1.00) | 1.00, 1.00 | 0.888 | 0.890 | 1.00 | 1.25, 1.25, 0.91, 1.18 | 3.02 | 2.85 |
| T | 0.330 (1.00) | 1.00, 1.00 | 0.888 | 0.890 | 1.00 | 1.25, 1.25, 0.91, 1.18 | 3.02 | 2.85 |
| T + amino-acid symporters | 0.330 (1.00) | 1.00, 1.00 | 0.888 | 0.890 | 1.00 | 1.25, 1.25, 0.91, 1.18 | 3.03 | 2.86 |
| S | 0.317 (0.96) | 1.00, 1.00 | 0.875 | 0.876 | 1.00 | 1.25, 1.25, 0.89, 1.19 | 3.82 | 3.66 |
| S + #434 exporters | 0.317 (0.96) | 1.00, 1.00 | 0.875 | 0.876 | 1.00 | 1.25, 1.25, 0.89, 1.19 | 3.82 | 3.66 |
| S + #434 exporters + glycine exporter | 0.317 (0.96) | 1.00, 1.00 | 0.875 | 0.877 | 1.00 | 1.25, 1.25, 0.89, 1.19 | 3.81 | 3.65 |
| S + #434 exporters + Cha1 off | 0.317 (0.96) | 1.00, 1.00 | 0.875 | 0.876 | 1.00 | 1.25, 1.25, 0.89, 1.19 | 3.82 | 3.36 |

- **The knockout survives every variant at 87.5%.** Its escape grows: Hom6-NADH rises from 3.0 to 3.8 and n-propanol from 2.85 to 3.66. Without Cha1, Ilv1 still makes 2-oxobutanoate from threonine.
- **The Oac1 change is the only one that touches the wild type** (`supportedLoo.m`). It removes a malate/oxaloacetate exchange that the wild type ran at 0.62. The wild type then makes more glycerol (4.17 vs 3.79) and grows 3.9% slower. The amino-acid symporters cost 0.2%. Every other change costs nothing.
- **A new wrong prediction:** the ape1 knockout (YKL103C, vacuolar aminopeptidase I) becomes lethal in anaerobic minimal medium.
  - **Cause:** with the glycine symporter r_1173 import-only, the anaerobic wild type must still get rid of 0.025 mmol/gDW/h of glycine. It does so by making Ala-Gly in the vacuole with Ape1 run backwards (r_4203), then secreting the dipeptide (r_4474, r_4473, r_4496). Peptide synthesis by a hydrolase run in reverse is not feasible.
  - **Consequence:** with Ape1 made hydrolysis-only, the S wild type cannot grow anaerobically at all. Restoring r_1173 on its own makes the ape1 knockout viable again (0.317) (`traceYKL.m`, `traceYKL2.m`).
  - **Requirement:** the symporter class therefore needs a glycine exit as well as the #434 exporters. The reversible peptidases are a hydrolase class that could be curated like T.

Validation (`runSupported`, `compareValidation`):

| Set | Growth R² | Essentiality accuracy | TP/TN/FN/FP | Flux MFE | Exchange MRE | NH4/ATPase |
|---|---|---|---|---|---|---|
| 9.1.2 | 0.9014 | 0.9027 | 937/65/14/94 | 1.0618 | 0.0631 | 1.072 |
| T | 0.9014 | 0.9036 | 937/66/14/93 | 1.0618 | 0.0631 | 1.072 |
| S | 0.9086 | 0.9036 | 937/66/14/93 | 1.0628 | 0.0585 | 1.071 |
| S without the Oac1 change | 0.9035 | 0.9036 | 937/66/14/93 | 1.0659 | 0.0609 | 1.071 |

Compared with 9.1.2:
- **CAB4 (YGR277C):** essential in all four conditions, which comes from T and is correct.
- **APE1 (YKL103C):** lethal in anaerobic minimal medium, which is wrong (see above).
- **With the Oac1 change:** the anaerobic growth ratios of the ipp1 (YBR011C) and fum1 (YPL262W) knockouts also move by more than 0.05.

The repository essentiality score is unchanged by the ape1 call, because that score does not use the anaerobic minimal condition.

### 8. Corrections the screen did not test (`unscreened.m`, `unscreenedVariant.m`)

Each correction was applied to 9.1.2, T and S, run through the strain panel and run through `validate` on 9.1.2 (`runUnscreened`). None of them changes the anaerobic double knockout (0.888 on 9.1.2 and T, 0.875 on S).

| Variant | Change | Result |
|---|---|---|
| `dld3c` | r_4755 (mitochondrial) keeps DLD2 (YDL178W); a cytosolic copy with DLD3 (YEL071W) is added | The wild type ferments to D-lactate (31.2) instead of ethanol; aerobic wild type +1.8%; exchange MRE 0.063 → 0.505 |
| `dld3cJ` | `dld3c` with Jen1 (r_1136) import-only | The wild type makes ethyl (R)-lactate (15.6) instead of ethanol; exchange MRE 0.387 |
| `frd1` | r_1000 with FRD1 (YEL047C) only | No change; validation identical to 9.1.2 |
| `frdClass` | r_1000 and r_0455 to FRD1, mitochondrial r_0454 to OSM1 (YJR051W) | frd1Δ becomes anaerobically lethal, which the literature contradicts |
| `faaAcs1`, `faaNone` | r_4679 with ACS1 (YAL054C), or no gene | No change |
| `papNone` | r_1642 without YPR011C | No change |
| `pcd1`, `pcd1t` | r_0119 replaced by peroxisomal CoA hydrolysis with PCD1 (YLR151C); `pcd1t` adds gene-less PAP and phosphopantetheine transport to the cytosol | The new reaction carries no flux (`pcd1`) or at most 0.13 (`pcd1t`): the same effect as blocking r_0119 |
| `acp`, `acpSrc` | r_0119 replaced by mitochondrial apo-ACP phosphopantetheinylation with PPT2 (YPL148C); `acpSrc` adds an apo-ACP source | The new reaction carries no flux, because no reaction consumes holo-ACP net |

- **Dld3 in the cytosol** does not open an NADH escape. With Ser3/Ser33 (r_4570 reverse) it forms an NADH-dependent D-lactate dehydrogenase, which balances NADH like ethanol formation and so replaces ethanol, not glycerol. pFBA selects it because the two fermentations give the same growth. It cannot be adopted without a measured Ser3/Ser33 rate.
- **The aerobic +1.8%** comes from the complex III/IV proton fit of #193. Dld1 (r_0002) oxidises D-lactate with cytochrome c, the proton loss of r_0438 then replaces proton export by the plasma-membrane H+-ATPase (r_0227), and the bypass of complex III costs less than it should (`traceDld3.m`). The same route changes the aerobic growth ratios of the ten complex III gene knockouts by more than 0.05 (`results/validation/compare_unscreened_capacity.txt`). This is reported on issue #12 for the five reactions that reduce or oxidise cytochrome c outside complexes III and IV (r_0001, r_0002, r_0004, r_4382, r_0437).

### 9. A capacity bound on aspartate kinase (`capacityHom3.m`, `capacityLoo.m`)

r_0215 bounded at the ceilings from the track 2 note. Mutant and rescue values are fractions of the same model's wild type; output in `results/capacity_hom3.txt`.

| Background | r_0215 bound | Wild type anaerobic | gpd1 gpd2 | gpp1 gpp2 | Wild type aerobic | gpd1 gpd2 aerobic | Rescues: acetaldehyde, acetoin, acetate, mhpF + acetate |
|---|---|---|---|---|---|---|---|
| 9.1.2 | none | 0.330 | 0.888 | 0.890 | 0.857 | 1.00 | 1.25, 1.25, 0.91, 1.18 |
| 9.1.2 | 0.27 | 0.330 | 0.551 | 0.753 | 0.762 | 1.00 | 1.25, 1.25, 0.71, 1.18 |
| T | 1.06 | 0.330 | 0.312 | 0.793 | 0.857 | 1.00 | 1.25, 1.25, 0.34, 1.18 |
| T | 0.27 | 0.330 | 0.080 | 0.753 | 0.762 | 1.00 | 1.25, 1.25, 0.085, 1.18 |
| T | 0.14 | 0.328 | 0.042 | 0.751 | 0.395 | 1.00 | 1.22, 1.22, 0.045, 1.18 |
| S | 0.27 | 0.317 | 0.062 | 0.709 | 0.762 | 1.00 | 1.21, 1.21, 0.073, 1.19 |

- **At 0.27, T and S make the anaerobic knockout lethal** and keep the rest of the benchmark: anaerobic wild type unchanged, aerobic knockout viable, acetaldehyde, acetoin and mhpF-plus-acetate rescues viable. Acetate without mhpF no longer rescues (it did at 0.91 without the bound), which matches Guadalupe Medina et al. 2010.
- **On 9.1.2 the bound is not enough** (0.551): the 2-hydroxyglutarate/propionate loop takes over. With the bound, any one loop-breaking change suffices: T, r_0119, r_0334, r_1997, r_1700, r_4608, r_4681, r_4686 or r_4784 each give 6 to 8% (`capacityLoo`). The symporter classes and r_4570 are not needed.
- **Sensitivity:** see the sweep below. The growth rate of the knockout falls steadily with the bound (0.29 h⁻¹ unbounded, 0.10 at 1.06, 0.039 at 0.4, 0.026 at 0.27). At 0.14 (half-inhibited, aerobic abundance) the anaerobic wild type keeps 99% and the aerobic wild type falls to 0.395 h⁻¹.
- **Aerobic wild type:** falls from 0.857 to 0.762 h⁻¹ at glucose uptake 10 (measured: 0.51 h⁻¹ for W303-1A). The wild type is held up by the gene-less r_4571 route from 2-oxoglutarate to 2-oxobutanoate, which does not use Hom3 (0.195 mmol/gDW/h). With r_4571 removed, the same bound gives 0.464.
- **Not matched:** gpp1 gpp2 stays at 71 to 75%. In completeY7 medium the knockout keeps full growth in every background and at every bound, because the model's wild type makes no glycerol in that medium (Ansell found the block in YPD too).

Validation with the bound at 0.27 (`validate('T_AK027', ...)`, `validate('S_AK027', ...)`):

| Set | Growth R² | Essentiality accuracy | TP/TN/FN/FP | Flux MFE | Exchange MRE | NH4/ATPase |
|---|---|---|---|---|---|---|
| T | 0.9014 | 0.9036 | 937/66/14/93 | 1.0618 | 0.0631 | 1.072 |
| T + r_0215 ≤ 0.27 | 0.9065 | 0.9036 | 937/66/14/93 | 1.0623 | 0.0631 | 1.072 |
| S | 0.9086 | 0.9036 | 937/66/14/93 | 1.0628 | 0.0585 | 1.071 |
| S + r_0215 ≤ 0.27 | 0.9142 | 0.9036 | 937/66/14/93 | 1.0628 | 0.0585 | 1.071 |

The essential genes are those of T and S without the bound (CAB4; with S also APE1 in anaerobic minimal medium). With the bound, the growth ratio of one knockout (PGK1, YCR012W, aerobic minimal medium) moves by more than 0.05 on T; on S the anaerobic ratios of IPP1 (YBR011C) and FUM1 (YPL262W) move as well.

#### Bound sweep with the kinetic estimates (`sweepHom3.m`, `results/hom3_bound_sweep.txt`)

Anaerobic gpd1 gpd2 on T against the r_0215 bound; the anaerobic wild type is unchanged down to 0.2 (0.993 at 0.14).

| r_0215 bound | gpd1 gpd2 / wild type | gpd1 gpd2 (h⁻¹) | Basis |
|---|---|---|---|
| none (3.1) | 0.888 | 0.2935 | |
| 1.8 to 1.07 | 0.53 to 0.32 | 0.175 to 0.104 | aerobic chemostat abundance (Lahtvee), 38 to 55 s⁻¹, up to 1.8 |
| 0.77 to 0.54 | about 0.22 to 0.16 | about 0.07 to 0.05 | anaerobic abundance (Sjöberg), no inhibition |
| 0.6 | 0.177 | 0.058 | anaerobic abundance, inhibition leaves 78% |
| 0.4 | 0.118 | 0.039 | central estimate |
| 0.33 | about 0.10 | about 0.033 | lethal threshold |
| 0.27 | 0.080 | 0.026 | |
| 0.2 | 0.059 | 0.020 | anaerobic abundance, inhibition leaves 40% |

The aerobic wild type is unchanged down to a bound of 0.36 and falls to 0.89 at 0.27 and 0.66 at 0.2 (fraction of its unbounded growth). The anaerobic estimate of 0.2 to 0.6 therefore leaves the knockout at 6 to 18% of wild type, around the lethal threshold. The abundance comes from one reference strain in batch culture; the engineered 2,3-butanediol strain in the same study has 806 µg/g (1.6 times higher), so the knockout's own level is unknown.

#### Redox load (`nadhLoad.m`, `results/nadh_load.txt`)

With the Hom6 NADH step (r_0546) blocked and an artificial cytosolic NADH sink added, the knockout needs 10.28 mmol NADH per g dry weight of biomass, linear in growth (3.4 mmol/gDW/h at the wild-type rate of 0.33 h⁻¹; the model wild type exports 3.79 mmol/gDW/h of glycerol). A sink of X mmol/gDW/h supports a growth rate of X/10.28 h⁻¹. At zero growth with the escape closed, wild type and knockout both run full fermentation (20 glucose, 40 ethanol, 40 ATP maintenance), because ethanol fermentation is redox-neutral. Björkqvist 1997 observed that ethanol formation and CO2 evolution stopped in the real mutant, and Ansell 1997 measured NAD(P)H at about 10 times the wild-type level. A flux model has no mechanism for this; a stall needs a constraint that links glycolytic flux to the NAD⁺/NADH ratio. A lumped dynamic model with that coupling (`stallToy.py`, `results/stall_toy.txt`) gives growth equal to the sink capacity divided by 10.28 and glycolysis at 8 to 19% of its maximum for sink capacities of 0.2 to 0.6 mmol/gDW/h, and never reaches zero growth.

#### Enzyme-constrained model (`ecModelHom3Yml.py`, `ecModelHom3.py`, `results/ecmodel_hom3_yml.txt`, `results/ecmodel_hom3.txt`)

ecYeastGEM 9.1.1 from CompMetEng/ecModels, loaded with geckopy, glucose uptake 20 mmol/gDW/h. The anaerobic condition is `data/conditions/anaerobic.yml` of yeast-GEM (with `copies: true` on r_0714 and r_0659), applied with raven-toolbox `apply_condition` and the amino-acid step of `yeastgem.conditions`. The wild type grows at 0.329 h⁻¹. Knockout growth is a fraction of the wild type of the same variant.

| Variant | gpd1 gpd2 / wild type | r_0215 flux | n-propanol | succinate export |
|---|---|---|---|---|
| `anaerobic.py` of ecModels (forward half of r_0714 closed only) | 0.911 | 0.17 | 0.00 | 3.52 |
| `anaerobic.yml` | 0.565 | 1.91 | 1.80 | 0.41 |
| `anaerobic.yml`, Hom3 protein capped at 0.227 mg/gDW, kcat 55 / 47 / 38 | 0.254 / 0.223 / 0.188 | 0.77 / 0.66 / 0.53 | 0.81 / 0.71 / 0.60 | 0.35 / 0.35 / 0.34 |
| same with T | 0.229 / 0.196 / 0.158 | 0.77 / 0.66 / 0.53 | 0.73 / 0.62 / 0.50 | 0.15 / 0.13 / 0.11 |
| same with T, kcat 47, cap 0.14 / 0.36 | 0.121 / 0.310 | 0.41 / 1.05 | 0.38 / 0.99 | 0.08 / 0.21 |

- **The ecModel does not reproduce a lethal knockout.** The most constrained variant (T, kcat 38, cap 0.227 mg/gDW, no threonine inhibition) keeps 16% of wild-type growth. The real double mutant does not grow.
- **The `anaerobic.py` of ecModels leaves the knockout at 91% through a different route.** It closes only the forward half of the split reaction r_0714 (cytosolic malate dehydrogenase, Mdh2), so the NADH-consuming reverse half stays open. Oxaloacetate is reduced to malate, cytosolic fumarase runs in reverse (r_0452_REV), and Frd1 with the Lot6 FMN reductase (r_1000, r_0441) reduces fumarate to succinate, which leaves the cell at 3.5 mmol/gDW/h (wild type 0.06). Yeast-GEM 9.1.2 closes the whole of r_0714 in `applyEnvironment`. The `copies: true` key in `anaerobic.yml` closes `<id>_REV`, `<id>_EXP_<n>` and `<id>_REV_EXP_<n>`; it is read by `applyCondition` (RAVEN) and `apply_condition` (raven-toolbox) on the branches `feat/condition-copies`, and the ecModels branch that replaces `anaerobic.py` by the yml is prepared in a separate session.
- **The enzyme constraint alone leaves the knockout at 56%.** The threonine route carries 1.9 mmol/gDW/h through Hom3 (3.0 in 9.1.2) and 1.8 as n-propanol, and the total protein pool limits the growth. The ecModel assigns Hom3 a kcat of 227 s⁻¹ (BRENDA, no tuning), which is the hexamer value of Marina 2004 applied to the 58.1 kDa subunit; with 38 to 55 s⁻¹ per subunit the result is the same.
- **A cap on the Hom3 protein at the anaerobic abundance gives 16 to 25%.** 0.227 mg/gDW is 505 µg/g protein (Sjöberg 2024) times 0.45 g protein per gDW. This agrees with the flux bound of section 9 (0.54 to 0.77 mmol/gDW/h gives 16 to 22%). Threonine inhibition is not in the ecModel; it would lower the capacity further (0.2 to 0.6), which gives 6 to 18% in the flux model.
- **Neither model gives zero growth.** The capacity explains why the escape is small, not why growth stops. The stall seen in the mutant (Björkqvist 1997: CO2 and ethanol formation stop; Ansell 1997: NAD(P)H about 10 times the wild type) needs a constraint that links glycolytic flux to the NAD⁺/NADH ratio, which a lumped model tested only with assumed parameters (`stallToy.py`).
- **T has little effect in the ecModel** (0.196 with T, 0.223 without), and 14 of its 52 rules have no reversible reaction pair in 9.1.1.

#### The arrest in the literature (`richHom3.m`, `stallToy.py`, `results/rich_hom3.txt`, `results/stall_toy.txt`)

- **The arrest is reversible.** Acetaldehyde (10 mM) and acetoin restore anaerobic growth, ethanol and CO2 formation of the double mutant, and acetoin restores metabolic activity at once but activity stops again when it is used up (Ansell 1997, Björkqvist 1997, Valadi 2003, all full text). NAD(P)H rises after the shift to anaerobic conditions and returns to a normal level with acetaldehyde or acetoin; the excess is NADH, not NADPH (Ansell 1997).
- **The anaerobic growth curve is flat.** OD610 stays at 0.042 to 0.047 over 21 h in Valadi 2003, Fig. 1 (read from the plot), a growth rate of at most about 0.005 h⁻¹. The flux model at the capacity estimate predicts 0.02 to 0.06 h⁻¹.
- **Oxygen shows the threshold.** In the oxygen-programmed chemostat of Costenoble 2000 the double mutant grew at 0.13 h⁻¹ at higher oxygen supply. Its growth fell to zero as the oxygen uptake rate dropped to 0.4 mmol/gDW/h, then CO2 evolution dropped and glucose accumulated.
- **The NADH load agrees.** Nordström 1968 gives about 6 mmol glycerol (so about 12 mmol NADH) per g dry matter; Albers 1996 gives 17.9 to 21.2 mmol NADH per g protein with ammonium. The model needs 10.28 mmol per g biomass.
- **Rich medium does not remove the arrest in the real mutant** (Ansell 1997, YPD), while the model knockout grows at the full wild-type rate in complete medium with zero Hom3 flux at every bound (`richHom3.m`), because no NADH surplus remains once amino acids are supplied. Albers 1996 reports a remaining 5.9 to 7.7 mmol NADH per g protein with an amino acid mixture, so the real cell has an NADH source that the model lacks.
- **Interpretation.** The model knockout survives through a capacity-limited NADH sink. The estimated Hom3 capacity (low abundance, threonine inhibition) is lower than the sink needed for full growth, so NADH would accumulate. The complete halt of glycolysis, and its persistence in rich medium, need effects that a flux model cannot represent. These have not been identified (TDH1 induction under reductive stress is reported by Valadi 2003, without a mechanism). This is consistent with the data.
- **Not found:** n-propanol, glycine or threonine measurements for the unrescued double mutant, flux values for Hom3 in mmol/gDW/h, and kinetic evidence that NADH inhibits yeast GAPDH.

## Open decisions

1. **Export as a cap.** Does closing the export or exchange of a product yeast makes count as a cap at zero? The report treats it as one, but this has not been confirmed.
2. **Capacity.** Either document the double knockout as a known false positive, with its mechanism, or bound aspartate kinase (r_0215) at its estimated capacity of 0.2 to 0.6 mmol/gDW/h, from kcat, anaerobic abundance and threonine inhibition. With T, a bound of 0.27 reproduces the benchmark except in rich medium (section 9). It is a new kind of constraint under the no-cap rule. The literature on the real mutant (section 9) describes a reversible NADH-driven arrest that neither this bound nor any structural curation reproduces, which supports documenting the knockout as a known false positive. The anaerobic estimate (0.2 to 0.6) leaves the knockout at 6 to 18%, and it is lethal at bounds of about 0.33 or lower.
3. **Symporters:** whether to revisit #435 by making the amino-acid/H+ symporters import-only and adding exporters.
4. **T on its own merits:** whether to adopt T and the other supported fixes regardless of the knockout. T barely changes validation. S raises growth R² from 0.901 to 0.909, but it brings the ape1 false lethal unless a glycine exit is added (section 7).

## Next steps

1. **Combined test of all supported changes: done** (section 7). The knockout is not lethal. If S is adopted for its own sake, two things must come with it:
   - a glycine exit, together with the #434 exporters;
   - a decision on hydrolysis-only peptidases.
2. **Corrections that were not screened: done** (section 8). None changes the knockout. The FRD1-only rule of r_1000 and the Faa and YPR011C rules can be adopted for their own sake. Dld3 in the cytosol needs a Ser3/Ser33 rate first.
3. **Literature tracks: done** (section 6). Before a decision rests on them, the papers read only as abstracts need their full texts (listed in section 6).
4. **Decide on the capacity bound** (open decision 2). If it is adopted, check the rich-medium result, where the model wild type needs no glycerol. The ecModel run (section 9) agrees with the flux bound once the Hom3 protein is capped at the anaerobic abundance, and it does not reproduce a lethal knockout (16 to 25%). Its anaerobic switch leaves the reverse half of r_0714 open, and its Hom3 kcat of 227 s⁻¹ is a hexamer value.
5. **Cytochrome c proton defect** (issue #12): refit complex III/IV, or move the proton terms to the reactions that reduce and oxidise cytochrome c.
6. **Upstream the RAVEN 3.0.0b3 fix to `code/modelTests/essentialGenes.m`** (see below).
7. **Experiment that would settle it:** measure n-propanol, glycine and threonine in gpd1Δ gpd2Δ after a shift to anaerobic conditions. No such data were found.

## Reproducing

The scripts expect a workspace folder, named in the environment variable `GPD_WS`, holding:
- `ygem912/`: a checkout of `0ddd0a2`, with one change in `code/modelTests/essentialGenes.m`. RAVEN 3.0.0b3 no longer accepts the third argument:
  ```
  -[genes, fluxes, originalGenes, details, grRatioMuts]=findGeneDeletions(model,'sgd','fba');
  +[genes, fluxes, originalGenes, details, grRatioMuts]=findGeneDeletions(model,'sgd');
  ```
- `raven_b3/`: RAVEN at tag `3.0.0b3`.
- `gpd/`: a copy of `scripts/`. All outputs are written here.

`initGpd.m` takes the Gurobi MATLAB folder from the environment variable `GUROBI_MATLAB`, and uses `C:/gurobi1301/win64/matlab` when it is unset. The first runs used MATLAB R2026a and Gurobi 13.0.1; MATLAB R2024b with Gurobi 13.0.2 reproduces the baseline, T and S results exactly. LPs are solved with Gurobi directly (`lpSetup`, `lpGrowth`, `lpPFBA`), using warm-started dual simplex at about 8 ms per LP.

1. `baseline` writes `m912aer.mat` and `m912an.mat` (aerobic and anaerobic 9.1.2).
2. **Screens:**
   - Run `pairScreen3(bg, nw, w)` for `w = 1..nw`, as separate MATLAB processes. This writes `pairs3/<bg>/w<w>.tsv`.
   - Then run `annotate3(bg)`, which writes `catalogue_<bg>.tsv` and `gpr_route_<bg>.tsv`.
   - Then `python catalogue.py <folder> <out.md>` writes the body of `CATALOGUE.md`. The header was written by hand.
3. **Candidates:**
   - `runClass('T')` and `runClass('C1c')` run `strainPanel` and `validate`.
   - `runCandidate('C1' | 'C1b' | 'C2' | 'C3')` and `runSet('Badh' | 'Bpdc' | 'Cadh' | 'Cpdc')` cover the early candidates.
   - `supportedSet` writes `supportedSet.mat` and prints the table in section 7.
   - Then `runSupported('S')` and `runSupported('Snooac')` run `validate`, and `supportedLoo` attributes the wild-type change to single changes.
   - `compareValidation({...})` prints the validation tables.
   - `unscreened(bgs, vars)` prints the benchmark for the corrections of section 8 (`unscreenedVariant` defines them), and `runUnscreened(names)` runs `validate` on them. `validate(tag, mods, fn)` takes a function handle as third argument for changes that `applyMods` cannot express.
   - `capacityHom3(bgs)` and `capacityLoo(cap)` print the tables of section 9. `sweepHom3` prints the bound sweep and `nadhLoad` the redox load.
4. **Explainer page:** `python page_data.py <folder with catalogue_*.tsv> > page_data.json`, then replace `__DATA__` in `page_template.html`.

The workspace path is read from `GPD_WS` in `initGpd.m`, `initGpdWs.m` and `prepModel.m`.

## Files

| Path | Contents |
|---|---|
| `CATALOGUE.md` | Every minimal change set, by family, with criteria and growth ratios |
| `tables/` | `catalogue_base.tsv`, `catalogue_T.tsv`, `gpr_route_base.tsv`, `gpr_route_T.tsv` |
| `reports/` | Literature verdict per family and per change |
| `research_notes/` | Cited notes behind the report: families F, C partners, E, D and T; the benchmark with families A and B; Hom6 and threonine-pathway capacity |
| `explainer/index.html` | Explainer page with the pathway map, verdicts and all tables |
| `results/screen_pairs2/`, `results/screen_pairs3/` | Raw screen output (first screen on T with wild type ≥ 90%; complete screens on 9.1.2 and T) |
| `results/validation/` | `validate` logs for 9.1.2 (`base`), T, C1, C1b, C1c, C2, C3, Badh, Bpdc, Cadh, Cpdc, S, Snooac, the variants of section 8 (`V_*`) and T and S with the r_0215 bound (`T_AK027`, `S_AK027`). Set definitions are in `runCandidate.m`, `runSet.m`, `classMods.m` and `supportedSet.m`. |
| `results/supported_set.txt` | Output of `supportedSet`: both symporter classes and the benchmark table of section 7 |
| `results/twins.tsv`, `results/classify.txt`, `results/screen_gpp12.txt` | Twin audit, class listing, gpp1 gpp2 screen |
| `results/unscreened.txt` | Output of `unscreened` on 9.1.2, T and S (section 8) |
| `results/capacity_hom3.txt` | Output of `capacityHom3` and `capacityLoo` (section 9) |
| `results/hom3_bound_sweep.txt`, `results/nadh_load.txt`, `results/ecmodel_hom3.txt`, `results/ecmodel_hom3_yml.txt` | Output of `sweepHom3`, `nadhLoad`, `ecModelHom3.py` (`anaerobic.py` switch) and `ecModelHom3Yml.py` (`anaerobic.yml`) (section 9) |
| `results/classMods_T.txt` | The 52 reaction rules of `classMods('T')`, read by `ecModelHom3.py` |

Logs are saved as `.txt` because the repository ignores `*.log`.

Scripts by purpose:

| Purpose | Scripts |
|---|---|
| Set-up and LP helpers | `initGpd`, `initGpdWs`, `baseline`, `prepModel`, `applyMods` (`'r_x'` blocks, `'r_x:fwd'` sets lb = 0, `'r_x:rev'` sets ub = 0), `classMods`, `lpSetup`, `lpGrowth`, `lpPFBA`, `koGrowth`, `completeY7`, `lpTime` |
| Complete screens | `pairScreen2` + `mergePairs` (T, wild type ≥ 90%), `pairScreen3` + `annotate3` (9.1.2 and T, wild type ≥ 10%), `catalogue.py` |
| Classes and audits | `classify`, `twins`, `twinEffect`, `testGpdGpp`, `screenKO` |
| Candidate checks | `strainPanel`, `validate`, `runClass`, `runSet`, `runCandidate`, `supportedSet`, `runSupported`, `compareValidation`, `groupA`, `richTest`, `richHom3`, `stallToy` (Python), `robust`, `gpdRescues` |
| Unscreened corrections and capacity | `unscreened`, `unscreenedVariant`, `runUnscreened`, `traceDld3`, `capacityHom3`, `capacityLoo`, `sweepHom3`, `nadhLoad`, `ecModelHom3.py`, `ecModelHom3Yml.py` |
| Tracing | `traceKO`, `traceP`, `traceWT`, `traceMets`, `chk` (families A and B), `supportedLoo`, `traceYKL`, `traceYKL2`, `analyseSinks`, `showRxns`, `listRev` |
| Early exploration | `screenSingles`, `screenPairs` (stricter early thresholds), `testSets`, `autoChain`, `chainStep`, `capSweep` (flux caps, which are not allowed as curation) |
| Explainer page | `page_data.py`, `page_template.html` |

Known issues:
- The tracing part of `groupA.m` fails, because a variable named `full` shadows the function. Its aerobic results are valid.
- Early scripts use glucose uptake 19.1 and older thresholds.
- `validate.m` looks for an acetoin exchange, which 9.1.2 does not have, so its `+acetoin` column equals growth without acetoin. `gpdRescues.m` adds acetoin transport and exchange, and the benchmark tables use it.
