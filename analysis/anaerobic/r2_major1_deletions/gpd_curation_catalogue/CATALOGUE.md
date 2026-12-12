# Model changes that make anaerobic gpd1 gpd2 lethal: catalogue of all single changes and pairs

This is a mathematical catalogue. The literature check of every change is in `reports/Evidence for gpd1 gpd2 curations.md`, and `HANDOVER.md` gives the overall status. None of the change sets has been run through the validation tests. The aerobic double-knockout column is reported but not used as a filter.

## Question

Which model changes make the gpd1 gpd2 double knockout (YDL022W, YOL059W) lethal under anaerobic growth on glucose, while the single knockouts stay viable?

## Criteria

- **Conditions:** anaerobic minimal medium (`applyEnvironment(model,'anaerobic')`), glucose uptake 20 mmol/gDW/h, FBA with Gurobi 13.0.1 and RAVEN 3.0.0b3.
- **Lethal:** growth of the double knockout below 10% of the changed wild type.
- **Viable single knockouts:**
  - The gpd2 single knockout's growth is recorded, not used as a filter. It equals the changed wild type in every set listed.
  - The gpd1 single knockout loses no reaction in the model, because r_0491 is catalysed by GPD1 or GPD2. It always grows like the wild type.
- **Viable wild type:** the changed wild type must keep at least 10% of the unchanged wild type's growth. Its growth is reported, not filtered further.
- **Not used as filters:** aerobic growth, gene essentiality, the other validation tests, biological evidence and the no-cap rule. For each set the tables report the aerobic growth of the wild type and of the double knockout, on glucose 10.

## Changes enumerated

- **Change types:**
  - Block a reaction (lb = ub = 0).
  - Forbid one direction of a reversible reaction.
- **Reactions:** every reaction except growth (r_2111), biomass (r_4041) and the two GPD reactions (r_0491, r_0492). Exchanges, transports, gene-less reactions and pseudoreactions are all included.
- **Set sizes:** all single changes and all pairs, enumerated exhaustively.
- **Pruning:** a change can only lower growth if it touches a reaction that carries flux in the current optimum. Every other change is skipped, and this cannot miss a hit.
- **Minimal sets only:** a pair is dropped if one of its two changes is a hit on its own.
- **Backgrounds:**
  - yeast-GEM 9.1.2, meaning develop plus PR #438.
  - 9.1.2 plus the thermodynamic class curation T. T makes 19 hydrolytic aldehyde dehydrogenases and 32 AMP-forming acyl-CoA ligases irreversible in their written direction, and blocks the gene-less mitochondrial reaction r_1997 (`scripts/classMods.m`).

## What this implies for other kinds of curation

- **Adding reactions:** this can never make a knockout lethal on its own, because it only enlarges the feasible space.
- **Cofactor swaps, relocations and replacements:** each is a removal plus an addition. It can only work if the removal alone works, so its candidates are among the sets listed here. Even then, the added reaction may restore growth.
- **GPR changes:** making a reaction require GPD1 or GPD2 removes it from the double knockout only. These are listed separately as the "GPR route".
- **Not covered:**
  - Changes to stoichiometry or biomass composition.
  - Sets of three or more changes, except where the T background supplies the extra changes.
  - Other glucose uptake rates.

## Overview

### yeast-GEM 9.1.2: 106 minimal sets (3 single changes, 103 pairs)

Family letters: A stops ethanol formation, B blocks pyruvate decarboxylase, C removes Hom6-NADH, D blocks the pentose phosphate pathway, E stops transport into the ER membrane and lipid particles, F closes glycine and propanol exits. The file names in `research_notes/`, the function names `traceP` and `chk`, and the generated page `explainer/index.html` with its source `scripts/page_template.html` keep the earlier letters: E (now A), Other (B), H (C), P (D), L (E), G (F).

| Family | Sets | Wild type, anaerobic | Aerobic gpd1 gpd2 viable | What the changes do in the model |
|---|---|---|---|---|
| A | 3 | 39% | 3 of 3 | Stop ethanol formation or export (single changes). |
| C | 24 | 95–99% | 24 of 24 | Remove the NADH version of homoserine dehydrogenase (r_0546), which is the entry to the threonine → propanol / glycine NADH sink. A second change closes one of the remaining sinks: the 2-hydroxyglutarate / propionate loop, propanol formation, or a smaller one. |
| D | 60 | 59–84% | 46 of 60 | Block the oxidative or non-oxidative pentose phosphate pathway, plus a partner. Not traced. |
| E | 9 | 100% | 0 of 9 | Stop NADPH, NADP+ or DHAP entering the ER-membrane and lipid-particle compartments. This cuts the acyl-DHAP route to lipid backbones, so the aerobic double knockout dies too. |
| F | 9 | 100% | 9 of 9 | Close one glycine exit (Gly1, glycine export or glycine exchange) and one propanol exit (Adh on propanal, propanol transport or propanol exchange). |
| B | 1 | 10% | 1 of 1 | Block pyruvate decarboxylase and the maintenance reaction. |

### 9.1.2 plus T: 50 minimal sets

36 of the 50 sets also work on 9.1.2 alone. The 14 that need T are:
- **C:** removing Hom6-NADH (r_0546) on its own.
- **D:** blocking glucose-6-phosphate dehydrogenase (r_0466) or 6-phosphogluconolactonase (r_0091) on its own, plus 8 pentose phosphate pathway pairs that also close 6-phosphogluconate export.
- **F:** closing a glycine exit together with blocking Pdc on 2-oxobutanoate (r_4651).

### GPR route

A reaction is on the GPR route if making its GPR require GPD1 or GPD2 kills the double knockout.

| Background | Reactions | Essential for the wild type (trivial) | The rest |
|---|---|---|---|
| 9.1.2 | 257 | 254 | The 3 ethanol single changes |
| 9.1.2 plus T | 263 | 257 | r_0091, r_0466, r_0546 and the 3 ethanol single changes |

## Files

- **`tables/catalogue_base.tsv`, `tables/catalogue_T.tsv`:** every minimal set, with growth values, categories, genes and equations.
- **`tables/gpr_route_base.tsv`, `tables/gpr_route_T.tsv`:** the GPR route.
- **`scripts/`:**
  - `pairScreen3.m` runs the screen, `annotate3.m` annotates the hits, and `catalogue.py` writes the lists below.
  - The scripts expect the scratch set-up named in `initGpd.m`: RAVEN 3.0.0b3, Gurobi, and a worktree at PR #438 head 0ddd0a2.
  - Before running anything, run `baseline.m` once to cache the 9.1.2 model.

## Full lists
### On yeast-GEM 9.1.2

106 minimal change sets: 3 single changes and 103 pairs.

| Family | Sets | Wild type, anaerobic | Aerobic gpd1 gpd2 viable |
|---|---|---|---|
| A: Stop ethanol formation | 3 | 39% | 3 of 3 |
| C: Remove Hom6-NADH (r_0546) | 24 | 95–99% | 24 of 24 |
| D: Block the pentose phosphate pathway | 60 | 59–84% | 46 of 60 |
| E: Stop NADPH, NADP+ or DHAP entering the ER-membrane and lipid-particle compartments | 9 | 100% | 0 of 9 |
| F: Close a glycine sink and a propanol sink | 9 | 100% | 9 of 9 |
| B: Other | 1 | 10% | 1 of 1 |

#### A: Stop ethanol formation (3)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_1761 block: ethanol exchange (exchange; no gene) | – | 39% | 100% | 100% |
| r_1762 forbid forward: ethanol transport (transport; no gene) | – | 39% | 100% | 100% |
| r_2115 block: alcohol dehydrogenase, (acetaldehyde to ethanol) (enzyme; YBR145W or YOL086C) | – | 39% | 100% | 100% |

#### C: Remove Hom6-NADH (r_0546) (24)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_0441 block: FMN reductase (enzyme; YLR011W) | r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4657 forbid forward: 1-propyl alcohol transport, cytosol (transport; no gene) | 99% | 100% | 100% |
| r_0119 block: acyl carrier protein synthase (enzyme; YPL148C) | r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | 99% | 100% | 100% |
| r_0334 block: dephospho-CoA kinase (enzyme; YDR196C) | r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | 99% | 100% | 100% |
| r_0452 forbid reverse: fumarase, cytoplasmic (enzyme; YPL262W) | r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_0658 block: isocitrate dehydrogenase (NAD+) (enzyme; YNL037C and YOR136W) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_1000 forbid forward: fumarate reductase (FMN) (enzyme; YEL047C or YJR051W) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_1642 forbid reverse: adenosine 3',5'-bisphosphate transport (transport; YPR011C) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_1700 forbid forward: coenzyme A transport (transport; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_1997 block: panthetheine-phosphate adenylyltransferase (enzyme; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_2098 forbid forward: water diffusion (transport; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4570 forbid reverse: phosphoglycerate dehydrogenase (enzyme; YIL074C or YER081W) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4571 forbid forward: seed:rxn00681 (enzyme; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4608 block: propionyl-CoA transport (transport; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4652 block: aldehyde dehydrogenase (1-propanol, NAD) (enzyme; YBR145W or YDL168W or YOL086C) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4659 block: propanol exchange (exchange; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4678 forbid reverse: aldehyde dehydrogenase (enzyme; YMR170C or YMR169C or YOR374W) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4679 forbid reverse: short-chain-fatty-acid-CoA ligase (propionate) (enzyme; YOR317W or YER015W or YIL009W or YMR246W) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4681 forbid reverse: propionyl-CoA transport, mitochondrial (transport; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4686 forbid forward: propionate transport, cytosol (transport; no gene) | 99% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_0713 forbid reverse: malate dehydrogenase (enzyme; YKL085W) | 98% | 100% | 100% |
| r_0032 block: 3',5'-bisphosphate nucleotidase (enzyme; YOL064C) | r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | 96% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4783 forbid forward: oxaloacetate/sulphate antiport, mitochondrial (transport; YKL120W) | 95% | 100% | 100% |
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | r_4784 forbid reverse: malate/sulphate antiport, mitochondrial (transport; YKL120W) | 95% | 100% | 100% |

#### D: Block the pentose phosphate pathway (60)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_0119 block: acyl carrier protein synthase (enzyme; YPL148C) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_0334 block: dephospho-CoA kinase (enzyme; YDR196C) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_0441 block: FMN reductase (enzyme; YLR011W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_0452 forbid reverse: fumarase, cytoplasmic (enzyme; YPL262W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1000 forbid forward: fumarate reductase (FMN) (enzyme; YEL047C or YJR051W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1642 forbid reverse: adenosine 3',5'-bisphosphate transport (transport; YPR011C) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1700 forbid forward: coenzyme A transport (transport; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1997 block: panthetheine-phosphate adenylyltransferase (enzyme; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_2098 forbid forward: water diffusion (transport; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4570 forbid reverse: phosphoglycerate dehydrogenase (enzyme; YIL074C or YER081W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4571 forbid forward: seed:rxn00681 (enzyme; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4608 block: propionyl-CoA transport (transport; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4678 forbid reverse: aldehyde dehydrogenase (enzyme; YMR170C or YMR169C or YOR374W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4679 forbid reverse: short-chain-fatty-acid-CoA ligase (propionate) (enzyme; YOR317W or YER015W or YIL009W or YMR246W) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4681 forbid reverse: propionyl-CoA transport, mitochondrial (transport; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4686 forbid forward: propionate transport, cytosol (transport; no gene) | 84% | 100% | 100% |
| r_0441 block: FMN reductase (enzyme; YLR011W) | r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1000 forbid forward: fumarate reductase (FMN) (enzyme; YEL047C or YJR051W) | 84% | 100% | 100% |
| r_0119 block: acyl carrier protein synthase (enzyme; YPL148C) | r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | 84% | 100% | 100% |
| r_0334 block: dephospho-CoA kinase (enzyme; YDR196C) | r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | 84% | 100% | 100% |
| r_0452 forbid reverse: fumarase, cytoplasmic (enzyme; YPL262W) | r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1642 forbid reverse: adenosine 3',5'-bisphosphate transport (transport; YPR011C) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1700 forbid forward: coenzyme A transport (transport; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1997 block: panthetheine-phosphate adenylyltransferase (enzyme; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_2098 forbid forward: water diffusion (transport; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4570 forbid reverse: phosphoglycerate dehydrogenase (enzyme; YIL074C or YER081W) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4571 forbid forward: seed:rxn00681 (enzyme; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4608 block: propionyl-CoA transport (transport; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4678 forbid reverse: aldehyde dehydrogenase (enzyme; YMR170C or YMR169C or YOR374W) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4679 forbid reverse: short-chain-fatty-acid-CoA ligase (propionate) (enzyme; YOR317W or YER015W or YIL009W or YMR246W) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4681 forbid reverse: propionyl-CoA transport, mitochondrial (transport; no gene) | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4686 forbid forward: propionate transport, cytosol (transport; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_0713 forbid reverse: malate dehydrogenase (enzyme; YKL085W) | 82% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_0713 forbid reverse: malate dehydrogenase (enzyme; YKL085W) | 82% | 100% | 100% |
| r_0032 block: 3',5'-bisphosphate nucleotidase (enzyme; YOL064C) | r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | 81% | 100% | 100% |
| r_0032 block: 3',5'-bisphosphate nucleotidase (enzyme; YOL064C) | r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | 81% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4783 forbid forward: oxaloacetate/sulphate antiport, mitochondrial (transport; YKL120W) | 79% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_4784 forbid reverse: malate/sulphate antiport, mitochondrial (transport; YKL120W) | 79% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4783 forbid forward: oxaloacetate/sulphate antiport, mitochondrial (transport; YKL120W) | 79% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_4784 forbid reverse: malate/sulphate antiport, mitochondrial (transport; YKL120W) | 79% | 100% | 100% |
| r_1050 forbid forward: transketolase 2 (enzyme; YBR117C or YPR074C) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 68% | 100% | -0% |
| r_1050 forbid forward: transketolase 2 (enzyme; YBR117C or YPR074C) | r_2100 forbid forward: water exchange (exchange; no gene) | 68% | 100% | -0% |
| r_0984 forbid forward: ribulose 5-phosphate 3-epimerase (enzyme; YJL121C) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_0984 forbid forward: ribulose 5-phosphate 3-epimerase (enzyme; YJL121C) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_1048 forbid forward: transaldolase (enzyme; YGR043C or YLR354C) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_1048 forbid forward: transaldolase (enzyme; YGR043C or YLR354C) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_1049 forbid forward: transketolase 1 (enzyme; YBR117C or YPR074C) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_1049 forbid forward: transketolase 1 (enzyme; YBR117C or YPR074C) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_0889 block: phosphogluconate dehydrogenase (enzyme; YGR256W or YHR183W) | r_1277 forbid reverse: water diffusion (transport; YLL052C or YPR192W) | 67% | 100% | -0% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_0889 block: phosphogluconate dehydrogenase (enzyme; YGR256W or YHR183W) | r_2100 forbid forward: water exchange (exchange; no gene) | 67% | 100% | -0% |
| r_0984 forbid forward: ribulose 5-phosphate 3-epimerase (enzyme; YJL121C) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 60% | 100% | 100% |
| r_1048 forbid forward: transaldolase (enzyme; YGR043C or YLR354C) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 59% | 100% | 100% |
| r_1049 forbid forward: transketolase 1 (enzyme; YBR117C or YPR074C) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 59% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 59% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 59% | 100% | 100% |
| r_0889 block: phosphogluconate dehydrogenase (enzyme; YGR256W or YHR183W) | r_1832 forbid forward: H+ exchange (exchange; no gene) | 59% | 100% | 100% |

#### E: Stop NADPH, NADP+ or DHAP entering the ER-membrane and lipid-particle compartments (9)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_3529 forbid forward: NADPH transport, cytoplasm-ER membrane (transport; no gene) | r_3582 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3529 forbid forward: NADPH transport, cytoplasm-ER membrane (transport; no gene) | r_3583 forbid forward: NADPH transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3529 forbid forward: NADPH transport, cytoplasm-ER membrane (transport; no gene) | r_3584 forbid reverse: NADP(+) transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3530 forbid reverse: NADP(+) transport, cytoplasm-ER membrane (transport; no gene) | r_3582 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3530 forbid reverse: NADP(+) transport, cytoplasm-ER membrane (transport; no gene) | r_3583 forbid forward: NADPH transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3530 forbid reverse: NADP(+) transport, cytoplasm-ER membrane (transport; no gene) | r_3584 forbid reverse: NADP(+) transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3535 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-ER membrane (transport; no gene) | r_3582 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3535 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-ER membrane (transport; no gene) | r_3583 forbid forward: NADPH transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |
| r_3535 forbid forward: dihydroxyacetone phosphate transport, cytoplasm-ER membrane (transport; no gene) | r_3584 forbid reverse: NADP(+) transport, cytoplasm-lipid particle (transport; no gene) | 100% | 100% | -0% |

#### F: Close a glycine sink and a propanol sink (9)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_1040 block: threonine aldolase (enzyme; YEL046C) | r_4657 forbid forward: 1-propyl alcohol transport, cytosol (transport; no gene) | 100% | 100% | 100% |
| r_1040 block: threonine aldolase (enzyme; YEL046C) | r_4659 block: propanol exchange (exchange; no gene) | 100% | 100% | 100% |
| r_1040 block: threonine aldolase (enzyme; YEL046C) | r_4652 block: aldehyde dehydrogenase (1-propanol, NAD) (enzyme; YBR145W or YDL168W or YOL086C) | 100% | 100% | 100% |
| r_1810 block: L-glycine exchange (exchange; no gene) | r_4652 block: aldehyde dehydrogenase (1-propanol, NAD) (enzyme; YBR145W or YDL168W or YOL086C) | 100% | 100% | 100% |
| r_1810 block: L-glycine exchange (exchange; no gene) | r_4657 forbid forward: 1-propyl alcohol transport, cytosol (transport; no gene) | 100% | 100% | 100% |
| r_1810 block: L-glycine exchange (exchange; no gene) | r_4659 block: propanol exchange (exchange; no gene) | 100% | 100% | 100% |
| r_1173 forbid reverse: glycine transport (transport; YCL025C or YKR039W or YOL020W or YOR348C or YPL265W) | r_4657 forbid forward: 1-propyl alcohol transport, cytosol (transport; no gene) | 100% | 100% | 100% |
| r_1173 forbid reverse: glycine transport (transport; YCL025C or YKR039W or YOL020W or YOR348C or YPL265W) | r_4659 block: propanol exchange (exchange; no gene) | 100% | 100% | 100% |
| r_1173 forbid reverse: glycine transport (transport; YCL025C or YKR039W or YOL020W or YOR348C or YPL265W) | r_4652 block: aldehyde dehydrogenase (1-propanol, NAD) (enzyme; YBR145W or YDL168W or YOL086C) | 100% | 100% | 100% |

#### B: Other (1)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_0959 block: pyruvate decarboxylase (enzyme; YGR087C or YLR044C or YLR134W) | r_4046 block: non-growth associated maintenance reaction (lipid/pseudo formalism; no gene) | 10% | 100% | 100% |

**GPR route (yeast-GEM 9.1.2).** 257 reactions kill gpd1 gpd2 if their GPR is made to require GPD1 or GPD2; 254 of them are essential for the wild type, so the result is trivial. The rest: r_1761 (ethanol exchange), r_1762 (ethanol transport), r_2115 (alcohol dehydrogenase, (acetaldehyde to ethanol)).

### On 9.1.2 plus the thermodynamic class curation T

50 minimal change sets; 36 of them also work on 9.1.2 alone and are listed above. The 14 below work only once T is applied.

| Family | Sets | Wild type, anaerobic | Aerobic gpd1 gpd2 viable |
|---|---|---|---|
| C: Remove Hom6-NADH (r_0546) | 1 | 99% | 1 of 1 |
| D: Block the pentose phosphate pathway | 10 | 84–86% | 10 of 10 |
| F: Close a glycine sink and a propanol sink | 3 | 100% | 3 of 3 |

#### C: Remove Hom6-NADH (r_0546) (1)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_0546 block: homoserine dehydrogenase (NADH) (enzyme; YJR139C) | – | 99% | 100% | 100% |

#### D: Block the pentose phosphate pathway (10)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_0984 forbid forward: ribulose 5-phosphate 3-epimerase (enzyme; YJL121C) | r_4458 forbid reverse: 6-Phospho-D-gluconate transport in/out via proton symport (transport; no gene) | 86% | 100% | 100% |
| r_0984 forbid forward: ribulose 5-phosphate 3-epimerase (enzyme; YJL121C) | r_4538 block: 6-phospho-D-gluconate exchange (exchange; no gene) | 86% | 100% | 100% |
| r_1048 forbid forward: transaldolase (enzyme; YGR043C or YLR354C) | r_4458 forbid reverse: 6-Phospho-D-gluconate transport in/out via proton symport (transport; no gene) | 84% | 100% | 100% |
| r_1048 forbid forward: transaldolase (enzyme; YGR043C or YLR354C) | r_4538 block: 6-phospho-D-gluconate exchange (exchange; no gene) | 84% | 100% | 100% |
| r_1049 forbid forward: transketolase 1 (enzyme; YBR117C or YPR074C) | r_4458 forbid reverse: 6-Phospho-D-gluconate transport in/out via proton symport (transport; no gene) | 84% | 100% | 100% |
| r_1049 forbid forward: transketolase 1 (enzyme; YBR117C or YPR074C) | r_4538 block: 6-phospho-D-gluconate exchange (exchange; no gene) | 84% | 100% | 100% |
| r_0091 block: 6-phosphogluconolactonase (enzyme; YGR248W or YHR163W) | – | 84% | 100% | 100% |
| r_0466 block: glucose 6-phosphate dehydrogenase (enzyme; YNL241C) | – | 84% | 100% | 100% |
| r_0889 block: phosphogluconate dehydrogenase (enzyme; YGR256W or YHR183W) | r_4458 forbid reverse: 6-Phospho-D-gluconate transport in/out via proton symport (transport; no gene) | 84% | 100% | 100% |
| r_0889 block: phosphogluconate dehydrogenase (enzyme; YGR256W or YHR183W) | r_4538 block: 6-phospho-D-gluconate exchange (exchange; no gene) | 84% | 100% | 100% |

#### F: Close a glycine sink and a propanol sink (3)

| Change 1 | Change 2 | Wild type, anaerobic | gpd2 | Aerobic gpd1 gpd2 |
|---|---|---|---|---|
| r_1040 block: threonine aldolase (enzyme; YEL046C) | r_4651 block: pyruvate decarboxylase (aldedyde-forming) (enzyme; YGR087C or YLR044C or YLR134W) | 100% | 100% | 100% |
| r_1810 block: L-glycine exchange (exchange; no gene) | r_4651 block: pyruvate decarboxylase (aldedyde-forming) (enzyme; YGR087C or YLR044C or YLR134W) | 100% | 100% | 100% |
| r_1173 forbid reverse: glycine transport (transport; YCL025C or YKR039W or YOL020W or YOR348C or YPL265W) | r_4651 block: pyruvate decarboxylase (aldedyde-forming) (enzyme; YGR087C or YLR044C or YLR134W) | 100% | 100% | 100% |

**GPR route (9.1.2 plus the thermodynamic class curation T).** 263 reactions kill gpd1 gpd2 if their GPR is made to require GPD1 or GPD2; 257 of them are essential for the wild type, so the result is trivial. The rest: r_0091 (6-phosphogluconolactonase), r_0466 (glucose 6-phosphate dehydrogenase), r_0546 (homoserine dehydrogenase (NADH)), r_1761 (ethanol exchange), r_1762 (ethanol transport), r_2115 (alcohol dehydrogenase, (acetaldehyde to ethanol)).

