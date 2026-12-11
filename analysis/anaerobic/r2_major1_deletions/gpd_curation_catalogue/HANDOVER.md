# Handover: making anaerobic gpd1 gpd2 lethal in yeast-GEM 9.1.2

Status on 2026-12-11. Branch `handover/gpd-dko-curation-2026-12-11`, based on `0ddd0a2`, the head of PR #438 (`fix/biomass-no-nadph`). That commit is the model analysed here.

## Where it stands

No structural curation makes the anaerobic gpd1 gpd2 double knockout lethal without contradicting known biology. An exhaustive screen of single changes and pairs found 106 minimal change sets on 9.1.2 and 49 on 9.1.2 plus the thermodynamic class curation T. A literature check found at least one contradicted change in every set.

The double knockout escapes through real biology at the wrong scale. Hom6 reduces aspartate semialdehyde with NADH. Threonine then leaves as n-propanol or as glycine plus acetaldehyde. Every step of this route is a real enzyme with the right cofactor and direction. But the model runs Hom6 at 16 times the wild-type flux and secretes 60–300 times the n-propanol that yeast makes. The real mutant dies with all of these genes present. That makes it a capacity problem, which blocks, reversibility, cofactors and GPRs cannot express.

Curation T and a handful of other changes are supported on their own. No single one and no pair makes the knockout lethal. All of them together have not been tested yet.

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

On 9.1.2 there is a second, smaller sink: a gene-less loop in which 2-oxoglutarate → 2-hydroxyglutarate → propionyl-CoA → propionate → propanal (r_4570, r_4571, r_4679 reversed, r_4678 reversed).

### 2. Thermodynamic class curation T (`classMods('T')`)

T makes 52 changes:
- 19 hydrolytic NAD(P)+ aldehyde dehydrogenases forward-only;
- 32 AMP-forming acyl-CoA ligases forward-only;
- gene-less r_4571 (seed:rxn00681) removed.

T on its own leaves the double knockout at 89%. T plus removing Hom6-NADH (set C1c) kills it. That combination is rejected, because Hom6 uses NADH (point 3).

Validation with the repository tests, from `compareValidation`:

| Set | Growth R² | Essentiality accuracy | TP/TN/FN/FP | Flux MFE | Exchange MRE | NH4/ATPase |
|---|---|---|---|---|---|---|
| 9.1.2 | 0.9014 | 0.9027 | 937/65/14/94 | 1.0618 | 0.0631 | 1.072 |
| T | 0.9008 | 0.9036 | 937/66/14/93 | 1.0628 | 0.0631 | 1.072 |
| C1 = r_0546 + r_4678 forward-only | 0.9113 | 0.9027 | 937/65/14/94 | 1.0678 | 0.0540 | 1.072 |
| C1c = r_0546 + T | 0.9106 | 0.9036 | 937/66/14/93 | 1.0672 | 0.0540 | 1.072 |

- **Essentiality:** with T, YGR277C (CAB4) becomes essential in all four conditions, which is correct.
- **C1c strain panel:** anaerobic double knockout 0; aerobic double knockout 0.854; gpp1 gpp2 0.74; acetaldehyde rescue 0.409.

### 3. Hom6 cofactor and the NADH/NADPH twin audit

- **Twin audit:** 25 reaction pairs differ only in NADH vs NADPH, 9 of them with the same gene. Only Hom6 (r_0546 / r_0547) affects the knockouts (`twins.m`, `twinEffect.m`, `results/twins.tsv`).
- **Hom6 uses both cofactors:** kcat 368 with NADH vs 521 with NADPH, and Km 7 µM vs 28 µM (UniProt P31116, citing Jacques et al. 2001, PMID 11341914). Removing r_0546 is therefore not supported.

### 4. gpp1 gpp2 (related, unsolved)

The model gpp1 gpp2 double knockout also grows anaerobically (0.89 of wild type with T). In reality it needs acetaldehyde (Påhlman et al. 2001).
- **Bypass:** a lipid futile cycle carries 2.46 mmol/gDW/h. It runs through ER Pah1 (r_2345) and Faa1/Faa4 (r_2202, r_2205), about 150 times the normal glycerolipid flux.
- **No structural fix:** on C1, 259 single changes make gpp1 gpp2 lethal, but every one also kills the wild type; the best keeps the wild type at 0.126 (`screenKO.m`, `results/screen_gpp12.log`).

### 5. Exhaustive screen (`CATALOGUE.md`)

- **Screens:** `pairScreen3('base' | 'T', nw, w)`.
  - Every change considered blocks a reaction or forbids one direction. Only changes that remove flux used by the current optimum can lower growth, so only those were tested.
  - On 9.1.2: 428 such changes, about 120,000 LPs, 619 lethal sets, 106 minimal.
  - On T: 425 such changes, 1015 lethal sets, 49 minimal (14 of them need T).

| Family | Sets (9.1.2 + need T) | Wild type, anaerobic | Aerobic double knockout grows |
|---|---|---|---|
| E: stop ethanol formation | 3 | 39% | 3 of 3 |
| H: remove Hom6-NADH (+ a partner on 9.1.2) | 24 + 1 | 95–99% | 25 of 25 |
| P: block the pentose phosphate pathway (+ partner) | 60 + 10 | 59–86% | 56 of 70 |
| L: cut NADPH/DHAP transport into ER membrane and lipid particles | 9 | 100% | 0 of 9 |
| G: close a glycine exit and a propanol exit | 9 + 3 | 100% | 12 of 12 |
| Other: Pdc block + maintenance block | 1 | 10% | 1 of 1 |

- **GPR route:** tying a reaction to GPD1 or GPD2 kills the knockout for 257 reactions on 9.1.2 (264 on T). For all but a few of them the wild type also needs the reaction, so the result is trivial.
- **Mechanism of family P:** without the oxidative PPP, NADPH comes from Ald6 (acetaldehyde → acetate). Every acetaldehyde that goes this way is one fewer that takes up NADH as ethanol, so the threonine route stops being a net NADH sink (`traceP.m`).

### 6. Literature check (`reports/Evidence for gpd1 gpd2 curations.md`)

| Family | Verdict |
|---|---|
| E | Contradicted: ethanol is the main fermentation product and leaves by diffusion. |
| H | Contradicted at the anchor: Hom6 uses NADH. 11 of its 24 partners are supported on their own. |
| P | Contradicted: zwf1Δ is viable, anaerobic oxidative PPP flux is measured, and the non-oxidative branch runs both ways. |
| L | Contradicted: the transports are bookkeeping, and the aerobic knockout grows. |
| G | Propanol side contradicted: n-propanol is a wild-type product of Pdc and Adh. |
| Other | Contradicted: Pdc is the gateway to fermentation. |
| T | Supported: aldehyde oxidation has ΔrG'° ≈ −55 kJ/mol, pyrophosphatase pulls the ligases forward, and r_4571 is known only in E. coli. |

Changes supported on their own:
- T;
- closing 6-phosphogluconate export (r_4458 / r_4538; weak support);
- blocking the mitochondrial CoA loop (r_0119, r_0334, r_1997);
- forbidding CoA export from peroxisomes (r_1700);
- forbidding malate export through Oac1 (r_4784);
- limiting the gene-less propionate transports (r_4608, r_4681, r_4686);
- making amino-acid/H+ symporters import-only.

**Symporter caveat:** the import-only symporter change is the change that #435 reverted. With it, 44 metabolites can no longer be secreted, among them pyruvate and 13 amino acids that yeast excretes. It is only defensible together with exporter reactions (Aqr1/Qdr2/Qdr3-type antiporters).

**Gaps:** two of the seven literature tracks were not completed:
- the gpd1 gpd2 phenotype benchmark together with families E and Other;
- Hom6 cofactor use together with threonine-pathway capacity and regulation.

Their verdicts rest on the other tracks and on basic facts. The notes behind the report are in `research_notes/`.

## Open decisions

1. **Export as a cap.** Does closing the export or exchange of a product yeast makes count as a cap at zero? The report treats it as one, but this has not been confirmed.
2. **Capacity.** Either document the double knockout as a known false positive, with its mechanism, or introduce enzyme-capacity constraints (for example kcat and abundance for the threonine-pathway enzymes). The second is a new kind of constraint under the no-cap rule.
3. **Symporters:** whether to revisit #435 by making the amino-acid/H+ symporters import-only and adding exporters.
4. **T on its own merits:** whether to adopt T and the other supported fixes regardless of the knockout. They barely change validation.

## Next steps

1. **Test the supported changes together** (T, symporters import-only with exporters, 6PG export closed, CoA and Oac1 fixes, propionate transports) against the full benchmark:
   - anaerobic gpd1 gpd2 below 10%;
   - aerobic gpd1 gpd2 viable;
   - acetaldehyde, acetoin and mhpF-plus-acetate rescues viable;
   - wild type at least 10%;
   - then `validate`.
2. **Test the corrections that were not screened:**
   - forbid r_4570 forward (yeast oxidises D-2-hydroxyglutarate with FAD-dependent Dld2/Dld3);
   - r_1000 with FRD1 only (Osm1 sits in the ER and mitochondria);
   - the unsupported GPRs of r_4679 (FAA1–4) and r_1642 (YPR011C);
   - r_0119 rewritten as the Pcd1 reaction or ACP transfer;
   - Dld3 (r_4755) in the cytosol. Test this one first, because it may open a new NADH escape.
3. **Finish the two incomplete literature tracks.**
4. **Upstream the RAVEN 3.0.0b3 fix to `code/modelTests/essentialGenes.m`** (see below).
5. **Experiment that would settle it:** measure n-propanol, glycine and threonine in gpd1Δ gpd2Δ after a shift to anaerobic conditions. No such data were found.

## Reproducing

The scripts expect a workspace folder, named in the environment variable `GPD_WS`, holding:
- `ygem912/`: a checkout of `0ddd0a2`, with one change in `code/modelTests/essentialGenes.m`. RAVEN 3.0.0b3 no longer accepts the third argument:
  ```
  -[genes, fluxes, originalGenes, details, grRatioMuts]=findGeneDeletions(model,'sgd','fba');
  +[genes, fluxes, originalGenes, details, grRatioMuts]=findGeneDeletions(model,'sgd');
  ```
- `raven_b3/`: RAVEN at tag `3.0.0b3`.
- `gpd/`: a copy of `scripts/`. All outputs are written here.

Gurobi 13.0.1 is expected at `C:/gurobi1301/win64/matlab`; edit `initGpd.m` otherwise. The runs used MATLAB R2026a. LPs are solved with Gurobi directly (`lpSetup`, `lpGrowth`, `lpPFBA`), using warm-started dual simplex at about 8 ms per LP.

1. `baseline` writes `m912aer.mat` and `m912an.mat` (aerobic and anaerobic 9.1.2).
2. **Screens:**
   - Run `pairScreen3(bg, nw, w)` for `w = 1..nw`, as separate MATLAB processes. This writes `pairs3/<bg>/w<w>.tsv`.
   - Then run `annotate3(bg)`, which writes `catalogue_<bg>.tsv` and `gpr_route_<bg>.tsv`.
   - Then `python catalogue.py <folder> <out.md>` writes the body of `CATALOGUE.md`. The header was written by hand.
3. **Candidates:**
   - `runClass('T')` and `runClass('C1c')` run `strainPanel` and `validate`.
   - `runCandidate('C1' | 'C1b' | 'C2' | 'C3')` and `runSet('Badh' | 'Bpdc' | 'Cadh' | 'Cpdc')` cover the early candidates.
   - `compareValidation({...})` prints the table above.
4. **Explainer page:** `python page_data.py <folder with catalogue_*.tsv> > page_data.json`, then replace `__DATA__` in `page_template.html`.

The only edits to the scripts since the runs: the workspace path is now read from `GPD_WS` in `initGpd.m`, `initGpdWs.m` and `prepModel.m`, instead of being hard-coded.

## Files

| Path | Contents |
|---|---|
| `CATALOGUE.md` | Every minimal change set, by family, with criteria and growth ratios |
| `tables/` | `catalogue_base.tsv`, `catalogue_T.tsv`, `gpr_route_base.tsv`, `gpr_route_T.tsv` |
| `reports/` | Literature verdict per family and per change |
| `research_notes/` | Cited notes behind the report: families G, H partners, L, P and T |
| `explainer/index.html` | Explainer page with the pathway map, verdicts and all tables |
| `results/screen_pairs2/`, `results/screen_pairs3/` | Raw screen output (first screen on T with wild type ≥ 90%; complete screens on 9.1.2 and T) |
| `results/validation/` | `validate` logs for 9.1.2, T, C1, C1b, C1c, C2, C3, Badh, Bpdc, Cadh, Cpdc. Set definitions are in `runCandidate.m`, `runSet.m` and `classMods.m`. |
| `results/twins.tsv`, `results/classify.log`, `results/screen_gpp12.log` | Twin audit, class listing, gpp1 gpp2 screen |

Scripts by purpose:

| Purpose | Scripts |
|---|---|
| Set-up and LP helpers | `initGpd`, `initGpdWs`, `baseline`, `prepModel`, `applyMods` (`'r_x'` blocks, `'r_x:fwd'` sets lb = 0, `'r_x:rev'` sets ub = 0), `classMods`, `lpSetup`, `lpGrowth`, `lpPFBA`, `koGrowth`, `completeY7`, `lpTime` |
| Complete screens | `pairScreen2` + `mergePairs` (T, wild type ≥ 90%), `pairScreen3` + `annotate3` (9.1.2 and T, wild type ≥ 10%), `catalogue.py` |
| Classes and audits | `classify`, `twins`, `twinEffect`, `testGpdGpp`, `screenKO` |
| Candidate checks | `strainPanel`, `validate`, `runClass`, `runSet`, `runCandidate`, `compareValidation`, `groupA`, `richTest`, `robust` |
| Tracing | `traceKO`, `traceP`, `traceWT`, `traceMets`, `chk` (families E and Other), `analyseSinks`, `showRxns`, `listRev` |
| Early exploration | `screenSingles`, `screenPairs` (stricter early thresholds), `testSets`, `autoChain`, `chainStep`, `capSweep` (flux caps, which are not allowed as curation) |
| Explainer page | `page_data.py`, `page_template.html` |

Known issues:
- The tracing part of `groupA.m` fails, because a variable named `full` shadows the function. Its aerobic results are valid.
- Early scripts use glucose uptake 19.1 and older thresholds.
