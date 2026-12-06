Title: Free proton diffusion reactions between the cytosol and the other compartments

### Description of the issue

The model has eight reactions that move protons between the cytosol and another compartment
without cost, gene or thermodynamic constraint. #418 covers `r_2129` only; the other seven
are not covered by an open issue.

| Reaction | Name | Direction | Bounds |
|---|---|---|---|
| `r_1824` | H+ diffusion | H+[e] => H+[c] | 0 to 1000 |
| `r_1825` | H+ diffusion | H+[c] <=> H+[er] | -1000 to 1000 |
| `r_1826` | H+ diffusion | H+[c] <=> H+[g] | -1000 to 1000 |
| `r_1827` | H+ diffusion | H+[c] <=> H+[lp] | -1000 to 1000 |
| `r_1829` | H+ diffusion | H+[c] <=> H+[n] | -1000 to 1000 |
| `r_1830` | H+ diffusion | H+[c] <=> H+[p] | -1000 to 1000 |
| `r_1831` | H+ diffusion | H+[c] <=> H+[v] | -1000 to 1000 |
| `r_2129` | proton leak | H+[c] => H+[m] | 0 to 1000 |

`r_1824` imports protons into the cell without ATP. The reversible reactions let any
compartment exchange protons with the cytosol at no cost, so no proton gradient can be
maintained by a pump and then be used by a symporter or antiporter.

A reviewer of the anaerobic revision asked whether these reactions carry flux. In the
anaerobic simulation of Sjoberg et al. (pFBA, glucose uptake 23 mmol/gDW/h) and in flux
variability analysis they carry no flux, and blocking all eight leaves growth, glycerol,
ethanol and CO2 production, the fit to the 13C fluxes (mean relative error 0.30 and 0.31) and
the gene essentiality accuracy (0.9027) unchanged.

Blocking them is not neutral for the structure of the model. Reactions that can no longer
carry flux when all eight are blocked:

- aerobic: 10 (nucleoside diphosphatase in the Golgi, V-ATPase of the Golgi, GDP and
  GDP-mannose transport, UDP and UMP transport, phosphate transport, water diffusion);
- anaerobic: 154, mostly sphingolipid and ceramide synthesis and degradation.

These reactions have no other proton exit, so the diffusion reactions currently act as the
proton sink of compartments that have no proton pump or exchanger in the model. Blocking only
`r_1824` and `r_2129` leaves the number of reactions that can carry flux unchanged.

### Expected feature/value/output

Decide what the proton balance of these compartments should look like. Options:

- remove `r_1824` and `r_2129` (no consequence for any benchmark above) and keep the other six;
- replace the free reactions by proton pumps or exchangers with a cost, for the compartments that need a proton exit (for example the V-ATPase of the vacuole and Golgi, and the plasma membrane H+-ATPase for the cell);
- bound or close `r_2129` as proposed in #418.

Related: #418 (proton leak), #434 (proton symporters and antiporters are import-only).

### Additional information

Scripts: `analysis/anaerobic/r2_major3_protons/protonDiffusion.m` on the branch `handover/anaerobic-revision-2026-12-01`, run on yeast-GEM 9.1.2 with RAVEN 3.0.0-rc1.
