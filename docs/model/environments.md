# Environments

<!-- docs-site: concept-page -->

An environment is a YAML file in `data/conditions` that changes the medium and a few reactions of the model. `applyEnvironment` (MATLAB) and `yeastgem.conditions.apply` (Python) read the same files, so both languages apply identical constraints.

| Environment | Effect |
| --- | --- |
| `minimal_Y6` | Defined minimal medium with ammonium, glucose (uptake limited to 1 mmol/gDW/h), oxygen, phosphate, sulphate and trace elements. It closes the uptake of all other exchange reactions, and blocks bicarbonate and the lipid backbone and chain exchanges. It is the canonical medium that `saveYeastYaml` applies. |
| `anaerobic` | Blocks oxygen uptake, opens the uptake of sterols, fatty acids, nicotinate, pantothenate and thiamine, blocks MDH2 and IDP2, and changes the amino acid ratio and the biomass cofactors (heme a is removed, and an FADH2 term is added to the biomass reaction) |
| `nitrogen_limitation` | Enables glutamate synthase (`r_0472`) and two reactions of the glycine cleavage system (`r_0501`, `r_0507`) |
| `glycine_nitrogen` | Enables the three reactions of the glycine cleavage system for growth on glycine as the nitrogen source |
| `carnitine` | Opens the carnitine O-acetyltransferase reaction (`r_0252`) and the carnitine exchange (`r_1545`) |

Each file starts with a comment that cites the literature for its settings. The steps that a file can contain are applied in a fixed order: amino acid ratio, reset of exchange reactions, cofactor pseudoreaction, biomass stoichiometry, then bounds. An invalid value or an identifier that is not in the model raises an error before the model changes.

[Simulating growth](../guide/simulating-growth.md) shows an environment in use.
