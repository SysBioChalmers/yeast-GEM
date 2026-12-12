# Environments

<!-- docs-site: concept-page -->

An environment is a YAML file in `data/conditions` that changes the medium and a few reactions of the model. `applyYeastCondition` (MATLAB) and `yeastgem.conditions.apply` (Python) read the same files, so both languages apply identical constraints.

| Environment | Effect |
| --- | --- |
| `minimal_Y6` | Defined minimal medium with ammonium, glucose, oxygen, phosphate, sulphate and trace elements. It is the canonical medium that `saveYeastYaml` applies. |
| `anaerobic` | Blocks oxygen uptake, opens sterol, fatty acid and vitamin uptake, blocks MDH2 and IDP2, and changes the amino acid ratio and the biomass cofactors |
| `nitrogen_limitation` | Enables glutamate synthase and the glycine cleavage system |
| `glycine_nitrogen` | Enables the glycine cleavage system for growth on glycine as the nitrogen source |
| `carnitine` | Opens the carnitine O-acetyltransferase reaction and the carnitine exchange |

Each file starts with a comment that cites the literature for its settings. The steps that a file can contain are applied in a fixed order: amino acid ratio, reset of exchange reactions, cofactor pseudoreaction, biomass stoichiometry, then bounds. An invalid value or an identifier that is not in the model raises an error before the model changes.

[Simulating growth](../guide/simulating-growth.md) shows an environment in use.
