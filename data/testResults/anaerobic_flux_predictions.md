## Anaerobic flux predictions

### Intracellular fluxes

The glucose uptake rate is fixed to the rate of each experiment and the fluxes are predicted with parsimonious flux balance analysis. A flux is expressed as 100 · v / v(glucose), so a flux of 20 is a fifth of the glucose uptake. The typical prediction is 1.06 times the measured flux, in either direction, and 73 of the 90 measurements are within a factor of two.

![Predicted and measured anaerobic fluxes](anaerobic_flux_predictions.png)

The largest fold errors:

| Reaction | Measured | Predicted | Fold error |
| --- | ---: | ---: | ---: |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 5.486 | 1.236 | 4.438 |
| r_0917 phosphoserine phosphatase (L-serine) | 0.5189 | 1.529 | 2.946 |
| r_2034 pyruvate transport | 1.483 | 3.681 | 2.483 |
| r_1049 transketolase 1 | 5.6 | 2.347 | 2.386 |
| r_2034 pyruvate transport | 8 | 3.553 | 2.252 |
| r_1049 transketolase 1 | 1 | 2.247 | 2.247 |
| r_0658 isocitrate dehydrogenase (NAD+) | 3 | 1.344 | 2.232 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2.4 | 1.246 | 1.926 |
| r_0713 malate dehydrogenase | 0.6672 | 1.267 | 1.900 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2 | 1.193 | 1.676 |
| r_0466 glucose 6-phosphate dehydrogenase | 11.4 | 7.06 | 1.615 |
| r_0502 glycine hydroxymethyltransferase | 0.5189 | 0.8218 | 1.584 |
| r_0300 citrate synthase | 3 | 1.917 | 1.565 |
| r_0984 ribulose 5-phosphate 3-epimerase | 2.817 | 4.084 | 1.450 |
| r_2056 succinate exchange | 0.45 | 0.312 | 1.442 |

Measurements without a comparable prediction (10):

| Reaction | Measured | Predicted | Reason |
| --- | ---: | ---: | --- |
| r_1634 acetate exchange | 0 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 4 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 0.3 | 0 | no flux predicted |
| r_1634 acetate exchange | 2.1 | 0 | no flux predicted |
| r_1040 threonine aldolase | 1.038 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 3.188 | 0 | no flux predicted |
| r_1634 acetate exchange | 2.298 | 0 | no flux predicted |
| r_0718 malic enzyme (NAD) | 1.334 | 0 | no flux predicted |
| r_0451 fumarase | 0.7413 | 0 | no flux predicted |
| r_0252 carnitine O-acetyltransferase | 2.224 | 0 | no flux predicted |

### Exchange rates of the products

At the measured glucose uptake rate the model predicts the exchange rates of growth and of the fermentation products. The mean relative error is 7.6%, and 50% of the predictions are within the standard deviation of the measurement. The flux of ammonium uptake is 1.07 times the flux of the plasma membrane ATPase, against a measured ratio close to 1.

![Predicted and measured anaerobic product rates](anaerobic_products.png)

| Product | Measured (mmol/gDW/h) | Predicted | Within the error |
| --- | ---: | ---: | --- |
| glycerol | 4.5 ± 0.4 | 4.67 | yes |
| ethanol | 31 ± 2 | 35.2 | no |
| carbon dioxide | 38 ± 10 | 37.9 | yes |
| biomass pseudoreaction | 0.36 ± 0.02 | 0.406 | no |
