## Anaerobic flux predictions

### Intracellular fluxes

The glucose uptake rate is fixed to the rate of each experiment and the fluxes are predicted with parsimonious flux balance analysis. A flux is expressed as 100 · v / v(glucose), so a flux of 20 is a fifth of the glucose uptake. The typical prediction is 1.06 times the measured flux, in either direction, and 72 of the 90 measurements are within a factor of two.

![Predicted and measured anaerobic fluxes](anaerobic_flux_predictions.png)

The largest fold errors:

| Reaction | Measured | Predicted | Fold error |
| --- | ---: | ---: | ---: |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 5.486 | 1.162 | 4.720 |
| r_0917 phosphoserine phosphatase (L-serine) | 0.5189 | 1.44 | 2.775 |
| r_1049 transketolase 1 | 5.6 | 2.204 | 2.541 |
| r_2034 pyruvate transport | 8 | 3.365 | 2.378 |
| r_2034 pyruvate transport | 1.483 | 3.461 | 2.335 |
| r_1049 transketolase 1 | 1 | 2.128 | 2.128 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2.4 | 1.17 | 2.052 |
| r_0713 malate dehydrogenase | 0.6672 | 1.192 | 1.786 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2 | 1.13 | 1.770 |
| r_0466 glucose 6-phosphate dehydrogenase | 11.4 | 6.63 | 1.719 |
| r_0300 citrate synthase | 3 | 1.816 | 1.652 |
| r_2056 succinate exchange | 0.45 | 0.2959 | 1.521 |
| r_0502 glycine hydroxymethyltransferase | 0.5189 | 0.7745 | 1.493 |
| r_2056 succinate exchange | 0.45 | 0.3049 | 1.476 |
| r_0491 glycerol-3-phosphate dehydrogenase (NAD) | 22.16 | 15.88 | 1.395 |

Measurements without a comparable prediction (11):

| Reaction | Measured | Predicted | Reason |
| --- | ---: | ---: | --- |
| r_1634 acetate exchange | 0 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 4 | 0 | no flux predicted |
| r_0658 isocitrate dehydrogenase (NAD+) | 3 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 0.3 | 0 | no flux predicted |
| r_1634 acetate exchange | 2.1 | 0 | no flux predicted |
| r_1040 threonine aldolase | 1.038 | 0 | no flux predicted |
| r_0113 acetyl-CoA synthetase | 3.188 | 0 | no flux predicted |
| r_1634 acetate exchange | 2.298 | 0 | no flux predicted |
| r_0451 fumarase | 0.7413 | 0 | no flux predicted |
| r_0658 isocitrate dehydrogenase (NAD+) | 1.705 | 0 | no flux predicted |
| r_0252 carnitine O-acetyltransferase | 2.224 | 0 | no flux predicted |

### Exchange rates of the products

At the measured glucose uptake rate the model predicts the exchange rates of growth and of the fermentation products. The mean relative error is 6.2%, and 50% of the predictions are within the standard deviation of the measurement. The flux of ammonium uptake is 1.07 times the flux of the plasma membrane ATPase, against a measured ratio close to 1.

![Predicted and measured anaerobic product rates](anaerobic_products.png)

| Product | Measured (mmol/gDW/h) | Predicted | Within the error |
| --- | ---: | ---: | --- |
| glycerol | 4.5 ± 0.4 | 4.38 | yes |
| ethanol | 31 ± 2 | 35.8 | no |
| carbon dioxide | 38 ± 10 | 38.4 | yes |
| biomass pseudoreaction | 0.36 ± 0.02 | 0.381 | no |
