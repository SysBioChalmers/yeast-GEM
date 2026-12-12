## Anaerobic flux predictions

### Intracellular fluxes

The glucose uptake rate is fixed to the rate of each experiment and the fluxes are predicted with parsimonious flux balance analysis. A flux is expressed as 100 · v / v(glucose), so a flux of 20 is a fifth of the glucose uptake. The typical prediction is 1.05 times the measured flux, in either direction, and 73 of the 90 measurements are within a factor of two.

![Predicted and measured anaerobic fluxes](anaerobic_flux_predictions.png)

The largest fold errors:

| Reaction | Measured | Predicted | Fold error |
| --- | ---: | ---: | ---: |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 5.486 | 1.156 | 4.746 |
| r_1049 transketolase 1 | 1 | 2.907 | 2.907 |
| r_0917 phosphoserine phosphatase (L-serine) | 0.5189 | 1.43 | 2.756 |
| r_2034 pyruvate transport | 8 | 3.333 | 2.400 |
| r_2034 pyruvate transport | 1.483 | 3.429 | 2.313 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2.4 | 1.163 | 2.063 |
| r_0984 ribulose 5-phosphate 3-epimerase | 2.817 | 5.436 | 1.930 |
| r_1049 transketolase 1 | 5.6 | 3.01 | 1.860 |
| r_0466 glucose 6-phosphate dehydrogenase | 5.041 | 8.985 | 1.782 |
| r_0713 malate dehydrogenase | 0.6672 | 1.188 | 1.781 |
| r_0173 aldehyde dehydrogenase (acetaldehyde, NADP) | 2 | 1.123 | 1.780 |
| r_0466 glucose 6-phosphate dehydrogenase | 5 | 8.734 | 1.747 |
| r_0300 citrate synthase | 3 | 1.795 | 1.671 |
| r_0982 ribose-5-phosphate isomerase | 2.224 | 3.546 | 1.594 |
| r_2056 succinate exchange | 0.45 | 0.2948 | 1.526 |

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

At the measured glucose uptake rate the model predicts the exchange rates of growth and of the fermentation products. The mean relative error is 6.5%, and 75% of the predictions are within the standard deviation of the measurement. The flux of ammonium uptake is 1.07 times the flux of the plasma membrane ATPase, against a measured ratio close to 1.

![Predicted and measured anaerobic product rates](anaerobic_products.png)

| Product | Measured (mmol/gDW/h) | Predicted | Within the error |
| --- | ---: | ---: | --- |
| glycerol | 4.5 ± 0.4 | 4.35 | yes |
| ethanol | 31 ± 2 | 35.7 | no |
| carbon dioxide | 38 ± 10 | 38.8 | yes |
| biomass pseudoreaction | 0.36 ± 0.02 | 0.379 | yes |
