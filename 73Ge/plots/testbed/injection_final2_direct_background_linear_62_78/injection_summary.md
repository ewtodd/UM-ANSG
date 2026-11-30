# Injection (closure) test — final2_direct_background_linear_62_78

Bias is `mu_fit - E_inj` in eV; SE is the standard error of the mean over valid trials. Pull is `(mu_fit - E_inj) / sigma_fit`; its RMS should be ~1 if the fit errors are correct.

## Aggregate

| Pair | Shape | Method | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr(jitter, residual) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 220 | 3.12 | 2.73 | 0.086 | 1.095 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 137 | 34.66 | 3.74 | 0.765 | 1.226 | 37.7 | 100.0 | 0.0 | 0.000 |

## Per injection energy

| Pair | Shape | Method | E_inj [keV] | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 68.700 | 20 | 10.83 | 7.92 | 0.297 | 0.979 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.710 | 20 | 5.09 | 8.45 | 0.143 | 0.989 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.720 | 20 | -16.98 | 10.97 | -0.445 | 1.359 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.730 | 20 | -0.05 | 7.70 | 0.002 | 0.897 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.740 | 20 | 7.72 | 9.12 | 0.213 | 1.102 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.750 | 20 | -5.91 | 9.06 | -0.169 | 1.078 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.760 | 20 | -0.47 | 7.91 | -0.023 | 0.952 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.770 | 20 | 14.36 | 7.17 | 0.377 | 0.907 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.780 | 20 | 14.87 | 8.42 | 0.404 | 1.078 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.790 | 20 | 12.62 | 10.87 | 0.347 | 1.324 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.800 | 20 | -7.74 | 10.43 | -0.205 | 1.261 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.700 | 13 | 39.09 | 12.37 | 0.875 | 1.306 | 35.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.710 | 12 | 34.38 | 10.81 | 0.615 | 0.888 | 40.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.720 | 14 | 18.94 | 15.12 | 0.444 | 1.196 | 30.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.730 | 8 | 27.47 | 11.41 | 0.590 | 0.866 | 60.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.740 | 13 | 48.52 | 8.62 | 1.119 | 1.320 | 35.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.750 | 12 | 43.62 | 13.72 | 0.956 | 1.390 | 40.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.760 | 12 | 28.94 | 12.46 | 0.647 | 1.129 | 40.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.770 | 16 | 40.39 | 7.74 | 0.851 | 1.050 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.780 | 14 | 44.30 | 8.91 | 1.004 | 1.270 | 30.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.790 | 12 | 40.97 | 20.35 | 0.945 | 1.810 | 40.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.800 | 11 | 7.57 | 11.02 | 0.212 | 0.828 | 45.0 | 100.0 | 0.0 | 0.000 |

## Interpretation


### model / direct

![bias vs energy](bias_vs_energy_model_direct.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 4.37 +/- 2.61 eV | 41.4251 +/- 85.8375 | 1.200 | 1.308 | energy-independent shift: correct and propagate |

### model / direct_free_tail

![bias vs energy](bias_vs_energy_model_direct_free_tail.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 35.84 +/- 3.29 eV | -69.6521 +/- 111.0482 | 1.256 | 1.352 | energy-independent shift: correct and propagate |

### empirical / direct

![bias vs energy](bias_vs_energy_empirical_direct.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|

### empirical / direct_free_tail

![bias vs energy](bias_vs_energy_empirical_direct_free_tail.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|

## Pre-fixed interpretation

- Zero-consistent bias: unbiased; quote the bias uncertainty as the systematic.
- Significant energy-independent bias: correct and propagate.
- Energy-dependent bias (line slope > 2 sigma): stop and report; do not correct.
