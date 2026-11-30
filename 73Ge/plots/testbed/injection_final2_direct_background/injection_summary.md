# Injection (closure) test — final2_direct_background

Bias is `mu_fit - E_inj` in eV; SE is the standard error of the mean over valid trials. Pull is `(mu_fit - E_inj) / sigma_fit`; its RMS should be ~1 if the fit errors are correct.

## Aggregate

| Pair | Shape | Method | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr(jitter, residual) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 220 | 13.22 | 2.43 | 0.370 | 1.080 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 182 | 42.23 | 2.91 | 0.986 | 1.353 | 17.3 | 100.0 | 0.0 | 0.000 |

## Per injection energy

| Pair | Shape | Method | E_inj [keV] | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 68.700 | 20 | 11.68 | 9.16 | 0.352 | 1.188 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.710 | 20 | 4.05 | 7.32 | 0.121 | 0.902 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.720 | 20 | 17.97 | 6.95 | 0.498 | 0.987 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.730 | 20 | 22.09 | 7.12 | 0.608 | 1.079 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.740 | 20 | 7.66 | 9.77 | 0.198 | 1.207 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.750 | 20 | 31.65 | 7.54 | 0.871 | 1.262 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.760 | 20 | 9.24 | 8.47 | 0.270 | 1.074 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.770 | 20 | 27.07 | 8.94 | 0.747 | 1.343 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.780 | 20 | -0.59 | 7.71 | -0.015 | 0.949 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.790 | 20 | 3.34 | 7.41 | 0.091 | 0.929 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.800 | 20 | 11.31 | 6.16 | 0.334 | 0.835 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.700 | 18 | 42.87 | 10.54 | 0.966 | 1.297 | 10.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.710 | 16 | 30.41 | 7.63 | 0.698 | 0.982 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.720 | 17 | 44.05 | 8.86 | 1.034 | 1.375 | 15.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.730 | 14 | 53.77 | 10.05 | 1.301 | 1.565 | 30.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.740 | 17 | 37.07 | 10.72 | 0.823 | 1.293 | 15.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.750 | 14 | 62.21 | 10.71 | 1.417 | 1.669 | 30.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.760 | 16 | 41.33 | 10.73 | 1.021 | 1.427 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.770 | 16 | 60.42 | 10.96 | 1.441 | 1.820 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.780 | 18 | 31.15 | 9.52 | 0.731 | 1.194 | 10.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.790 | 18 | 33.57 | 8.50 | 0.800 | 1.151 | 10.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.800 | 18 | 35.08 | 6.48 | 0.800 | 1.018 | 10.0 | 100.0 | 0.0 | 0.000 |

## Interpretation


### model / direct

![bias vs energy](bias_vs_energy_model_direct.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 13.25 +/- 2.31 eV | -58.6609 +/- 70.2561 | 1.762 | 1.880 | energy-independent shift: correct and propagate |

### model / direct_free_tail

![bias vs energy](bias_vs_energy_model_direct_free_tail.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 40.72 +/- 2.75 eV | -49.4737 +/- 79.0583 | 1.355 | 1.462 | energy-independent shift: correct and propagate |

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
