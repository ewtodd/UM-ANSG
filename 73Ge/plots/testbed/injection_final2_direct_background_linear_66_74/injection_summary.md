# Injection (closure) test — final2_direct_background_linear_66_74

Bias is `mu_fit - E_inj` in eV; SE is the standard error of the mean over valid trials. Pull is `(mu_fit - E_inj) / sigma_fit`; its RMS should be ~1 if the fit errors are correct.

## Aggregate

| Pair | Shape | Method | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr(jitter, residual) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 220 | 19.59 | 2.49 | 0.558 | 1.186 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 185 | 42.39 | 3.94 | 1.014 | 1.577 | 15.9 | 100.0 | 0.0 | 0.000 |

## Per injection energy

| Pair | Shape | Method | E_inj [keV] | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 68.700 | 20 | 18.73 | 6.93 | 0.524 | 1.013 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.710 | 20 | 20.79 | 8.10 | 0.586 | 1.153 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.720 | 20 | 16.77 | 10.45 | 0.483 | 1.361 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.730 | 20 | 28.81 | 9.43 | 0.813 | 1.424 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.740 | 20 | 19.94 | 7.65 | 0.569 | 1.106 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.750 | 20 | 18.70 | 8.11 | 0.533 | 1.129 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.760 | 20 | 26.80 | 8.44 | 0.767 | 1.317 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.770 | 20 | 22.71 | 6.18 | 0.641 | 0.998 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.780 | 20 | 9.02 | 7.64 | 0.266 | 0.998 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.790 | 20 | 18.69 | 9.04 | 0.533 | 1.233 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.800 | 20 | 14.57 | 9.35 | 0.424 | 1.225 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.700 | 19 | 48.20 | 8.66 | 1.097 | 1.376 | 5.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.710 | 19 | 39.24 | 11.20 | 0.969 | 1.395 | 5.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.720 | 16 | 47.18 | 14.71 | 1.050 | 1.655 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.730 | 17 | 31.97 | 19.41 | 0.799 | 1.903 | 15.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.740 | 16 | 61.38 | 8.32 | 1.473 | 1.654 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.750 | 17 | 45.88 | 10.71 | 1.073 | 1.421 | 15.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.760 | 15 | 38.74 | 16.72 | 1.007 | 1.753 | 25.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.770 | 16 | 17.66 | 16.80 | 0.445 | 1.487 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.780 | 15 | 41.39 | 9.32 | 0.993 | 1.302 | 25.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.790 | 16 | 57.18 | 10.36 | 1.341 | 1.692 | 20.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.800 | 19 | 37.97 | 13.64 | 0.920 | 1.638 | 5.0 | 100.0 | 0.0 | 0.000 |

## Interpretation


### model / direct

![bias vs energy](bias_vs_energy_model_direct.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 19.61 +/- 2.43 eV | -43.7863 +/- 77.5491 | 0.428 | 0.440 | energy-independent shift: correct and propagate |

### model / direct_free_tail

![bias vs energy](bias_vs_energy_model_direct_free_tail.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 46.54 +/- 3.43 eV | -29.0074 +/- 103.9266 | 0.914 | 1.007 | energy-independent shift: correct and propagate |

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
