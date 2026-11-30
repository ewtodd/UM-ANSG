# Injection (closure) test — final2_direct_background_quadratic

Bias is `mu_fit - E_inj` in eV; SE is the standard error of the mean over valid trials. Pull is `(mu_fit - E_inj) / sigma_fit`; its RMS should be ~1 if the fit errors are correct.

## Aggregate

| Pair | Shape | Method | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr(jitter, residual) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 220 | 4.03 | 2.78 | 0.109 | 1.111 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |

## Per injection energy

| Pair | Shape | Method | E_inj [keV] | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No shield 5% (01/15) | model | direct | 68.700 | 20 | 12.09 | 10.45 | 0.337 | 1.331 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.710 | 20 | 5.96 | 7.68 | 0.161 | 0.893 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.720 | 20 | -3.81 | 9.98 | -0.087 | 1.152 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.730 | 20 | 6.36 | 8.74 | 0.163 | 1.056 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.740 | 20 | 1.20 | 8.55 | 0.032 | 1.002 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.750 | 20 | 1.07 | 8.92 | 0.025 | 1.059 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.760 | 20 | 13.71 | 9.97 | 0.366 | 1.231 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.770 | 20 | 0.40 | 12.95 | 0.029 | 1.505 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.780 | 20 | -0.35 | 11.07 | -0.011 | 1.269 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.790 | 20 | 2.81 | 7.01 | 0.056 | 0.800 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct | 68.800 | 20 | 4.87 | 5.24 | 0.131 | 0.637 | 0.0 | 100.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.700 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.710 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.720 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.730 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.740 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.750 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.760 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.770 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.780 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.790 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |
| No shield 5% (01/15) | model | direct_free_tail | 68.800 | 0 | 0.00 | 0.00 | 0.000 | 0.000 | 100.0 | 0.0 | 0.0 | 0.000 |

## Interpretation


### model / direct

![bias vs energy](bias_vs_energy_model_direct.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| No shield 5% (01/15) | 4.21 +/- 2.53 eV | -16.2242 +/- 72.5967 | 0.279 | 0.305 | zero-consistent |

### model / direct_free_tail

![bias vs energy](bias_vs_energy_model_direct_free_tail.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|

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
