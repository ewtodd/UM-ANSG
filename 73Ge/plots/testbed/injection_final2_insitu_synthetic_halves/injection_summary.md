# Injection (closure) test — final2_insitu_synthetic_halves

Bias is `mu_fit - E_inj` in eV; SE is the standard error of the mean over valid trials. Pull is `(mu_fit - E_inj) / sigma_fit`; its RMS should be ~1 if the fit errors are correct.

## Aggregate

| Pair | Shape | Method | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr(jitter, residual) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Cd 10% (01/13) | model | sim | 80 | 3.25 | 4.53 | 0.064 | 1.026 | 0.0 | 100.0 | 0.0 | -0.102 |
| Cd 10% (01/13) | model | sim_noesc | 80 | 5.92 | 4.52 | 0.131 | 1.038 | 0.0 | 100.0 | 0.0 | -0.103 |
| Cd 25% (01/13) | model | sim | 80 | -10.28 | 3.47 | -0.405 | 1.277 | 0.0 | 100.0 | 0.0 | 0.102 |
| Cd 25% (01/13) | model | sim_noesc | 80 | -8.13 | 3.46 | -0.320 | 1.252 | 0.0 | 100.0 | 0.0 | 0.103 |
| Cu 10% (01/13) | model | sim | 80 | 9.00 | 5.13 | 0.185 | 0.981 | 0.0 | 100.0 | 0.0 | 0.001 |
| Cu 10% (01/13) | model | sim_noesc | 80 | 12.50 | 5.12 | 0.259 | 0.998 | 0.0 | 100.0 | 0.0 | 0.002 |

## Per injection energy

| Pair | Shape | Method | E_inj [keV] | N | Bias [eV] | SE [eV] | Pull mean | Pull RMS | Fail % | Clean % | Rail % | corr |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Cd 10% (01/13) | model | sim | 68.750 | 80 | 3.25 | 4.53 | 0.064 | 1.026 | 0.0 | 100.0 | 0.0 | -0.102 |
| Cd 10% (01/13) | model | sim_noesc | 68.750 | 80 | 5.92 | 4.52 | 0.131 | 1.038 | 0.0 | 100.0 | 0.0 | -0.103 |
| Cd 25% (01/13) | model | sim | 68.750 | 80 | -10.28 | 3.47 | -0.405 | 1.277 | 0.0 | 100.0 | 0.0 | 0.102 |
| Cd 25% (01/13) | model | sim_noesc | 68.750 | 80 | -8.13 | 3.46 | -0.320 | 1.252 | 0.0 | 100.0 | 0.0 | 0.103 |
| Cu 10% (01/13) | model | sim | 68.750 | 80 | 9.00 | 5.13 | 0.185 | 0.981 | 0.0 | 100.0 | 0.0 | 0.001 |
| Cu 10% (01/13) | model | sim_noesc | 68.750 | 80 | 12.50 | 5.12 | 0.259 | 0.998 | 0.0 | 100.0 | 0.0 | 0.002 |

## Escape effect (fit without the escape lines minus with, paired by trial)

| Pair | Shape | E_inj [keV] | N | Mean [eV] | SE [eV] | RMS [eV] |
|---|---|---|---|---|---|---|
| Cd 10% (01/13) | model | 68.750 | 10 | 2.47 | 0.15 | 0.46 |
| Cd 25% (01/13) | model | 68.750 | 10 | 1.66 | 0.12 | 0.35 |
| Cu 10% (01/13) | model | 68.750 | 10 | 3.38 | 0.20 | 0.60 |

![escape bias by pair](escape_bias_by_pair.png)

## Interpretation


### model / sim

![bias vs energy](bias_vs_energy_model_sim.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| Cu 10% (01/13) | 9.00 +/- 5.13 eV | 0.0000 +/- 0.0000 | 0.000 | 0.000 | insufficient energy points |
| Cd 10% (01/13) | 3.25 +/- 4.53 eV | 0.0000 +/- 0.0000 | 0.000 | 0.000 | insufficient energy points |
| Cd 25% (01/13) | -10.28 +/- 3.47 eV | 0.0000 +/- 0.0000 | 0.000 | 0.000 | insufficient energy points |

### model / sim_noesc

![bias vs energy](bias_vs_energy_model_sim_noesc.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|
| Cu 10% (01/13) | 12.50 +/- 5.12 eV | 0.0000 +/- 6559852.6966 | 0.000 | 0.000 | insufficient energy points |
| Cd 10% (01/13) | 5.92 +/- 4.52 eV | 0.0000 +/- 0.0000 | 0.000 | 0.000 | insufficient energy points |
| Cd 25% (01/13) | -8.13 +/- 3.46 eV | 0.0000 +/- 0.0000 | 0.000 | 0.000 | insufficient energy points |

### empirical / sim

![bias vs energy](bias_vs_energy_empirical_sim.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|

### empirical / sim_noesc

![bias vs energy](bias_vs_energy_empirical_sim_noesc.png)

| Pair | Bias fit | Slope [eV/keV] | chi2/ndf (const) | chi2/ndf (line) | Classification |
|---|---|---|---|---|---|

## Pre-fixed interpretation

- Zero-consistent bias: unbiased; quote the bias uncertainty as the systematic.
- Significant energy-independent bias: correct and propagate.
- Energy-dependent bias (line slope > 2 sigma): stop and report; do not correct.
