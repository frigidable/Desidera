# SBF10B — conditional synthetic calibration, 2026-12-08

**DIAGNOSTIC_NOT_ADOPTED / science HOLD.** This is an engineering experiment,
not calibrated BK5N error bars. The historical SBF05A GLS is unchanged.
SBF10A CI at 4f9f67f had one failed test (relative-only comparison of two
near-zero chi-square values, difference 9.209e-30 in Ubuntu/Python 3.12;
1496 passed, 53 skipped). Added an absolute 1e-12 tolerance to that comparison;
the revised CI is not yet known.

Eight independent real-mode sample covariance bins are drawn from a
two-variate Gaussian Wishart distribution by Bartlett decomposition. The
noise and transfer curves are artificial, not fitted to the observed BK5N
spectrum. Signal-dependent cross-channel covariance is included within a
bin; mask-induced bin correlations and upstream imaging are not. A common
fiducial covariance and a known-truth covariance policy are compared, with
fixed and free noise, signed and PSD estimates. Independent training,
calibration and test realizations are used, paired between policies on the
same truth. The known-truth error quantiles are oracle diagnostics, not
confidence intervals for unknown truth. Bias and RMSE are conditional on
successful fits; failed test draws count as noncoverage. PSD-boundary
frequency uses the stated scaled eigenvalue tolerance; not significance.

Pilot executed in an isolated environment using the exact estimator function
from 4f9f67f, NumPy 2.3.5 / SciPy 1.17.0, seed 100210, shrink=.1, 256 draws
per split, 7 truths, 56 rows. External result BK5N_SBF10B_synthetic_pilot.json
SHA256 c7cc5547a7540fa94e9ebca00123b108ed71a1c7126c941616439f21b5129578.
Signed test fits 7168/7168; constrained test failures 126/7168, calibration
failures 122/7168. Signed nominal 1-SD coverage across all parameters and
rows 0.535–0.762 (median .652); constrained boundary fraction .035–.777
(median .516), using all attempted tests. Some returned legacy constrained
solutions fail the stricter relative eigenvalue diagnostic (up to 2/256 in a
row); no repair or silent rejection was applied. The legacy solver must be
audited before use for calibrated inference. With zero true SBF, fiducial
covariance and fixed noise, constrained mean recovered gg/rr/gr are
.001098/.002881/.000657 nMgy (successful draws only); positive estimates
alone cannot establish detection.

Run full grid (121 distinct truths including one null; 968 rows):
```powershell
python scripts/benchmark_bk5n_sbf10b_calibration.py --draws 128 --output <new-output.json>
```
Or reproduce the pilot with --pilot --draws 256. No FITS needed. No
automatic adoption, no changes to the historical estimator or GUI, no
calibrated confidence level or rejection of population models. The next
experiment must use original SBF10A full evidence and image-level
signal-dependent draws; training covariance variability and the physical
optimizer's failures/feasibility need separate tests.

## Full-grid execution (synthetic only)

Executed locally with the same source (calibration module Git blob
0f433304c0907f8ab88450ed871dc3c0b783dc4c, verified against the committed file;
exact historical estimator function extracted from SBF05A), NumPy 2.3.5,
SciPy 1.17.0, seed 100210, shrink=.1, 128 draws per independent split.
Elapsed 63.93 s with one OpenBLAS thread. All 121 truths and 968 rows
completed; 123904 test fits and the same number of calibration fits were
attempted (paired configurations, not independent observations).
External receipt BK5N_SBF10B_synthetic_grid.json, 1291954 bytes,
SHA256 aa464b4e3dd1678c05236fd4e17d768a7a33d28154677d48b428bf4630cbeda2.

| Estimator | Test attempts | Test failures | Calibration failures |
| --- | ---: | ---: | ---: |
| Signed GLS | 61952 | 0 | 0 |
| PSD GLS | 61952 | 1006 | 1029 |

| PSD covariance policy | Noise fit | Failed test fits / 15488 | Median boundary fraction | Returned solutions failing stricter PSD diagnostic |
| --- | --- | ---: | ---: | ---: |
| Fiducial | Fixed | 479 | .515625 | 6 |
| Fiducial | Free | 24 | .515625 | 1 |
| Matched truth | Fixed | 478 | .5234375 | 3 |
| Matched truth | Free | 25 | .5234375 | 0 |

Failures count in the denominators; bias/RMSE use successful fits only.
The stricter PSD criterion is distinct from the historical optimizer's
scaled determinant acceptance criterion. Ten returned solutions fail it;
do not equate these with the 1006 exceptions. Signed nominal marginal
1-SD coverage ranges .421875–.7890625 (median .609375) over parameters
including noise nuisance when present. Known-truth central 68% oracle error
coverage: signed .4609375–.8515625 (median .6640625), PSD .453125–.890625
(median .65625). The broad ranges include finite Monte Carlo scatter;
none are astronomical coverage claims. One training covariance per scenario
and known noise expectation are retained limitations.

At synthetic truth Prr=.015, Pgg/Prr=.10, rho=.98, PSD boundary fractions
are .586–.633 across four policies, and conditional successful-fit mean
Pgg bias is +.000803 to +.001418 nMgy, despite true Pgg=.0015.
These are not corrections for BK5N. Null PSD mean amplitudes remain positive.
The failure and feasibility findings motivate a separate, certified convex
PSD estimator compared on identical draws (do not alter historical GLS).
Next: quantify objective gap, feasibility and KKT residuals, then obtain
actual SBF10A evidence and repeat image-level calibration before using any
intervals in science.

Four targeted synthetic checks passed in the isolated environment (grid
census, Wishart moments, invalid truth, and deliberate failed-draw retention).
Full exact-commit CI for the new implementation has not been observed.
