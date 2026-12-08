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
