# SBF12K — finite shape/scale null audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for SBF12J
commit e1588b0 succeeded. Returned archive BK5N_SBF12J_RETURN.zip
SHA256 f874af5aa83217077bb4ede54540161a6c70afb496eb7c1ee423b64c0ddcec78.
NPZ SHA256 9d270fd2fc00f9f52844fb2922a732599c5554c6a0a0f743a5775cb50b4e4dd4.
CRC, schema, census, source identities (SBF12B/H), exact observed
spectra and mask census, eight target noise means, all finite and
PSD bin spectra verified. All 10240 base draws present (1024/256
calibration/test per shape). Maximum absolute discrepancy between
sample mean and analytic prediction, in sample standard errors,
3.46349 over 768 correlated entries; descriptive, not a formal
global goodness-of-fit test. Original image-level simulation not
independently rerun in this session.

Use the predeclared eight free-noise statistics, each with L32
cosine offset for its reference brick, original fixed SBF12B
covariance, same signal design, and nonnegative shared noise
scale. Evaluate each on all eight shapes and 25 scale pairs.
Conservative rank: count calibration upper bounds >= observed
lower bound; envelope over included true hypotheses. Independent
test split used for empirical false positives, paired across
scales/masks. No selection of statistic by target or TRGB.
2048008 convex fits (8 observations plus 8*200*1280), no numerical
exceptions in completed accelerated run. Max computed gap
6.417227882787921e-9. Original vectorized run exceeded execution
limit after three configurations. Repeated complete run with
Numba accelerated identical cone projection and dual-gap
criterion (checked every five iterations). Independent comparison
against original implementation on 128 nominal draws per row,
1024 extra fits per implementation: max T-bound difference
1.1321932280594638e-9. First three observed ranks also reproduced.
No new mathematical estimator. The acceleration is optional
research code delivered externally; not production or CI code.

| Family | Observed p min/max | Rows p<=.05 | Mean heldout FPR | Max heldout FPR |
|---|---|---:|---:|---:|
| Own cosine nominal | .000976/.003902 | 8/8 | .064453 | .074219 |
| All shapes nominal (8) | .000976/.003902 | 8/8 | .032227 | .078125 |
| All shapes common scale .8–1.2 (40) | .001951/.006829 | 8/8 | .013513 | .078125 |
| All shapes independent .9–1.1 (72) | .005854/.145366 | 6/8 | .005113 | .082031 |
| All shapes independent .8–1.2 (200) | .230244/.870244 | 0/8 | .001670 | .082031 |

Observed T range 24.9159–39.4067. Two rows failing 10% are
reference brick 0, shrinkage .1, both masks. All brick 1 rows
pass 10%. Worst 20% scale pairs (1.2,.8) for reference brick 0,
(.8,1.2) for brick 1. Shape uncertainty alone does not eliminate
conditional detection, but differential scale matters strongly.
At 10% grid envelope nominal empirical average FPR about .51%;
max per included cell 21/256. Descriptive averages across
dependent rows and scale hypotheses, not independent trials.
Finite rank calibration is conditional on fixed training metric
and exchangeability under each included null, with validity
averaged over independent calibration/test draws; not guaranteed
conditional on one realized calibration bank or every empirical
cell. No continuous nuisance guarantee, no combined p-value.

Reproducibility files (external):
- BK5N_SBF12K_null_audit.json SHA256 a888963e7701019aba1066f4d53bd3fb009b49cbcf39d1e3751dadf2de4f50d4
- benchmark_bk5n_sbf12k_null_audit.py SHA256 7fa0809332414262c199462634577d107a98476e4f19eac907f0b35f867b1ff2
- sbf12k_fast_projection.py SHA256 2af51cdbdefc2d3bfb977da60ab2ecbd734a5eae256c4b9a886039e1ec5772ca
- previously delivered benchmark_bk5n_sbf12e_banks.py SHA256 297dce68d96acf676405fbac680f8171b0c5143dd3b1ca74831818829f5218b0.
Run with NumPy, SciPy, Numba; keep the three Python scripts together.
python benchmark_bk5n_sbf12k_null_audit.py --root EVIDENCE --output NEW.json
Only three return ZIPs B/H/J required. No pixel downloads or refits.

Next gate: bound differential target noise using controls with
matched exposure/IVAR and target transfer, test extra correlated
contaminants and target photon noise separately. Do not select the
six passing configurations as primary tests after observing these
results. No new stellar injections or calibrated distance coverage.
No adopted astronomical detection, population, or distance. No
production or GUI changes. Historical exact replay still blocked.
