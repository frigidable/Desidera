# SBF10C — numerical convex projection (experimental)

The historical SBF05A optimizer remains unchanged. At fixed full covariance
and full-rank design, transform the three *scaled* GLS amplitudes to
t=(gg+rr)/2, x=(gg-rr)/2, y=gr; the feasible set is the second-order cone
t>=hypot(x,y) intersected with y>=0. The optional nuisance coordinate is
translated by +1. Project by clipping y then using the analytic Lorentz
cone projection (symmetry makes the clipping exact), plus the separate
nonnegative nuisance projection. Strongly convex accelerated projected
gradient solves the transformed positive-definite quadratic metric.

For feasible x and dual-cone s=gradient+project_K(-gradient), the
primal-minus-dual objective gap for the half-quadratic is
s.x + (gradient-s)^T A^-1 (gradient-s)/2, with the metric rescaling
restored. The returned numerical gap is relative to max(1, initial
feasible objective); finite precision, not interval arithmetic. A metric
with eigenvalue ratio below 1e-12 or failure to reach the tolerance in
5000 iterations raises. No fallback to historical fitting. The historical
GLS center and same metric are used in the comparison. This is not
an independent spectral model or a likelihood calibration.

The prior CI at 746a0a6 had one failure in Ubuntu/Python 3.12:
historical SLSQP positive directional derivative. Windows 3.10/3.12,
Ubuntu 3.10, wheel, GUI import and UI baseline passed. The export
invariance test now uses an interior PSD truth, where historical
optimization is unnecessary. The boundary solver behavior is audited
separately; no production optimizer modification.

Three isolated solver tests passed (analytic cases, feasible random
candidates and nuisance, rejection of non-SPD or uncertified solves).
Pilot: 7 truths, 28 policy/noise rows, 7168 test and 7168 calibration
estimates, seed 100210, 256 draws/split; all new estimates certified,
126 legacy test failures, max computed gap 1.137e-9. External pilot
receipt SHA256 a6809a60d291f91277a354db24f1c28df435b8264adf16c0223bc911c6692106.
Full-grid results follow separately. The synthetic experiment does not
calibrate BK5N uncertainty or establish detection.

Run from the installed repo:
```
python scripts/benchmark_bk5n_sbf10c_psd.py --draws 128 --output NEW.json
```
No science adoption, no automatic switch to new estimator. No new FITS.

## Full-grid paired execution

All 121 truths, 484 covariance/noise rows, 128 calibration and 128 test
draws per row, using the frozen SBF10B seed 100210, shrink .1, exact
calibration and convex solver blobs 0f433304c0907f8ab88450ed871dc3c0b783dc4c
and ff5957f04b16991595dc4efa6fa075ad3bb4b3c2, historical estimator function
extracted from the existing driver. NumPy 2.3.5 / SciPy 1.17.0, one BLAS
thread. Local runner uses equivalent imports of the extracted modules.
External receipt BK5N_SBF10C_comparison.json, 758474 bytes, SHA256
f90d8be509f402a577598f94d88fab0c9cc99b76b6453277f40c00908947ca91.

| Quantity | Result |
| --- | --- |
| Legacy failed test fits | 1006 / 61952 |
| New failed test / calibration fits | 0 / 61952 each |
| Reproduction of SBF10B legacy failure counts | 484 / 484 rows |
| Max computed half-quadratic primal-dual gap | 1.793e-9 |
| Max iterations | 386 |
| New test fits failing SBF10B scaled eigenvalue PSD check | 0 |
| Median new PSD-boundary fraction | .53125 |
| Oracle marginal coverage (min/median/max) | .453125/.67578125/.9296875 |

Legacy strict feasibility (scaled autos/cross >= -1e-12,
determinant >= -1e-12, nuisance >= -1-1e-12) holds for 52149 of 60946
returned fits. This is a different, much tighter determinant criterion
than the eigenvalue check in SBF10B; do not label the remainder major
physical violations. Among that approximately feasible subset, the
legacy-minus-new full quadratic objective ranges from -2.5313e-6 to
+4.84283. The small negative minimum cannot be interpreted as proof
of strict legacy optimality or certified objective superiority on every
row: the legacy comparator allows small infeasibility and the gap
certificate is floating point. The new solver has not been verified by
an independent conic optimization library. It is opt-in, not production.

At the synthetic weak-g truth Prr=.015, ratio=.10, rho=.98, the four
new mean Pgg biases are +.00093600, +.00144240, +.00077533,
+.00132810 nMgy (fiducial fixed/free, matched truth fixed/free).
Boundary fractions .6875/.5859375/.6640625/.6015625. Null new mean
Pgg=.001271–.002002, Prr=.002653–.004904, Pgr=.000816–.001259 nMgy.
Optimization failures are removed on this experiment; statistical bias
remains. No correction for observed BK5N is inferred.

Three isolated tests passed. No exact-commit CI conclusion yet.
Next: independent solver cross-check, stronger scale/finite-precision
stress checks, then true BK5N evidence and image-level calibration.
