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
