# SBF10D — conditional detection calibration

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Nested fixed-metric GLS improvement
T=chi2(null)-chi2(PSD alternative). This is a quasi-likelihood statistic,
not a likelihood ratio for the actual Wishart law or real BK5N data.
Null fixes all three SBF amplitudes to zero. Both models share the same
noise nuisance (fixed scale 1, or profiled common nonnegative scale).
The null nuisance optimum is analytic. Subtract objectives in parameter
space to cancel the orthogonal residual. Alternative uses the SBF10C
numerical cone projection. The computed half-quadratic gap gives a
numerical upper bound T+2*gap; the feasible fit gives a lower bound,
clipped at zero since the null is nested. Floating-point, not rigorous
interval arithmetic.

Finite Monte Carlo rank p=(1+number of null upper statistics >= observed
lower statistic)/(N+1). Ties are conservative. Requires exchangeable
null simulations and observation conditional on the independent training
metric and specified null. The maximum rank over a finite nuisance grid
is conservative for a null at one of those grid values, not for an
arbitrary continuous nuisance or a misspecified sky/transfer model.
No independent channel or population test; no correction or distance.

## Executed synthetic experiment

Exact SBF10B Wishart generator and SBF10C solver (Git blobs
0f433304c0907f8ab88450ed871dc3c0b783dc4c and
ff5957f04b16991595dc4efa6fa075ad3bb4b3c2). Local NumPy 2.3.5,
SciPy 1.17.0; one OpenBLAS thread. Detection source and runner differ
from isolated execution only by package imports. Seed 100410.
Training: 512 fiducial spectra, shrink .1. Independent null bank 16384
draws at each true noise scale .8,.9,1,1.1,1.2; independent null test
8192 each. All 120 nonzero SBF truths, 512 test draws each, true noise
scale 1. Two paired estimator policies. 163840 null calibration fits,
81920 null test fits, 122880 alternative test fits, total 368640;
no numerical exceptions. Max recorded test gap 1.452e-9.
Five isolated tests passed, including analytic null and interior cases,
shared nuisance, ranks/ties, invalid design and direct correlated GLS
objective comparison. Full repository CI not observed for this commit.

False positive percentages at nominal alpha .05, evaluated with bank
at scale 1 (nominal), or maximum p over five banks (grid):

| True noise scale | Fixed nominal | Fixed grid | Free nominal | Free grid |
|---|---:|---:|---:|---:|
| .8 | 0 | 0 | 1.245 | .232 |
| .9 | .012 | 0 | 2.625 | .879 |
| 1 | 4.822 | 0 | 4.846 | 1.672 |
| 1.1 | 54.053 | .037 | 7.336 | 3.394 |
| 1.2 | 96.423 | 4.822 | 10.706 | 5.188 |

At true scale 1 the naive chi-square_3 reference gives .928% fixed
and 1.245% free at nominal 5%, showing it is not the calibrated null
reference. At scale 1.2 grid-profiled false positive rate 425/8192,
consistent with Monte Carlo fluctuation around 5%; not a uniform
nuisance guarantee. Bank size yields minimum rank 1/16385.

Weak-g illustrative truth (Prr=.015, ratio=.10, rho=.98), actual
noise scale 1: nominal detection power at 5% fixed 400/512,
free 325/512; grid fixed 2/512, free 245/512. At 1% free nominal
193/512, grid 101/512. Unknown noise carries a substantial power cost.
These numbers are not BK5N significance. No real covariance export,
image-level simulations, cross-configuration trial correction,
or independent conic library verification. Keep adoption HOLD.

External summary BK5N_SBF10D_synthetic_detection.json (125230 bytes)
SHA256 3f15c6674575845c5e5c5a40cc20ed5bfad35b9786bc87b65d3111d247aa8554.
Summary stores counts and quantiles, not full per-draw null statistics;
fixed seed and explicit driver reproduce the experiment. Run from
installed repo: python scripts/benchmark_bk5n_sbf10d_detection.py
--output NEW.json (one command on one line). No production or GUI
changes. Next: actual SBF10A export and image-level null calibration
with noise uncertainty and selection; invert calibrated profile tests
for confidence sets only after those gates.
