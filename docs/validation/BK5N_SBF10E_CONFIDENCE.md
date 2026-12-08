# SBF10E — discrete joint confidence sets

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Invert fixed-metric profile tests
for the three nonnegative PSD moments jointly. For each candidate Q,
profile the same common noise scale (>=0) as in the unrestricted physical
alternative. The profiled nuisance optimum is analytic. In scaled GLS
parameter space use the objective excess over SBF10C; the computed
primal-dual gap bounds the excess up to floating-point error. Q=0
reproduces the SBF10D profiled detection statistic. Ranks use the upper
calibration and lower test statistics with ties against rejection.
Maximum p over the finite nuisance grid guarantees conservative ranks
only under a covered nuisance hypothesis and exchangeability, conditional
on independent training. The confidence set contains nodes with p>alpha.
No interpolation, no continuous nuisance guarantee, no confidence claim
outside the finite signal grid. No ratio of noisy measured amplitudes.

## Execution

NumPy 2.3.5 / SciPy 1.17.0, one BLAS thread; seed 100510; 512 independent
fiducial training spectra with shrink .1, 121 signal nodes (one null plus
120 nonzero), five nuisance scales .8,.9,1,1.1,1.2, 128 independent
calibration and 128 test spectra per combination. A larger 1024/512
attempt timed out; the complete smaller grid is retained. 77440
calibration and 77440 test fits plus 3 example alternative fits;
all completed. Max computed half-objective gap 1.77274e-9; 328 max
iterations. Minimum Monte Carlo rank 1/129; tail calibration at 99%
is exploratory only. 128 trials per cell have substantial finite-sample
scatter; conditional on one realized bank, empirical coverage need
not be >= nominal for every cell. Mean across nodes is descriptive,
not a guarantee over a continuous domain.

Coverage of true node at nominal 95%, averaged over 121 signal nodes:

| True noise scale | Nominal bank (scale 1) | Known-scale bank | Five-scale envelope |
|---|---:|---:|---:|
| .8 | .987216 | .951640 | .996320 |
| .9 | .973076 | .954093 | .992769 |
| 1 | .953319 | .953319 | .984375 |
| 1.1 | .929623 | .953383 | .972624 |
| 1.2 | .903086 | .954029 | .957903 |

At scale 1.2 individual envelope cell coverage ranges .890625–1;
this is not a per-cell empirical guarantee. For the three predeclared
single spectra (null; weak g Prr=.015, ratio=.10, rho=.98; ratio=.30,
rho=.95 at same Prr), 95% envelope accepts 60,101,110 of 121 nodes,
respectively. True nodes included in all three; zero included only in
the null example. For the weak-g example all five nonzero auto-ratio
grid values remain allowed. This is an illustration, not model
discrimination power. No PARSEC/MIST hypotheses tested in this experiment.

Five targeted tests passed in isolated package namespace: null equivalence,
direct correlated GLS objective, noise boundary, conservative ranks and
invalid input. Dependency source Git blobs match existing committed files
(calibration 0f433304c0907f8ab88450ed871dc3c0b783dc4c, PSD solver
ff5957f04b16991595dc4efa6fa075ad3bb4b3c2, detection
4e5be0dc58dc354ee04e5f0e80c487f93fcffaa9). Full new CI not yet observed.
SBF10D commit 5a27ba7 both CI workflows passed.

## External evidence

- BK5N_SBF10E_confidence.json (268053 bytes), SHA256
  559fe7277bc54662fa2992049bd975edcc1e9836d5456254eb58940cbcb42aca
- BK5N_SBF10E_evidence.npz (1194184 bytes), SHA256
  dfe45ccbd6b3d730b7da2809fedab368f23ce49e6d770a8bacb8332b998e2a8d

NPZ contains all per-draw calibration upper and test lower statistics,
design, covariance, offset, signal/noise grid, example spectra and ranks.
It permits exact rank and coverage replay without rerunning optimization.
No full simulated spectra except the three examples; regenerate from seed.
Run from installed repo with new output paths:

```
python scripts/benchmark_bk5n_sbf10e_confidence.py --output NEW.json --evidence NEW.npz
```

Next gate: real SBF10A input archives and joint covariance replay,
image-level calibration and model comparison. No automatic adoption,
production or GUI changes. Independent conic-library verification remains
pending.
