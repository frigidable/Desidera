# SBF14G — full population bank and exploratory predictive checks

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF14F CI workflows
passed. Actual SBF14E full ZIP SHA256
101b03fd0ded9758e3f89a907222d04207a0f71449bc5533f7cebef7eca098bd;
evidence NPZ SHA256
a3ab3ab57ab04d16135b7e1d5390e5a8ef8d4a522e8769d7d2e6cc6d015579ca.
Six pinned input files checked (full/pilot/B/H/14C/13B), archive CRC,
embedded evidence hashes, full-pilot metadata equality except count,
pilot flag and evidence hash. All 19 arrays agree exactly in pilot
prefix (static arrays entire, draw arrays first 16).
11264 configurations, 180224 auto/cross triples, 90112 integer
counts, 135168 moment entries checked, PSD, finite values, Pearson
moment inequality, nested masks and thresholds, ring additivity,
light and center nesting, exact null scale transformations.
Observed spectra, masks, counts, light and reference moments checked
against prior receipts. No independent pixel/generator replay.

New 112 draws per brick (indices 16:128), nominal scales only:

| Hypothesis | mean N4 b0/b1 | mean N5 b0/b1 | median r skew b0/b1 | median r excess b0/b1 |
|---|---|---|---|---|
| null | .223/.134 | 0/0 | -.009/-.004 | .485/.471 |
| fitted Gaussian stars | 1.446/1.920 | .098/.134 | -.005/-.002 | .420/.401 |
| MIST Gaussian stars | 3.232/3.054 | .420/.286 | -.003/-.003 | .431/.397 |
| uniform Gaussian | 1.277/1.277 | .027/.089 | -.002/-.002 | .466/.450 |
| Poisson r23 | 2.598/3.241 | 2.438/3.143 | .176/.228 | 1.316/1.567 |
| Poisson r23.5 | 6.196/7.982 | 5.625/7.277 | .145/.189 | .896/.972 |
| Poisson r24 | 8.027/9.795 | 2.804/3.839 | .092/.115 | .621/.655 |
| Poisson r24.5 | 4.679/5.429 | 1.125/1.473 | .059/.071 | .556/.548 |
| Poisson r25 | 2.839/3.777 | .625/.634 | .027/.042 | .504/.484 |
| Poisson r25.5 | 2.152/2.723 | .259/.491 | .025/.025 | .476/.467 |
| Poisson r26 | 1.893/2.312 | .125/.250 | .017/.016 | .482/.461 |

Observed N4/N5 5/2, r skew .01690939, excess .36675123.
Exact count pair r24.5 and r25 each 6/112 and 7/112 by brick;
all three Gaussian signal scenarios zero. r24.5 r excess <= observed
2/112 and 3/112; no realization with both exact pair and low excess.
r25 low excess 3/112 and 9/112, joint pair and low excess 0/112
and 1/112. These are descriptive event counts, not calibrated tests
or independent pooling of alternative sky models. r24.5 mean
positive convolved light fraction r .0728935/.0874277; r25
.1151068/.1406505; r26 .2892682/.3523844. No measured light fraction.

## Split-bank exploratory checks

Exclude first16. Train metric on indices16:72, evaluate indices72:128
(56 each), separately per brick, model, scale and mask.
Three blocks: 24 auto/cross spectral bins; two peak counts
sqrt(N+3/8); six moments (log variance, skew, excess per band).
Standardize using training mean and sample SD, floor .25 in
transformed count block, 1e-12 otherwise. Covariance of standardized
training vectors shrunk .5 toward identity. Each block squared
Mahalanobis distance divided by dimension. Joint score arithmetic
mean of block scores; sensitivity uses maximum block score.
Compute observed/test scores with frozen training metric, tail
(1+# test >= observed)/57. No independent-block assumption or
multiplication of p-values. Exploratory choices after pilot,
observed data already used for reference moment fits; not an
end-to-end calibrated composite hypothesis test. 56 test draws
give minimum .01754386. No calibrated model odds or exclusions.

Nominal annulus joint mean-score tails b0/b1; max-block tails b0/b1:

| Hypothesis | mean score | max block |
|---|---|---|
| null | .01754/.01754 | .01754/.01754 |
| fitted Gaussian stars | .01754/.01754 | .01754/.01754 |
| MIST Gaussian stars | .12281/.12281 | .08772/.19298 |
| uniform Gaussian | .01754/.01754 | .01754/.01754 |
| r23 | .24561/.08772 | .38596/.22807 |
| r23.5 | .12281/.01754 | .15789/.08772 |
| r24 | .38596/.21053 | .36842/.31579 |
| r24.5 | .49123/.36842 | .42105/.22807 |
| r25 | .17544/.31579 | .28070/.45614 |
| r25.5 | .03509/.07018 | .01754/.21053 |
| r26 | .01754/.01754 | .01754/.01754 |

All nonnominal mean-score tails <=.03509. All four scales,
both bricks: null, fitted stars, uniform Gaussian, r26 reach
only the finite-bank floor in both joint statistics in both masks.
Nominal r24/24.5/25 exceed .05 in both bricks, both scores on
annulus; corresponding dilation2 maxima of mean score
.21053/.28070/.22807. MIST Gaussian test ray remains viable in
nominal annulus by these checks. Higher tail is not evidence of
higher likelihood; model-specific dispersions differ, especially
rare-source models. r23 can pass joint distance despite zero
low-excess events, illustrating limitations of symmetric distance
statistics with skewed simulated distributions. Do not select
r24.5 or reject physical SBF based on this grid.
Future: predefine directed and joint discrepancy statistics,
simulate mixed stellar and source populations, varying stellar
rays/amplitudes, source second-moment share, LF mixtures and
positive-light allocation. Explicitly model finite-population
stellar higher moments, not Gaussian approximation alone.
Extend noise nuisance grid, photon and diffuse-model uncertainty,
calibrate on independent banks including parameter estimation.
No empirical contaminant upper bound or distance.

Reproducibility (external):
benchmark_bk5n_sbf14g_full_audit.py SHA256
fd06559e14f919e2745107c9b297c4e81bbfc007f120f6c47f4c7e8ab4b4871e;
BK5N_SBF14G_full_audit.json SHA256
1d777b3b5670f8d8722afc34de43137036a8b51131cdd7613ddadd3b31454ffe.
Run without -O --root EVIDENCE --output NEW.json, with prior
benchmark_bk5n_sbf14f_pilot_audit.py alongside. Repeated run
byte-identical. No production changes, new masks, fits or adoption.
