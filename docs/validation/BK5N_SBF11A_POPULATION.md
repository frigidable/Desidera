# SBF11A — joint population and distance profiling

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Actual archived PARSEC native BASS
and MIST hybrid moments, artificial Wishart spectra and the SBF10E synthetic
training covariance only. No real BK5N fit or adoption. AB flux moments at
10 pc give a ray in nMgy at 1 Mpc (factor 0.1), with per-band extinction
and geometric cross attenuation. The ray scales as distance^-2.
For each ray fit a nonnegative distance coefficient and optionally a
nonnegative total noise scale, in the whitened full covariance metric.
Analytic two-variable NNLS enumerates the interior and both axes; zero
signal means infinite distance, not a measured finite value. Unrestricted
PSD alternative from SBF10C/D. Objective excess is a diagnostic, not a
calibrated composite p-value.

## Finite library

105 strict PARSEC SSPs ages 6–13 Gyr, all three endpoint choices (315
single templates); all distinct SSP pairs at endpoint zero with second
component r-light fraction .25,.5,.75 (16380 mixtures). MIST 42 complete
old/intermediate hybrid SSPs, 2583 corresponding mixtures. Total 19320
templates; no integrated-colour filtering, age interpolation, young
component, arbitrary multicomponent mixtures or likelihood/prior on
population. No inference of isolated tracks effects between libraries.
Observed-system auto ratio ranges PARSEC .287935–.346358; MIST
.222434–.302721. Extinction (.20283152657377423,.13663039954119677).
Do not infer a continuous mixture envelope from this finite grid.

## Executed synthetic experiment

Seed 110110, 256 paired draws per each of three truths, fixed and profiled
noise, plus three saved examples from SBF10E. 1542 spectrum/policy fits,
each profiled over both libraries (29791440 ray fits). Truths at Prr=.015
nMgy: PARSEC 10 Gyr MH=-1.6 endpoint zero (D=4.121620 Mpc),
MIST 10 Gyr FeH=-1.5 hybrid (D=3.828304 Mpc), and weak-g control
ratio=.10, rho=.98 (no physical distance). The model choice was nearest
available node to 10 Gyr and -1.5 by sum of absolute differences.
Both policies use identical draws per truth; true noise scale 1.
The same independently trained synthetic metric from SBF10E is used.
No exceptions or library objective below unrestricted beyond tolerance.

Free noise, number of draws with lower raw minimum objective:
PARSEC injected: PARSEC 133, MIST 123; MIST injected: PARSEC 120,
MIST 136; weak-g control: PARSEC 35, MIST 213, exact ties 8.
This is a descriptive comparison of minima, not a calibrated classifier,
Bayes factor or rejection probability. Library sizes differ and minima
can be nearly equal.

Free noise median delta chi2 (relative to unrestricted PSD):
PARSEC truth .4971/.4576; MIST truth .6023/.5957; weak-g
1.5358/1.1873 (PARSEC/MIST). Conditional median finite distances under
PARSEC/MIST: PARSEC truth 4.225/3.662 Mpc, MIST truth 4.336/3.614 Mpc,
weak-g 4.866/3.830 Mpc (11/8 infinite-distance solutions excluded
from finite-only medians). These are simulation estimates, not BK5N
distances or calibrated confidence intervals. Finite template mixtures
and weak spectral shape discrimination do not establish population closure.

Four isolated tests passed: extinction/normalization and PSD guard,
fixed and free noise profiles against scipy.optimize.nnls (80 comparisons
per policy), exact synthetic distance and zero signal. Local execution used
equivalent imports in isolated modules. Full new CI not observed.

External receipt BK5N_SBF11A_population_profile.json (1030233 bytes),
SHA256 ef816a05154759535940df34b3343346f218930c13314b23ff7d9b219f46862c.
All four input hashes recorded in receipt. Reproduce with installed repo:
python scripts/benchmark_bk5n_sbf11a_population_profile.py --root EVIDENCE --output NEW.json

Evidence directory must contain DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip,
BK5N_SBF08_audit.json, BK5N_SBF06C_native_BASS_pilot.json and
BK5N_SBF10E_evidence.npz. No downloads. Next: original SBF10A export,
image-level calibration; candidate-specific tests including distance
and noise, then conservative composite inference over a validated
population library. No automatic correction, adoption or GUI change.
