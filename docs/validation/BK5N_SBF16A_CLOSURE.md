# SBF16A — finite joint closure experiment

Science HOLD. Spectral-only NO_DISTANCE from SBF15C. No TRGB fit.
Freeze conditional diagnostic grid; do not prolong BK5N analysis
by tuning the grid to observed distance. This is a screening gate,
not calibrated composite hypothesis inference.

External executor benchmark_bk5n_sbf16a_closure.py SHA256
59b17f47d10040c9d1dc7c1318a3956b08d48735f90e6460ad226724dea452ab.
Preflight BK5N_SBF16A_preflight.json SHA256
7d5f7c9f7cacd70ff6416b1c46000bbdfc18982dcd8573ad7b5b292e463070b9.
Python compilation and selftest passed. Synthetic two-mark
compound Poisson, 600 x 256 independent pixel realizations,
maximum relative covariance discrepancy .0016272251.
All 20 finite stellar candidate mark measures compared to exact
15B population rays, maximum relative Q difference 2.88658e-15.
Synthetic total intrinsic r=300 nMgy, bright event expectations
225834–249063 per realization; maximum faint shares by order
2,3,4 in g: .0128247381,.000146889484,.00000070194415;
r: .00307682595,.0000116318538,.0000000396142563.
Faint Gaussian component preserves covariance including cross;
higher cumulants omitted for that tail. Runtime guard <=.02
per auto moment order2/3/4, increase event cap from 250k to
500k to 1M if necessary. Not a bound on predictive tail error.
Full pixel-level run not executed locally.

Two L32 cosine PSDs, 16 candidates each, fixed previous profile
row [brick,0,.1,true]. Six no-stellar candidates: mono-flux
r=24,24.5,25,26; equal Qrr mixtures (23.5,25.5),(24,26).
Zero stellar amplitude means D=infinity limit, not physical
infinite distance. Ten finite cases: PARSEC and MIST colors+V
pure optimum plus mixed at 4,6,8 Mpc each, and MIST associated
at 4,6 Mpc. Uniform sources have expectation mean removed;
associated source rate follows intrinsic r, deduct mean r
light from stellar light map before rendering, check nonnegative.
Associated scenarios reuse uniform fit coefficients, NOT refit.
All rates normalized on original mask; full crop generated,
native finite PSF, one common stellar mark process in g/r.
Use original fixed masks, detector and normalized residuals.
Observed spectra, counts, calibration and light checked.

Incremental independent white variance proxy 0 or 10% of median
formal pixel variance at mean galaxy model light, proportional
to model light per band. Not physical photon calibration;
zero included, no claim IVAR omits photon noise.
Fixed sky scales from prior fitted profile; no gain recovery,
diffuse refits, complete PSD nuisance scan or subpixel marks.
Predicted mean g/model g diagnostic, not a fitted likelihood.
External excess mean light not independently constrained.

New RNG seed 160109. Full 64 training +128 heldout draws
per candidate/brick, two paired photon settings =12288
configurations. Optional pilot 8+8 (1024 configurations), same
prefix, plumbing only. Save 48 spectral bins, 8 counts and
12 moments per realization. Primary diagnostic: maximum of
three block mean squared standardized Mahalanobis discrepancies
(shrink .5 to identity; count sqrt(N+.375), floor SD .25)
and directed maximum squared low-r-skew/excess discrepancy
across both masks. Fit metric on training, evaluate heldout,
+1 upper tail convention. Counts/moments/spectra not assumed
independent. No odds or confidence interval; model parameters
were fitted to observed spectra. Conditional p>=.05 on any
no-stellar candidate is sufficient reason NOT to claim
distance from these data. If all tested no-stellar cases
give p<.05, do not adopt distance either: finite grid and
plug-in calibration cannot exclude all admissible nuisances.
Report HOLD pending independent calibration, or conclude
NO_DISTANCE for BK5N and proceed to independent galaxies.
No new observation data, production edits or masks.
SBF15C science workflow passed, UI workflow still running
at check. No main merge.

Run from Desidera root with existing SBF14C/14E helpers:
python benchmark_bk5n_sbf16a_closure.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --peaks BK5N_SBF14C_peaks.json --library BK5N_SBF15A_STELLAR_LIBRARY.zip --profile BK5N_SBF15B_RETURN.zip --output-dir EXISTING
Return BK5N_SBF16A_RETURN.zip.
