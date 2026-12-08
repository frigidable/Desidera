# SBF11B — joint integrated-color feasibility

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Six archived inputs, no downloads
or new image measurements. Match strict PARSEC native BASS to HSC g/i and
Johnson V first moments by physical grid hash and exact age/MH key; verify
all HSC and V CMD table SHA256 values against archived native manifest.
MIST uses complete hybrid BASS/DECam and native HSC/V rows; do not
identify hybrid with native BASS. Source SHA256 values are in receipt.
The same SSP weights combine every band; V uses its own magnitude
system and only within-V light fractions. Endpoint choices stay separate.

For positive intrinsic first moments, color boxes are homogeneous linear
inequalities in nonnegative SSP coefficients. Normalize the denominator
band flux to one and solve linear programs for exact color or light
fraction extrema up to solver tolerance (HiGHS). Feasible witnesses
checked; infeasibility is restricted to the supplied finite SSP library,
but includes all nonnegative multicomponent mixtures of its rows.

Observed HSC gi0=.81, reported error .02 (archived SBF06D); use .77–.85.
BASS gr0 from 5–35 arcsec, mean of dilation 0 and 2, pixels .6008569952,
smooth model .5384375392. Independently try +/- .03,.06,.10; these
are sensitivity choices, not measured errors or a color likelihood.
Aperture equivalence not established. Metal support [-2,-1.3] (MH for
PARSEC, FeH for MIST, not interchangeable abundance definitions) and
V-light fraction .2–.4 at ages 6–<10 Gyr are explicit sensitivity
scenarios, not measured mass MDF, hard population bounds or priors.

252 library/scope/constraint cases, plus 32 old-grid rich-light fraction
cases; all solved or identified infeasible. Old=age>=6, all complete
includes discrete young controls. Strict PARSEC 105 old/111 all per
endpoint, MIST 42 old/66 all. PARSEC HSC gi maximum .743063/.745800/
.748524 for endpoints 0/.5/1; thus HSC box impossible even before BASS
selection and even allowing young controls. MIST old HSC gi max .949414;
metal-support subset (21 rows) maximum .764867, just below .77.
Unrestricted old MIST HSC-compatible gr range .575312–.641953, with
intermediate V-light condition .576440–.641342. Minimum V-light from
FeH> -1.3 is .027300 (HSC and BASS pixels +/- .03), .065258 when also
requiring intermediate V fraction .2–.4 (BASS +/- .06). These are
conditional model lower bounds, not evidence for an actual metal-rich
component. The former witness uses 12.589 Gyr FeH=-1.5 and -.75 at
the blue edge of HSC box; the latter adds 8.913 Gyr FeH=-1.5.

Exact SBF11A finite-template census (19320): all 16695 PARSEC fail HSC;
809/2625 MIST pass both HSC and BASS pixels +/- .06 (143 additionally
pass V intermediate fraction; zero under strict metal support). For
these 809 templates observed-frame auto ratio .226077–.279591 and cross
ratio .456373–.507054, conditional D from median Prr alone
3.289733–3.925745 Mpc. For 143 templates auto ratio .233882–.267218,
cross .465626–.499540, D 3.372388–3.888221 Mpc. The color-compatible
finite models remain outside the recovered central SBF ratios, not a
statistical rejection. No TRGB fit, no distance adoption. The fixed-r
distance is a model scale, not a joint fit or confidence interval.
No joint color/photometric covariance, no calibrated composite test.

Three targeted tests passed locally (analytic bounds and witnesses,
infeasibility and fraction constraints, normalization invariance and
invalid input). Local runner used equivalent imports and the canonical
SBF06E v3 parser. Full exact-commit CI not yet observed.

External receipt BK5N_SBF11B_color_audit_v2.json (114223 bytes)
SHA256 9d4dfca30ee50ef98e244060915fea15293a885597230c6499158a633f6fb15b.
Run from installed repo:
python scripts/benchmark_bk5n_sbf11b_colors.py --root EVIDENCE --output NEW.json

Next: recover real SBF10A covariance and image-level calibration; assess
aperture and cross-system mismatch before treating colors as likelihood
terms. No synthetic-only result permits adoption.
