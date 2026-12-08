# SBF12I — returned PSD shape audit and fixed-metric profiles

DIAGNOSTIC_NOT_ADOPTED / science HOLD. SBF12H return ZIP SHA256
1385a9242e875d885932fa3430f28b26d5a7ec3a7723ca5e124b10dd192088f3;
embedded NPZ SHA256
c713778cf3173bc6b4d87e843e9ed38c71be47932ca6a08ea7ec1b70ba1bd9d9.
Both CRC and embedded hash passed. SBF12F and SBF12B source hashes
checked. All eight full PSD arrays checked for finiteness, symmetry
on self-conjugate rFFT columns, PSD and correct integrated variance.
All 124 folds evaluated; observed and baseline expected spectra
match the earlier receipts. Recomputed heldout metrics, verified
target predictions match JSON/NPZ and baseline SBF12B. This does
not independently replay original pixel arrays (unavailable here).

| Model | b0 RMS auto | b1 RMS auto | b0 RMS cross | b1 RMS cross |
|---|---:|---:|---:|---:|
| 16 rect | .127300 | .115986 | .085719 | .065980 |
| 32 rect | .112016 | .109379 | .072854 | .063889 |
| 32 cosine | .109871 | .107384 | .071468 | .061901 |
| 48 cosine | .110127 | .107647 | .071757 | .062504 |

Equal weight per group/bin/band, auto relative residual and signed
cross residual normalized by predicted geometric mean auto power.
Pixel-weighted RMS also smallest for 32 cosine in both bricks and
both metrics. Compared with baseline, 32 cosine improves per-fold
auto loss in 16/20 and 5/11 groups, cross in 18/20 and 8/11.
Descriptive paired comparison, not independent samples or model
selection significance. Retain all variants; 32 cosine is the
working reference, not an adopted production noise model.

Lowest bin (.04–.06) normalized cross residual: median baseline
.155853/.054897 -> 32 cosine .041301/.003058; pixel-weighted mean
.090230/.034386 -> .000239/-.012437. Cross PSD clipping fraction
.335220/.394642 -> .130245/.170193; clipping RMS .013406/.008302
-> .000170/.000207 (standardized PSD units). Reduced clipping is
not proof of correct real noise. Lag sensitivity supports, but does
not uniquely identify, a contribution from lag truncation.

32 cosine increases target lowest-bin auto noise prediction relative
to baseline by 16.24–17.09% (g), 9.75–10.24% (r) in brick 0;
8.10–8.48% (g), 7.63–8.01% (r) in brick 1.
Normalized cross increase .07557–.07965 and .03848–.04045.
No new target image fitting or mask changes.

Reprofiled all 64 observed fits (16 configurations x 4 PSD shapes)
using the original SBF12B covariance as a COMMON FIXED METRIC and
replacing the predicted noise mean and free-noise column consistently.
Baseline matches archived physical fits. Convex projection, 16695
PARSEC and 2625 MIST rays, including nested 809 and 143 color/V subsets.
No newly calibrated covariance or p-value. Objective T is not a
calibrated significance for alternate shapes.

| Median observed quantity | 16 rect | 32 rect | 32 cosine | 48 cosine |
|---|---:|---:|---:|---:|
| Pgg nMgy | .00140886 | .00106880 | .00103796 | .00105212 |
| Prr nMgy | .01519340 | .01457477 | .01413514 | .01430642 |
| Pgr nMgy | .00447151 | .00384921 | .00373384 | .00377794 |
| T | 36.1956 | 32.1113 | 30.2838 | 31.2534 |
| PARSEC D Mpc | 5.04680 | 5.30895 | 5.39250 | 5.35990 |
| MIST D Mpc | 3.81715 | 3.98475 | 4.04399 | 4.01872 |
| MIST colors D Mpc | 3.94154 | 4.08917 | 4.15015 | 4.12412 |
| MIST colors+V D Mpc | 4.05834 | 4.24148 | 4.30518 | 4.27797 |

32 cosine conditional D ranges: PARSEC 4.966–6.135, MIST
3.685–4.495, MIST colors 3.782–4.618, MIST colors+V 3.926–4.801.
Auto ratio .04522–.08520, cross ratio .21264–.29189.
Central moment discrepancy persists. Distance ranges across
dependent configurations, not confidence intervals. No TRGB fitting.

External source benchmark_bk5n_sbf12i_psd_audit.py SHA256
dfb95c43b24f0f0d7ae74077e25e119c08574352da964a7933ec74701e620ac0;
BK5N_SBF12I_psd_audit.json SHA256
97c3d8a4a9907d634b2f72be25c1f2bcda3dc34e69ce865d8316d8f480016e9c.
Source imports previously delivered SBF12C/E standalone scripts.
Inputs: SBF12H/B return ZIPs, SBF12F JSON, SBF06C, SBF08,
core evidence ZIP. Run --root EVIDENCE --output NEW.json.
Source and result delivered separately, not raw observations in repo.
SBF12H science CI passed, UI baseline in progress at audit time.

Next: generate independent null spectral banks with alternative 2D
PSDs and target IVAR/window; old bank cannot be transformed by
multiplying radial bins after masking. Calibrate one fixed reference
statistic over all included shape/scale nuisance hypotheses.
External sky-to-target transfer, photon noise and contamination
still unresolved. No astronomical detection or distance adoption.
