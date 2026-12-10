# SBF13J — completed blocked-source hypothesis audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows of
SBF13I 2644ac1 succeeded. Actual returned BK5N_SBF13I_blocked.json
SHA256 94138fb7b138b4f9a5c2293d322e7c8bc0414a424bc6d74558b835b42decdbe3.
Seven frozen input receipts checked. Reopened B/H/13A archives,
verified observed arrays match exactly, original masks 19248/16925,
recomputed 512 FFT bin census (1652,2284,2996,3628,4268,4924,5628,6244).
All ten spectra PSD; flux enclosure ordering, DEV quadrature
agreement, paired identity (max absolute error 7.21e-17),
Minkowski bounds and stored maximum ratios independently checked.
Remote bound checked against weaker Parseval bound using minimum
galaxy intensity only. Original pixel-level integration not replayed.

DEV 3675 preimage integration reports 46670 pixels. Retained r flux
fraction .0169248387356/.0155277029849; relative enclosure halfwidth
.00162935/.00163098. Max auto upper rr 2.03028e-7/2.16421e-7.
SER 3233 analytic minimum elliptical radius 17.861597 Re;
maximum pixel flux r 2.54897e-10 nMgy. Actual minimum galaxy model
g .0012531892, r .0021811884 nMgy/pixel on both masks.
Remote max rr spectral bound 2.53870e-15. No directed rounding.

| Max fraction | 19248 gg | 19248 rr | 16925 gg | 16925 rr |
|---|---:|---:|---:|---:|
| Combined template bound / observed auto | .000285325 | .000154896 | .000127779 | .0000617761 |
| Combined bound / required source-only auto | .02505054 | .000907742 | .02196750 | .000598689 |
| DEV bound / required source-only auto | .00106330 | .0000494761 | .00136398 | .0000467645 |
| Remote bound / required source-only auto | 1.54285e-19 | 8.17909e-12 | 1.82349e-19 | 7.12626e-12 |

All 48 selected morphology hypotheses now evaluated or enclosed
(46 rendered previously, DEV targeted render, remote SER bounded);
central SER 3540 separate as possible diffuse counterpart, no
identity adoption. The combined noncentral bound uses fixed prior
coherent 45-source numerical template, DEV enclosure and remote
bound. Not a bound on true physical contamination, excluded distant
catalogue sources, missing g flux of 3617, incorrect morphologies,
PSF beyond its finite support, or earlier numerical rendering errors.
Autopower bound is NOT directly a bound on change to total residual
spectrum because of interference. Conditional arbitrary-phase bound
2sqrt(Pcont/Pobs)+Pcont/Pobs max gg/rr 3.40684%/2.50464% and
2.27357%/1.57813% in two masks. Not a fitted amplitude error.

24 certified fixed-metric fits (8 free-noise configurations times
baseline and R +/- DEV), baseline matches SBF13B, max computed
half-objective gap 1.82556e-10. R-DEV changes Pgg -.021782% to
+.382961%, Prr +.069825% to +.140248%, Pgr +.035221% to +.233755%;
T +.048258 to +.079752. R+DEV changes Pgg -.358635% to +.040616%,
Prr -.135641% to -.066216%, Pgr -.219716% to -.023938%, T
-.076823 to -.045471. No simultaneous subtraction of all
sources, no recalibrated p-values or distance inference.

External reproducibility files:
BK5N_SBF13J_blocked_audit.json SHA256
94b975c33a2f10e1b5b40ce2c8ba3dc1fac095b7df337f612770674e2c60e921;
benchmark_bk5n_sbf13j_blocked_audit.py SHA256
a19c3683df0a0f4aebf5d495d179284b8d1069151eac0c3a3fd03cf79c7d50a8.
Run --root EVIDENCE --output NEW.json with prior SBF12E, SBF13F,
SBF13H scripts alongside. Seven input receipts pinned in script.

Next: investigate independent completeness and second-moment
bounds for missed sources, including local diffuse background,
target vs sky excess and galaxy-associated populations. Separate
photon noise from existing IVAR/sky PSD to avoid double counting.
Do not infer completeness from catalogue absence or use arbitrary
faint-end extrapolation as an empirical bound. No new masks,
photometric refits or production changes in this audit. Science HOLD.
