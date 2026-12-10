# SBF12H — lag-window PSD sensitivity and target transfer

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for SBF12G
4c7a1c1 passed. Reopened real SBF12F receipt (SHA256
489edb0b52e741fc86ad63a612ef413792e63b540896737951ac0c1c72c0cda8).
Lowest-bin normalized cross excess medians .155853/.054897.
Leave-one-group-out descriptive median ranges .153593–.158113 and
.038793–.058887. Restricting to groups >=10000 pixels (15/10)
gives .095711/.038793; pixel-weighted means .090230/.034386.
The discrepancy is not attributable to one group but depends on
aggregation. Groups share training and scene data; no IID significance.
10k threshold is exploratory, not a new quality cut.

Predeclare four estimator variants: rectangular lag limits 16 and 32,
separable cosine lag taper with limits 32 and 48. Cosine weights
w(l)=0.5*(1+cos(pi*l/L)), applied as w(dx)*w(dy).
Same 128-pixel tiles, masks, guarded training sets and common holdout
support as SBF12F. Cache lag sums at maximum 48; crop before ratio.
Retain auto clipping/zero-lag normalization and signed cross clipping
to the pointwise PSD cone. Require >=100 training pairs for every
included lag; report insufficient alternate fold support. No taper or
lag choice based on observed target SBF. All variants retained.
Validate baseline target noise prediction and all evaluated baseline
fold spectra against exact SBF12B/F receipts (rtol 2e-8, atol 2e-11).
Validate observed target spectrum and all holdout spectra for every
model. Transfer each full and each feasible fold PSD using SBF05A
exact weighted mean-projected mask expectation for both frozen target
windows. Save eight full-scene rFFT PSD arrays and target means, plus
up to 124 fold predictions and heldout metrics. No new null draws:
cannot reuse old-bank p-values for new PSD shapes. Full-fit PSDs and
guarded fold predictions remain separate.

Executed local correlated-field fixture (seed 1208, 384x384, 9 tiles,
rho .4, 10% random band masks): four variants retain auto variance
.996793/.996535, PSD and reflection symmetry. Empty training rejected.
Added CI tests including direct baseline comparison and insufficient
lag pairs. Full actual image-level driver and exact commit CI pending.
No claim that lag truncation causes the real discrepancy; testing it
is the goal. No independent target-transfer validation, photon noise,
unresolved contamination or science adoption.

Run from installed repository:
python scripts/benchmark_bk5n_sbf12h_psd.py --sbf-inputs ORIGINAL.zip --sky-audit BK5N_SBF12F_sky_audit.json --recovery BK5N_SBF12B_RETURN.zip --output-dir EXISTING

Return BK5N_SBF12H_RETURN.zip. Inputs hash pinned. No new directories,
overwrites, imaging downloads or fitting. Next compare paired guarded
prediction residuals across all variants, then calibrate new null
banks for explicitly supported shape hypotheses; retain target
transfer uncertainty and HOLD.
