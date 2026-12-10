# SBF14C — frozen peak census and conditional count null

DIAGNOSTIC_NOT_ADOPTED / science HOLD. SBF14A return hash pinned,
with original SBF01, native PSF SBF12B, SBF12H PSD receipts.
Reuse 14A detector, exact calibration, search windows and WCS checks.
Check all 486 baseline patch recovery statistics against global
5x5 maxima before doing simulations. Observed SBF spectra unchanged.
Target region order annulus, dilation2, inner, outer; expected
search areas 19248,16925,5286,13962 pixels. Heldout sky 20645/9511.
No source or science mask changes. Count peaks above fixed thresholds
4,5 with centers in region; neighboring scores need not be in the
search region but must be valid. Collapse connected exact tied
plateaus to a single lexicographically first pixel globally.
Baseline local matches may be outside search mask. Save peak
coordinates and formal PSF score-derived flux, not source photometry.
Compare counts using NEXP and joint log formal flux sigma strata
(width log 1.25), at least 128 control pixels per cell. Preserve
unsupported target cells, no extrapolation. Save exact model light
sums/means/minima on retained regions.

Conditional count null: eight SBF12H shapes, 256 independent Gaussian
draws per shape, seed140309, nine common/independent band variance
scale pairs (.8,1,1.2). Same draws across scales; 18432 count
configurations, not independent across scale or region. Fixed target
IVAR, support, native PSF, calibration and masks. Reuse 12J exact
half-PSD factor and draw_noise. Linear detector score scales by
sqrt(variance scale); subtract fixed sky score median AFTER scaling.
Store all counts, means and marginal upper tails with +1 convention.
No global significance, no empirical source excess constraint or
confidence set for PSD scales. No photon noise, stellar injection,
source population forward modeling or diffuse refitting in this
stage. Local test fixtures prepared; full input run/CI pending.
Pilot 32 draws per shape creates distinct output.

Run:
python scripts/benchmark_bk5n_sbf14c_peaks.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --completeness BK5N_SBF14A_completeness.json --output-dir EXISTING
Return BK5N_SBF14C_peaks.json. Next compare observed counts and
conditional null before constructing multi-source joint population
models. No distance adoption.
