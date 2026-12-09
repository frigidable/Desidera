# SBF14B — native detector injection receipt audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for
SBF14A 49c598b succeeded. Actual SBF14A completeness JSON SHA256
275a0c0c9129226cb3dd15125e48ecf725e18e7949d0d7adaea2909a4fa3cabe.
Three pinned receipts verified (14A,12B,13B); observed spectra and
mask census match 12B exactly, archive CRC checked. No independent
image-level replay; original SBF01 pixel archive local to user.

168 target centers, 168 sky0 and 150 sky1; 64152 injections
and 128304 threshold decisions recomputed from stored peak scores
(null means no eligible matched local maximum, not missing trial).
All threshold decisions reproduced. Baseline null peaks
103/89/87; injected null peaks 2553/1893/1798. No threshold
recovery reversals with increasing magnitude in the sampled grid.
Seven populated depth/radius cells, 24 target draws per cell.
Eligible census exactly 19248, 5286 inner and 13962 outer.
148 sampled centers also in dilation2 mask. All target coordinates
unique, per-brick control coordinates unique, heldout guard/checkerboard
verified from coordinates. NEXP and image support not independently
replayed. Matched formal sigma control/target ratios g/r
sky0 [.837464,1.214369]/[.871354,1.028410];
sky1 [.838403,1.059738]/[.915123,1.073601].
Sky1 outer (3,4) cell only 6/24 matched. Its paired represented
sample weight 17059.5/19248=.886300, not actual complete area
coverage. 41-pixel-square score support overlaps for 3475/1808/2112
distinct within-field center pairs; do not use IID binomial errors.

Design weights eligible pixels / sampled centers within each cell,
not equal weights across cells. For matched sky comparisons keep
only paired sites, same target weights; no missing-control imputation.
Maximum difference weighted vs unweighted target fraction .07513.
Baseline match one target center at both thresholds, 1/168 raw,
weighted .0074575; zero on sampled controls. Not a global peak
census or false-positive probability. Also save new-match fraction
P(recovered and no baseline match), not an unbiased completeness
correction. Pooled sky calibration covariance diag 3.50224,3.60444,
offdiag .585985, 1496/1497 retained score samples.

Target m50 (first downward linear crossing, no extrapolation),
threshold 5, columns g-r=0,.75,1.5,2:

| intrinsic sigma pix | m50 |
|---|---|
| 0 | 24.5446,24.1119,23.8939,23.8561 |
| .75 | 24.4781,24.0581,23.8541,23.8239 |
| 1.5 | 24.3524,23.9157,23.7422,23.6862 |

Threshold4 m50 ranges 24.0082–24.8414; threshold5 m90 ranges
23.1664–24.0998. Max inner/outer m50 difference .12646 over
both thresholds. At r=23 threshold5 target recovery >=.99584
across all twelve morphology/color combinations. At r=24,
point g-r=1.5 threshold5 paired target vs sky0 .390813/.141255,
vs sky1 .405314/.236896. All target m50 at threshold5 deeper
than sky0 by .08754–.22540 mag. Across all grid cells paired
target-minus-sky0 ranges -.04907 to +.26514, sky1 -.07586 to
+.22718. No uniform loss of proxy recovery on galaxy; no
causal claim or independent significance test. Field-specific
PSFs, support, noise distributions and matched depths differ.

## Conditional luminosity budget

For a separate positive mono-flux uniform population with
Qrr equal to SBF13B median 6.17404539e-5 nMgy^2/pixel before
masking, N=19248*Qrr/F^2; weighted sampled galaxy model mean
r=.004703730567 nMgy/pixel, g=.002697207972. This is a
design-weighted estimate, not exact pixel mean. At r=23/23.5/24/
24.5/25/25.5/26 hypothetical number on retained mask is
2.985/7.498/18.835/47.310/118.838/298.508/749.817;
required integrated light relative to sampled mean r model
2.080/3.297/5.225/8.282/13.126/20.803/32.971 percent.
For point g-r=1.5, threshold5, number times new-match
fraction at r=23/23.5/24/24.5 is 2.963/6.733/7.220/3.079;
zero in sampled grid at r>=25 (not true zero detection
probability). These are conditional independent single-source
injection expectations, NOT observed counts, unique peak
counts, or a constraint on a real population. Overlap, blending,
selection, actual Tractor masking and signed sky excess matter.
No empirical LF or contamination fraction obtained.

Reproducibility (external):
benchmark_bk5n_sbf14b_completeness_audit.py SHA256
4f302aab8d14d79637fea3ce7657517086c48a1091ea52da22ba733e5f17b053;
BK5N_SBF14B_completeness_audit.json SHA256
10b691d5cd47e29a8fcc513d694b1c355a973d8ce5c69a4ea29a31c6b8e24c84.
Run python (without -O) script --root EVIDENCE --output NEW.json.
Repeat byte-identical. All strata curves, paired differences,
baseline-conditioned diagnostics, crossings and budget saved.
Next SBF14C: census unique peaks of exactly this detector on
fixed residual and matched controls, account for search area
and null peak statistics, then forward model multi-source
populations jointly with integrated light and spectral response.
No new science masks or adopted correction. Do not infer
Tractor completeness or use proxy detections as actual
catalogue removal probabilities. Photon noise and diffuse
model uncertainties remain open. Science HOLD.
