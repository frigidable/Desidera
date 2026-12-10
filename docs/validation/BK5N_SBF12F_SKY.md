# SBF12F — guarded spatial sky-spectrum transfer diagnostic

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for SBF12E
commit babff57 succeeded. Reopened the actual SBF12E audit JSON:
18/25 scale pairs pass p<=.05 in all eight free-noise configurations,
13/25 in all 16. All five diagonal common-scale pairs pass in all free
rows; worst p=2/2049. Worst differential case (ag,ar)=(1.2,.8),
max free p=.753050. At (1.2,1) max free p=.059541, whereas (.9,1.1)
and (1.1,.9) both pass. No continuous ratio threshold inferred.

The original SBF01 export retains IVAR, safe support, fitted group
labels, NEXP, residuals and WCS for both sky pieces in each band.
The source SHA256 is enforced. Band shape, brick and celestial WCS
agreement checked (5x5 grid, 1e-4 pixel tolerance). Same historical
IVAR-standardized residual and NEXP 3/4 selection. Original sky pixels
were used in the global scene fit: held out here only from estimating
the lag covariance. No independent observation or sky-fit validation.

Use non-overlapping 128x128 tiles, 256x256 groups (edge groups can
be partial), no partial 128 tiles. For each group, omit it and one
whole tile around it (128-pixel guard) from training. Require at least
four eligible training tiles per auto and common cross channel,
10% mask occupancy and at least 100 training pairs per lag.
Record insufficient support rather than removing the guard. Training
uses historical 16-pixel lag estimator, auto clipping and renormalization,
signed cross clipping to PSD. Evaluate on common support; pad to
512x512, mean project, evaluate exact expected masked spectra from
the trained stationary covariance with same window. Compare 8 selected
frequency bins, weighted by original Fourier mode counts, not assuming
independence of zero-padded modes. Per-group spectra pooled with pixel
weights; store every evaluated tile, fold, training and heldout census,
auto scale ratios, ratio of scales g/r, bin residuals, and signed cross
excess normalized by predicted auto powers (not a cross-power ratio).
Groups share training data; not IID. The two bricks may overlap.

Local executed synthetic fixture (seed 22, 768x768, correlation .3,
random 12% band mask): all nine groups and 36 tiles evaluated, guard
verified, median auto scales 1.00317039 and 1.00411723; ranges
.97355303–1.02117716 and .96654422–1.02501592. Analytic white-noise
masked expectation matched to 1e-12. Python compilation passed.
Full driver on real arrays, WCS check, exact new CI not yet run.
No measured nuisance range yet. In particular spatial transfer of
external sky to galaxy, target photon noise, coadd variation and
residual contaminants remain unresolved.

Run in installed repository:
python scripts/benchmark_bk5n_sbf12f_sky.py --sbf-inputs ORIGINAL.zip --output-dir EXISTING

Return BK5N_SBF12F_sky_audit.json. No downloads, overwrite, new
photometry, change to masks or new directories. Do not narrow the
SBF12E grid automatically based on min/max fold ratios. First audit
number of usable groups, residual spectral shape, spatial coverage,
and correlation, then determine what nuisance hypotheses are supported
by external sky and what target-transfer error is still unbounded.

## Windows serialization correction

The user executed SBF12F at 1291e6c. Both numerical sky-piece audits
returned to main; JSON serialization then raised TypeError for a NumPy
int64 in training_eligible (sum of NumPy boolean comparisons). The
partially written output must be preserved under a different filename.
Convert comparisons to Python bool before summing. Serialize the entire
report with allow_nan=False before exclusively opening the output.
Regression tests now exercise serialization of the full synthetic blocked
result, failure before file creation, and refusal to overwrite existing
files. No numerical method, selection, or science status changed.
Both CI workflows for 1291e6c passed; corrected commit CI pending.
Real sky results have not yet been received; do not interpret the failed
write as a completed measurement. Rerun with the same frozen input.
