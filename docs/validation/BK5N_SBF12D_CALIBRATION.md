# SBF12D — differential-noise sensitivity and independent simulation banks

DIAGNOSTIC_NOT_ADOPTED. SBF12C commit 9c2bdde both CI workflows passed.
The SBF12B return archive hash is fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d.
Reopened the actual receipt; 64 held-out null spectra per brick/mask.
For pure noise the transformation (gg,rr,gr) -> (ag*gg,ar*rr,sqrt(ag*ar)*gr)
is exact for constant per-band power scalings. Same fixed metric, same
shared-noise nuisance if enabled, SBF12C audit projection implementation.
Recomputed ranks at 3x3 independent scale grids around unity.

| Half-width | Maximum rank, all rows | Maximum rank, common free noise |
| --- | --- | --- |
| 0 | 1/65 | 1/65 |
| .05 | 2/65 | 1/65 |
| .10 | 6/65 | 4/65 |
| .20 | 56/65 | 48/65 |

No new null draws in this sensitivity pilot; configurations and scaled
banks are dependent. These are illustrative grid envelopes, not calibrated
astronomical p-values or bounds for continuous nuisance ranges. The noise
scales are hypothetical, not empirically measured uncertainties. The
maximum rank is descriptive across configurations, not a combined test.
External 20% pilot receipt BK5N_SBF12D_null_rescale_pilot.json SHA256
1c7d6b558c89a185eba0ff52fa928446893af5d6dd2c16212756da62131ee884.

## Independent image-level banks (prepared, NOT RUN on actual input)

Use original SBF01 input and exact SBF12B receipt. Recompute and compare
observed spectrum, kernel arrays and both predicted noise spectra to
SBF12B, then keep masks and scene fixed. Seed 120410 with 16 independent
streams (brick, truth, split). Four truths: null, the two reference
SSPs from SBF11A, and the previous weak-g control. These are chosen
reference injections, not fits to the observed spectrum. Full bank per
brick: 2048/512 null calibration/test draws and 256/128 per nonzero
truth; 7424 base image-level draws across two bricks. Pilot: 64/32
per truth and brick (768 base draws). Both masks of each draw preserved.

Store ten signed quadratic spectral terms instead of rerunning FFT for
each of 25 paired noise-scale hypotheses (.8,.9,1,1.1,1.2 in each band).
For each mask, linear mean projection and Fourier transform of signal
and noise give the exact cross terms in their sum. Never clip signed
mixed terms. Every first draw of a split is compared to direct masked
spectra at nominal and differential noise. Local masked synthetic
fixture verified all 25 scales and PSD truth census; Python compilation
passed. The fixture does not exercise real scene, archive or full driver.
New full CI and actual local computation pending.

The bank stores both independent splits, masks and original observed
spectrum; SBF12B receipt supplies unchanged training covariance and
design. Keep signal/sky shapes fixed. No new FITS, PSF reconstruction,
photometric fitting or downloads. Real sky uncertainty, differential
noise shape, unresolved contaminants, photon noise and adaptive selection
are still not calibrated. No population rejection, distance adoption,
or independent continuous nuisance guarantee. The three nonzero truths
are insufficient for a composite population/distance confidence region.

Run from installed repo:
python scripts/benchmark_bk5n_sbf12d_calibration.py --sbf-inputs ORIGINAL.zip --recovery BK5N_SBF12B_RETURN.zip --output-dir EXISTING

Optional --pilot uses a separate output filename; it is a smoke check,
not the full bank. Return BK5N_SBF12D_RETURN.zip. No overwrite or new
directories. Next: independent receipt audit, null ranks by scale,
coverage and power at reference truths, then constrain nuisance
amplitudes from independent sky controls before adoption.
