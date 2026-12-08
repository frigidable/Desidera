# SBF12J — independent null banks across observed sky PSD shapes

DIAGNOSTIC_NOT_ADOPTED / science HOLD. SBF12I commit 63b2b9b
both CI workflows in progress at preparation. Reopened actual SBF12B
and H ZIPs; CRC and SHA256 match. All eight real half-grid PSDs
reconstructed using factor a=sqrt(Pgg), b=Pgr/a (zero where a=0),
e=sqrt(max(Prr-b^2,0)); maximum absolute discrepancy 7.11e-15,
maximum relative to peak PSD 2.08e-16. No target pixel arrays here.

Full bank: 1024 calibration and 256 test independent draws per
brick/PSD, 10240 image-level null draws. Seed 120910, independent
streams across eight shapes and splits. Both masks paired on each
draw; 25 true noise scales via exact constant per-band quadratic
rescaling, no extra FFT. Pilot 64/32 per shape (768 draws).
Check frozen archive hashes, PSD factorization, self-conjugate column
symmetry, original observed spectra and all eight transferred target
noise means before simulating. Check differential scaling against
direct masked FFT on first draw per split. Store raw signed gg/rr/gr
spectra, not only ranks. Source pixel inputs remain on local machine.

Reference statistic predeclared: eight free-noise configurations
(brick x mask x shrinkage), reference mean from L32 cosine for that
brick, fixed original SBF12B training covariance, common nonnegative
noise nuisance. Use same reference statistic on observation and
every true shape/scale hypothesis, including both sky bricks.
Take maximum conservative rank across hypotheses per statistic.
No combination of dependent configuration p-values. Null control
cal/test exchangeable only under included stationary Gaussian
hypotheses. Finite grid, not continuous nuisance bounds; no independent
sky-to-target validation. Minimum rank 1/1025. Test false positive
rate on independent draws at all included nulls. The full family
is deliberately retained despite better external prediction of
L32 cosine. Do not choose a shape by target signal or TRGB.

No new stellar injections: null calibration first, then decide on
signal-dependent banks. Power and coverage from SBF12E cannot be
transferred to new PSDs. No production change, new FITS, refit, or
new masks. The driver and new CI tests have not yet been executed
on the original local inputs. Actual factorization check above was
performed on the returned SBF12H arrays in a separate local calculation.

Run:
python scripts/benchmark_bk5n_sbf12j_null.py --sbf-inputs ORIGINAL.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --output-dir EXISTING

Optional --pilot creates a different filename. Return BK5N_SBF12J_RETURN.zip.
