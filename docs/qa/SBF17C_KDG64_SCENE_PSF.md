# SBF17C / KDG64 — DR9 scene closeout and DR11 PSF bridge

Actual KDG64_SCENE_RETURN.zip SHA256
cb6b93e3c5bd210f3e02af091f31457ebe317ab6dded39b8ae83613b28468e27.
scene-report.json SHA256 833ffc095378c0963025b28523ceb52837a5b9308a486889f2804a313015fdd7.
CRC, member hash/size, prior input ZIP, plan hash, settings and case identity
verified. Recomputed eight region count inequalities against prior per-band
usable counts and sampled areas; all NEXP pair sums match common-primary
counts. Four successful scene rows, elapsed 19.4327 s. Original byte hash
replay and cross-band WCS reported successful locally, not independently
reopened here. Tracked checkout clean, untracked status dirty. Scene receipt
runner_sha256 is the imported batch runner's hash, not the scene script;
add explicit scene_runner_sha256 for future receipts (no numerical change).
No retroactive alteration to receipt.

| Brick | target common valid | target common primary | sky common primary | sky tiles |
|---|---:|---:|---:|---:|
|1512p680|0|0|0|0|
|1515p677|1028318|1000376|685595|170|
|1518p680|3894|0|507455|130|
|1521p677|100846|27938|443018|104|

Main DR9 target common validity 99.8623%, (3,3) exposure pair 89.1378%
of common-primary target. Main catalogue 3505 rows, 1021 primary
within 330 arcsec (58 G2, one L3). Median PSFSIZE g/r at 90 arcsec
1.99994/1.56313 arcsec (205 entries). Formal sigma target .00194965/
.00404544 nMgy/pix. Raw target medians .00080282/.00164221; sky medians
.0000985113/.000200151 nMgy/pix. 404 raw flag-clear primary sky tiles,
not source-free or independent background measurements.
Nearest plausible extended target counterpart OBJID2871, SER/L3,
offset3.51838 arcsec, shape_r93.12975 arcsec, n2.15229,
e1 .2064811 e2 .2576650 -> q .503544; model fluxes1261.99146/
2455.70215 nMgy, g/r14.74736/14.02456 uncorrected. No identity
adoption or transfer of catalogue profile to SBF fit.

Use supported DR11 North native strict Gaia matcher rather than
reinterpret DR9 G2/FITBITS in an unvalidated release adapter.
DR9 retained as comparison; shared historical exposures, not
independent. DR11 coverage must be checked again. Same provisional
12 arcmin field, radii150/270/330. Explicit candidate 1515p677
only if per-band target footprint >=.95 and nonzero usable area;
no implicit fallback. PSF guard 270 arcsec (screening only).
New sbf_benchmark_psf.py verifies original hashes, runs scene
inventory on all candidate bricks and fits Moffat M1 core using
receipt-pinned DR11 Tractor seeing prior, gaia_strict, fixed
baseline recipe. Disjoint holdout QA and native kernels preserved.
PSF core not adopted; wings, spatial transfer, source partition,
photometry and SBF pending. No automatic use of DR9 kernel or
unpinned optional PSFSIZE map. No network in PSF executor.

Run plan --ids DEV-KDG64 --release dr11 --region north
--width-arcmin 12 --target-radius 150 --sky-inner 270 --sky-outer 330
--discover --output KDG64_DR11_plan.json, then existing run
--download --cache EXISTING --output KDG64_DR11_RETURN.zip.
Resource limits unchanged. Next:
python scripts/sbf_benchmark_psf.py --id DEV-KDG64 --brick 1515p677 --target-guard 270 --input KDG64_DR11_RETURN.zip --cache EXISTING --output KDG64_DR11_SCENE_PSF_RETURN.zip
Return final ZIP or input receipt if acquisition blocked.
Tests prepared, no new actual PSF or CI execution observed yet.
No new branches, main merge, or changes to numerical core.
