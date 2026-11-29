# DB01 — KDG 61: native Legacy photometry benchmark

Status: **NOT_RUN / DIAGNOSTIC_NOT_ADOPTED / SCIENCE HOLD**.
Development sample, field group M81. Protocol initialized 2026-11-29.
Source baseline: science/ngc2146sat at 01670fbee0eb46cd7f0a9f643e1f8ba88a3f4c97 (main at 14efa460a47fd8186d142d8ce628889e8d5a39e6).
No changes to numerical code or NGC2146sat products.

## Identity and independent reference

- KDG 61 (KDG 061), ICRS/J2000 RA 149.261250 deg, Dec +68.591667 deg (09:57:02.7, +68:35:30).
- Input sample: DESIDERA_benchmark_24.csv, DB01, development, regular (working label; verify outer structure).
- Carlsten et al. 2019, ApJ 879, 13, https://doi.org/10.3847/1538-4357/ab22c1, arXiv HTML https://arxiv.org/html/1901.07575, Tables 1/2: D=3.66 Mpc; i-band central SB 23.9 +/- 0.1 mag/arcsec^2; Sersic effective radius 35.3 arcsec; g-i=0.39 +/- 0.10; M_i=-12.6 +/- 0.1 mag. Distance and radius uncertainties and precise radius/color conventions remain to be reconciled. CFHT program 06AF19 (Ibata), G.MP9701 and I.MP9701; i exposure 20003.1 s. Values verified against arXiv HTML, not journal table. Do not use as fit priors or acceptance targets.
- Kim & Lee, ApJ 923, 152, https://arxiv.org/html/2110.02522, Tables 1/2: D_TRGB=3.63 +/- 0.10 Mpc; HSC exposure g/i=13336/13654 s; SBF-region (g-i)_0=0.76 +/- 0.03 (not a total color; do not subtract the CFHT total color as an algorithm bias). Distances may share underlying TRGB observations.
- Okamoto et al. 2019 ApJ 884, 128, https://arxiv.org/abs/1909.12997: resolved stellar population/structural comparison; reconcile tracer, model and radius conventions before quantitative comparison.
- Makarova et al. 2010 MNRAS 406, 1152, https://academic.oup.com/mnras/article/406/2/1152/1001553 ; Croxall et al. 2009 ApJ 705, 723, https://doi.org/10.1088/0004-637X/705/1/723. A projected ionized region is kinematically distinct from the galaxy; investigate separately, do not blindly include in target flux or mask all resolved stars.
- Native Legacy North BASS g/r and MzLS z expected from position; DR9 or DR11 North lineage and actual coverage not verified. No native i assumed. Viewer (preview only): https://www.legacysurvey.org/viewer?ra=149.261250&dec=68.591667&zoom=13&layer=ls-dr9.

## P0 — dataset and reproducibility

Use the headless CLI and archive download workflow; GUI is optional and not required. No implicit FITS downloads. Start with DR11 North if the native quartet exists and is suitable; record underlying release lineage; DR9 North fallback is not independent. Discover all intersecting bricks, inspect full native frames and choose adequate support rather than assuming one brick. Initial target-centered diagnostic field 424 x 424 arcsec (~12 times reference Re across, a planning value only). Use full brick/adjacent valid regions for PSF stars and background/control selection; expand if sky guard fails.

For each band record IMAGE, INVVAR, NEXP, MASKBITS (shared if appropriate), Tractor catalog; original local path, URL, SHA-256, header units, WCS fingerprint, release/region/brick, dimensions, exact footprint, mask semantics, per-ring coverage and NEXP strata. Check aligned grids and actual positive IVAR/NEXP, hard exclusions, source shredding, no missing pixels treated as zero. Keep FITS immutable and outside Git. Record environment, exact commit, configuration, random seeds and manual edits. No image download or local FITS inspection performed at initialization.

### Headless P0 execution (Windows PowerShell)

From the existing repository checkout on science/kdg61, run:

```powershell
python -m pip install -e ".[exact]"
python scripts/benchmark_preflight.py --ra 149.261250 --dec 68.591667 --width-arcmin 7.0666666667 --release dr11 --region north --bands g r z --target-radius 140 --sky-inner 160 --sky-outer 210 --directory "..\KDG61" --download
```

The directory is a suggested archive root; use the existing KDG61 data root if one exists. The three circular radii are provisional coverage triage only, not adopted galaxy geometry or background-fit masks. The script uses existing survey discovery, original-product transfer and per-pixel coverage functions. Explicit invocation permits catalog retrieval; --download permits FITS downloads. Omit --download to inspect existing files. Candidate manifests and reports have unique timestamps; reused FITS are not claimed identical to remote originals. No automatic science brick selection, PSF fitting, sky adoption, flux measurement or science acceptance. P0 implementation is not yet executed on real KDG61 data; no new scientific tests have been run. Exit 2 indicates incomplete evaluation, while exit 0 does not mean good science coverage. Review the reports before the next stage.

## P1 — baseline (freeze before comparison)

Use existing native science APIs, not object-specific replay scripts or NGC2146sat constants. Confirm NGC2146sat regression on local archived products where available. Start g/r individually and on exact common support; include z only after independent coverage/PSF/sky gates. Fit geometry independently of literature: centre, q, PA east of north, uncertainty and radial variation. Source classes: instrument defects; foreground/background; probable galaxy members; ambiguous sources; projected ionized region. Retain signed pixel flux. Construct empirical PSF per band, disjoint training/holdout and local transfer diagnostics; do not adopt failed PSF or relax a gate merely to obtain a flux. Inspect native sky with target guard, compare constant and plane on held-out background sectors, audit large-scale structure and scattered light. Do not infer recovery of upstream sky-subtracted light.

Use reviewed geometry, observed ring/sector flux, signed CoG, explicit coverage, finite PSF response, covariance from real blank sky/blocks, and fit conditional Sérsic model via native_annular_diagnostic.py and related modules. Compare measured aperture flux, profile integration and model-extrapolated totals separately. Record q, PA, Re semimajor and circularized (where applicable), n, mu0, m_ap, m_tot if identifiable, matched-aperture colors, sky/model sensitivity, conditional covariance, model extrapolated fraction and status. Do not rescale covariance simply to make reduced chi-square unity. Keep model and observed flux separate; report failure or bound when warranted.

## P2 — external and internal validation

Freeze baseline configuration and results before inspecting residuals relative to literature. Compare compatible aperture, extinction, filter response and radius definitions only; CFHT/HSC i is not Legacy z or r. Prefer independent CFHT/HSC image remeasurement using matched apertures when available; any synthetic filter mapping must include population-dependent uncertainty. Published HSC SBF-region colors and resolved-star structural radii are separate comparators. Record raw and homogenized differences with reference errors and covariance where justified. Missing errors mean no standardized residual, not zero error.

Run predeclared sky, mask, PSF and radius sensitivity cases; reserve spatial holdout sectors/outer rings and nonoverlapping controls including sky footprints. Begin injection/recovery on real blank regions with known flux, radius, q, n and colors; predeclare grid and seeds before runs. Coadd injections test downstream recovery only. Record bias, scatter, empirical interval coverage, failure rate; individual galaxy agreement does not establish general accuracy. No numerical pass/fail tolerances set from DB01 literature values; calibrate development gates before untouched object-level holdout.

## Deliverables and status

- P0 dataset manifest and FITS QA: NOT_RUN
- NGC2146sat regression at baseline: NOT_RUN in this session
- P1 DESIDERA photometry and diagnostics: NOT_RUN
- P2 independent comparison/injection recovery: NOT_RUN
- CI and local scientific tests: NOT_RUN in this session
- Scientific adoption: HOLD

Keep shared algorithm fixes small, tested and separately reviewed before propagation to subsequent galaxy branches. Keep DB01-specific settings and evidence separate from generic defaults; never merge main automatically. DB02 and later branches are not created yet.
