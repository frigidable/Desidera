# DB01 — KDG 61: native Legacy photometry benchmark

Status: **DEVELOPMENT COMPLETE_WITH_LIMITATIONS / INJECTION ACCURACY NOT PASSED / UNCERTAINTY CALIBRATION HOLD / SCIENCE HOLD**.

Read the [consolidated P7 report](DB01_KDG61_FINAL_REPORT.md), [evidence ledger](DB01_KDG61_EVIDENCE.csv) and [programme registry](BENCHMARK_PROGRAM.md) for the current case status. This document preserves dated experimental records and initialization plans; historical NOT_RUN labels are not current status. The literature-only comparison decision supersedes any earlier proposal for new CFHT/HSC imaging.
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

## 2026-11-30 checkpoint — widefield injection recovery

Evidence: `benchmark-wide-injection-20261130T142905353469Z.zip`,
SHA256 `34dbf39f7ede55ac7dfcf0b1d6854b9420ad755273723e3b35bb3a6b387cdac1`;
member `wide-injection.json`. Executed on clean commit
`083ed72fa67147720b7c8aa72943460ff604c47f`; receipt records originals unchanged.
The archive is local to the benchmark data root, not committed to Git.
This checkpoint supersedes initialization NOT_RUN statuses only for the diagnostics actually executed.

- P0: DR11 North five-brick gr widefield data, 40 original product fingerprints verified by run. DR9/DR11 North are not independent; z remains on diffuse-profile anomaly hold.
- P1/P2 diagnostic work: finite Moffat core hypotheses, spatial sky holdouts, environment-aware M81 mask stress, frozen geometry, native signed annuli through 300 arcsec. No adopted PSF, calibrated noise covariance, physical source membership or total magnitude. Outer catalogue masks flatten the observed growth but remove substantial area; this is not evidence of an asymptote.
- P5: 20 frozen positions, 4 blocked by target guard, 16 scene footprints evaluated; two blocked by coverage even with baseline Gaia masks. 128 truth/mask/radius configurations among the 16 positions: 72 coverage blocked (64 outer masks, 8 baseline), 56 evaluated. Three fit modes per evaluated configuration: 56/56 signal-only interior full rank, 88/112 real-background interior full rank, 24/112 blocked. No replacement positions.
- Signal-only maximum absolute magnitude error 4.925e-6 mag; same synthetic core and known geometry in generation and recovery. Numerical closure, not independent validation.

Truth cases: extended (Re=57 arcsec, n=1, q~0.5615), Subaru-shape (Re=81.6 arcsec, n=.4, q=.72); both g=15.05, r=14.36.
Below, signed median recovered-minus-true magnitudes and fractional Re errors among interior full-rank real-background results only. Joint pass uses the previously proposed engineering targets: abs(delta m) <= .10 in both bands, abs(delta color) <= .05, abs(relative Re error) <= .10 in both, abs(delta n) <= .15 in both. Denominator 14 includes failed fits, excludes positions blocked by coverage; these are exploratory development targets, not calibrated acceptance gates.

| Truth | Radius | Sky | Interior / attempted | Median dm g,r | Median relative Re g,r | Joint pass / attempted |
|---|---:|---|---:|---|---|---:|
| extended | 110 | zero | 14/14 | -.1221, -.1494 | .0780, .1015 | 2/14 |
| extended | 110 | local | 14/14 | -.1388, -.1432 | .1090, .1207 | 1/14 |
| extended | 180 | zero | 13/14 | -.1872, -.2347 | .1623, .1666 | 1/14 |
| extended | 180 | local | 13/14 | -.2198, -.2112 | .1725, .1697 | 0/14 |
| Subaru-shape | 110 | zero | 8/14 | -.1698, -.2025 | .0377, .0689 | 0/14 |
| Subaru-shape | 110 | local | 7/14 | -.1815, -.2096 | .0285, .0437 | 1/14 |
| Subaru-shape | 180 | zero | 10/14 | -.2476, -.2843 | .1316, .1508 | 0/14 |
| Subaru-shape | 180 | local | 9/14 | -.2563, -.2558 | .1346, .1523 | 0/14 |

Median retained injected flux between 110 and 180 arcsec (g; r agrees to rounding): baseline Gaia 98.33% for both truths; outer 3 FWHM 72.02/72.22%; outer 6 FWHM 33.36/34.63%. Calculated over all 16 scene footprints relative to direct unmasked finite-core signal. All 64 outer-mask 180 arcsec fits blocked by coverage. No total flux recovery claimed from these masks.

Decision: preserve DB01 as development failure for current asymptotic accuracy. Do not apply a median injection bias correction to the galaxy, tune on Subaru radius, adopt a hard 140 arcsec truncation, or add King/second Sersic components merely to absorb scene contamination. Do not loosen coverage. Next development priority: source-aware forward modeling or robust spatial estimation on fixed native support, with synthetic response evaluated under the identical estimator and independent spatial tests. Rerun a frozen comparator and assess bias and failures on new prespecified controls, not just improve the already inspected sample. Independent integrated-light CFHT/HSC comparison remains outstanding. Resolved-star radii are a different tracer, not exact integrated-light truth. Existing conditional PSF/covariance and shared coadd exposures limit the interpretation of injection success; no upstream CCD reduction, PSF recovery, geometry inference or source shot noise in injections. NGC2146sat regression and untouched object-level holdout remain outstanding. No scientific adoption.

## 2026-11-30 checkpoint — freeze source-stratified spatial candidate

Evidence: `benchmark-stratified-injection-20261130T145226428896Z.zip`,
SHA256 `281b64bfbe994582865e38ff0284a3533c3901a004bb002c6d4843bdc4dbf953`,
member `stratified-injection.json`. Clean commit
`baa05c39c8816fc5fc8a52760ab8814415339482`; originals unchanged according to receipt.
P5.2 frozen comparator: spatial-injection parent from commit f229443;
both comparator and candidate recipes available in the stratified receipt.

Replay cohort: 20 planned positions, 4 blocked by target guard, 16 scene footprints evaluated.
Eight truth/radius configurations blocked by coverage, 56 eligible. For each of the
112 eligible real-background trial/mode combinations (both truths, both radii,
zero and local constant), successful interior full-rank and joint-engineering-pass
counts respectively:

| Estimator | Interior / attempted | Joint pass / attempted |
|---|---:|---:|
| Annular GLS (previous checkpoint) | 88/112 | 5/112 |
| Spatial linear | 95/112 | 11/112 |
| Spatial joint soft-L1 | 110/112 | 30/112 |
| Source-stratified spatial linear | 93/112 | 11/112 |
| Source-stratified spatial joint soft-L1 | 110/112 | 48/112 |

Paired spatial robust vs stratified robust: 110 trials interior in both; 105/110
have lower mean absolute g/r magnitude error with stratification. Median of this
per-trial mean absolute error changes from 0.126666 to 0.093221 mag.
Joint-pass transitions across 112 attempted: 28 both, 20 new-only, 2 old-only,
62 neither. No uncertainty intervals inferred by treating repeated truths/modes
as independent.

| Truth | Radius | Sky | P5.3 median dm g,r | P5.3 joint pass |
|---|---:|---|---|---:|
| extended | 110 | zero | -.0400, -.0471 | 13/14 |
| extended | 110 | local | -.0712, -.0412 | 10/14 |
| extended | 180 | zero | -.0766, -.0901 | 8/14 |
| extended | 180 | local | -.1236, -.0965 | 4/14 |
| Subaru-shape | 110 | zero | -.0922, -.1141 | 5/14 |
| Subaru-shape | 110 | local | -.1325, -.0917 | 4/14 |
| Subaru-shape | 180 | zero | -.1020, -.1277 | 2/14 |
| Subaru-shape | 180 | local | -.1479, -.1466 | 2/14 |

Additional-center cohort: five planned positions, one target-guard block, four
scene footprints evaluated; only one position (1498p685, 1800,1800) passes
coverage for the four truth/radius configurations. P5.3 robust joint pass 2/8
versus P5.2 3/8. Both 110 arcsec zero-sky truths pass P5.3. Insufficient independent
evidence. All 120 signal-only P5.3 fits (two estimators, 60 eligible truth/radius
configurations across both cohorts) pass; max abs(dm) 4.910e-6 mag.
Conditional numerical closure, not independent science accuracy.

Freeze P5.3 candidate and P5.2 comparator at baa05c3: 64-pixel native tiles,
partition by union of ordinary local catalog disks max(3 reference FWHM, 3 shape_r)
capped at 30 arcsec, all original observed support retained, joint gr soft-L1
c=2, fixed diagonal scales and area-fraction weighting as implemented,
no retuning on new fields. No science adoption, no generalization claim.
Within-tile cross-stratum covariance and correlated coadd noise are not calibrated.
No correction of real target totals based on median injection bias.

### P5.4 — predeclared external-field transfer test (NOT_RUN)

Before any data inspection, nominate four DR11 North control coordinates (ICRS deg):
(144.261250,68.591667), (154.261250,68.591667),
(149.261250,66.591667), (149.261250,70.591667).
These deterministic offsets are sky-position controls, not known empty fields or
independent object-level holdouts. Discover intersecting native bricks via
benchmark_preflight.py with width 0.1 arcmin, gr, target radius 140, sky 160–210,
explicit download to existing DB01 data root. Preserve all receipts and candidate
bricks; no replacement based on image brightness or recovery. Exclude overlaps
with development brick IDs, deduplicate identical control brick IDs before
fitting. Record actual WCS separation, coverage, exposure lineage where available.
Freeze four native centers (810,810), (2790,810), (810,2790), (2790,2790)
per unique control brick; same 210 arcsec crop half-width, original geometric
coverage gates, same two truths and both fit radii/sky modes; all failures reported.
Use the same synthetic core and reference scale hypotheses for direct transfer
comparison; do not claim local empirical PSF or covariance calibration.
No parameter changes or location replacement after results are seen.
Compare P5.2 and P5.3 with paired errors and joint pass counts by field, retaining
blocked-position denominators separately. Different sky areas do not guarantee
independent exposures or calibrated uncertainties. External-field measurement
driver remains to be implemented after the input receipts are available.
Science HOLD until scene, covariance, PSF and independent integrated-light
validation requirements are satisfied.

## 2026-11-30 checkpoint — P5.4 external-field transfer completed

Evidence: `benchmark-external-transfer-20261130T151801260473Z.zip`,
SHA256 `6a7424b53d3f035447a3812882d3bf45ffdc89febf05268bf83c3896aaa7c162`,
member `external-transfer.json`. Clean run a15d2e70063ae0264e9f241b6f8e579da541c006.
Frozen estimator baa05c39c8816fc5fc8a52760ab8814415339482, blob
47ea0675aa2533349d66456f1205f369bab2a88f. Original 32 products unchanged according to receipt.
All 16 predetermined positions evaluated; 15/64 truth/radius configurations
coverage-blocked, 49 eligible; 49/49 signal-only fits per estimator interior,
maximum absolute magnitude error 4.909422e-6 mag across both.
Real-background attempts per estimator: 98 (49 configurations times two skies).

| Field / brick | Attempted | Interior P5.2/P5.3 | Joint pass P5.2/P5.3 | Paired improvement | Paired median mean absolute g/r dm P5.2/P5.3 |
|---|---:|---:|---:|---:|---:|
| C01 / 1444p685 | 18 | 17/16 | 7/7 | 15/16 | .0672/.0513 |
| C02 / 1539p685 | 24 | 24/24 | 2/7 | 22/24 | .1369/.1024 |
| C03 / 1491p665 | 24 | 24/24 | 7/9 | 24/24 | .1452/.1115 |
| C04 / 1491p705 | 32 | 30/30 | 4/9 | 30/30 | .1263/.1050 |
| Overall | 98 | 95/94 | 20/32 | 91/94 | .1343/.1009 |

Joint pass transitions: 18 both, 14 P5.3 only, 2 P5.2 only, 64 neither.
Median paired absolute error decreases by approximately 25%.
P5.3 zero-sky extended 110: 9/12 joint pass, median dm g/r -.0643/-.0764.
P5.3 zero-sky Subaru-shape 110: 3/13 joint pass (11 interior),
median dm -.0839/-.1156. At 180, zero-sky extended 3/11 and Subaru 2/13.
Four distinct fields, position separations 1.639–2.166 degrees from target.
Repeated trials are not independent; exposure independence not proven.
Transfer of relative advantage supported on all four fields; absolute accuracy
not demonstrated across both truth families. No adoption of an asymptotic
magnitude, uncertainty interval, local PSF, or correction to real galaxy by
subtracting median injection bias. Freeze both estimators unchanged.
Next: target-only fixed-support conditional diagnostic at 110 arcsec, compare
P5.2 and P5.3 on replayed native gr annular support, with primary ownership,
frozen median/fixed geometries, zero and widefield constant sky stress.
Separate model-derived total from observed signed flux; no new model selection
or target-specific tuning. The source partition does not prove membership.
Keep science HOLD; independent integrated-light and covariance validation remain.

## 2026-11-30 checkpoint — target catalogue partition saturation

Evidence: `benchmark-target-partition-audit-20261130T152604054812Z.zip`,
SHA256 `162792f08511f873dec97c21d906b6276e416883ee07133145d1522fbb628a53`,
member `target-partition-audit.json`; clean f7c00e448fe68e6e89e217ce0c91e77616a568c0.
The receipt confirms original files unchanged, target partition and native support replay,
and signed flux closure. Parent target receipt SHA256
`effc2e7991d6ae0dc4e663c493ec82806cfd508c00c1a3167389c9de80f0c12a`.
No new fit in this audit.

Median free geometry, Gaia astrometric mask and primary ownership, a <=110 arcsec:
310022 observed pixels, 303089 inside ordinary catalogue disk union, 6933 outside
(97.7637% saturation). Signed observed flux g/r 821.993218/1552.886713 nMgy;
inside union 795.556083/1502.798813, outside 26.437136/50.087901. These
are observed scene fluxes, not fluxes of physical source classes. Mean disk
multiplicity 3.9092, 90.0975% of support covered by >=2, 57.9662% by >=4.
243 intersecting catalogue rows (218 centroids inside ellipse); types PSF 83,
REX 113, EXP 20, DEV 20, SER 7. REX union covers 82.5622%; 16 capped 30-arcsec
disks cover 77.1829%; 240 rows without reference IDs cover 97.7637%.
Group unions overlap and are not additive. The sole excluded reference row is
target SGA L4/5054042 (OBJID 2309). Complete coverage at a=0–25 and 65–100 arcsec.
Catalogue fragmentation is plausible; physical membership not established.
P5.3 degenerates towards P5.2 when almost all pixels occupy one stratum.
Frozen-catalogue coadd injections do not simulate detection/deblending of the
injected galaxy, so external transfer is not validation of this failure mode.

Target conditional P5.3, median geometry, Gaia mask, zero additional sky:
g/r model AB 14.962/14.261, Re major 65.60/65.11 arcsec, n 1.118/1.115,
g-r .701, no extinction correction. 18/24 target fits interior, six coverage
blocked; no adopted model total. The model and observed aperture flux are
distinct. Prior CFHT discrepancy remains unresolved; confirm filter and
radius conventions, publication version and extinction before interpreting.
Do not retune on the published values or remove all catalogue detections.
Future generic saturation diagnostics should report support fraction,
multiplicity, radial and block-level degeneracy; no universal threshold adopted.

### P6.3 — independent imaging discovery (NOT_RUN)

Carlsten et al. 2019, arXiv:1901.07575v1, sections II and III.1 and Appendix B,
explicitly avoid standard MegaPipe stacks for LSB/SBF and perform own sky
subtraction and stacking from Elixir CCD frames. Therefore standard MegaPipe
is a secondary diagnostic, not equivalent to their processed images.
Search CADC collections CFHT and CFHTMEGAPIPE around the target with radius
0.18 deg; preserve metadata without implicit image downloads. Locate program
06AF19 (Ibata), g/i filters and actual exposure footprints; verify archived
calibration, exposure lineage, sky subtraction and mask/weight products before
selecting data. The cited i exposure 20003.1 s is from the preprint table,
not a verified archive census. Prefer publicly available author-reduced images if obtainable. If unavailable,
record this limitation; do not reproduce the Elixir reduction. No external
images acquired or final literature photometry accepted in this checkpoint.
Science HOLD and z HOLD unchanged.

### P6 scope decision — public third-party products only

User-directed scope restriction: DESIDERA development and primary photometry
remain on DESI Legacy Surveys products. Independent validation uses published
photometry and, where useful, existing publicly released calibrated/stacked
third-party images (e.g. CFHT MegaPipe, public HSC products, or publicly released
author LSB stacks). Matched-aperture measurements on existing calibrated images
may be used as diagnostic comparisons. Do not develop or perform a separate
CFHT/Elixir or other third-party raw/individual-exposure reduction, calibration,
background-removal pipeline, or stacking workflow. Discovery metadata may be
used for provenance only. No download of individual CFHT exposures for reduction.
The previously suggested P6.4 independent Elixir reduction is cancelled.
Standard public MegaPipe images cannot be treated as equivalent to Carlsten's
custom LSB stacks; if compatible external photometry cannot be established,
report the discrepancy and the limitation rather than tuning to agreement.
The existing target and injection evidence, frozen estimators, and science HOLD
are unchanged. No numerical changes in this scope update.

### P6 scope decision — literature-only external photometric comparison

User-directed decision superseding the optional third-party imaging workflow above:
stop the MegaPipe cutout retrieval and do not require new CFHT/HSC images or
measurements on them for DB01 or the standard DESIDERA benchmark. Retain the
public-image retrieval script and discovery receipts as optional historical
 diagnostics, not required workflow stages. No claim of successful cutout retrieval.
External reference values shall come from published tables, catalogues and
associated machine-readable data, with exact bibliographic provenance, bandpass,
AB/Vega system, extinction convention, distance where relevant, aperture/model
and major-axis versus circularized radius definitions, uncertainties and tracer.
Do not equate resolved-star structure with integrated-light structure or force
agreement by tuning to literature. Compare like quantities where possible;
flag non-comparable parameters, discrepancies and missing uncertainties.
P6.3 becomes literature reference audit; P6.4 comparison; P6.5 DESIDERA-only
uncertainty assessment; P7 benchmark report. No further external FITS downloads
required. Existing frozen estimator, evidence, z HOLD and science HOLD unchanged.

## P6.3 — literature reference audit, 2026-11-30 (PARTIAL_COMPLETE)

No additional external images or reductions. Search aliases KDG61, KDG 061,
K61, KK81 and LEDA 29231. Keep original published photometric quantities and
do not count literature compilations as independent observations. Direct rows
from the following sources were inspected as available in accessible article
text / preprints. Older ground-based rows below were transcribed from the
discussion in Karachentsev et al. (2000), not independently retrieved from all
original papers. Missing individual uncertainties remain missing.

| Reference and provenance | Tracer / convention | Native published values |
|---|---|---|
| Karachentseva et al. 1984, as cited in Karachentsev et al. 2000, A&A 363, 117, pp. 121–122 | photographic Tautenburg | B_T=14.9, V_T=14.3, mu_B(0)=24.4, h=33 arcsec |
| Karachentseva et al. 1987, same secondary source | photographic BTA | B_T=15.6, mu_B(0)=24.4 |
| Johnson et al. 1997, same secondary source | isophotal CCD, limits 26–26.5 mag arcsec^-2 | V=15.68, R=15.10, I=14.64; NOT asymptotic |
| Bremnes, Binggeli & Prugniel 1998, A&AS 129, 313; values cited in Karachentsev et al. 2000 | OHP CCD B/R | B_T=15.25, R_T=13.69, mu_B(0)=24.7, h=32 arcsec |
| Karachentsev et al. 2000, A&A 363, 117, Table 1 | HST/WFPC2, circular aperture photometry, field-size caveat | V_T=14.2, (V-I)_T=1.4, mu_V(0)=23.5, h=32 arcsec, A_V=.23, DM_0=27.78; Table 3 M_V=-13.8 |
| Sharina et al. 2008, MNRAS 384, 1544, Table 1, HST | Johnson–Cousins V/I; finite Dlim=2.69 arcmin | V_L=14.98, I_L=13.92, Re=48 arcsec, h=29 arcsec, mu_V(0)=24.00+/-.06, mu_I(0)=22.96+/-.09, effective (V-I)=1.04, A_V=.24 |
| Sharina et al. 2008, Table 2, SDSS | g/r observations transformed to Johnson–Cousins B/R, finite Dlim=2.69 arcmin | B_L=15.66, R_L=14.50, Re=49 arcsec, h=29 arcsec, mu_B(0)=24.81+/-.07, mu_R(0)=23.44+/-.06, effective B-R=1.18 |
| Makarova et al. 2010, MNRAS 406, 1152, Table 1 | compiled total B/R from Bremnes, mu_V and V-I from Sharina; q from Karachentsev 2004 | B_T,0=14.93, (B-R)_T,0=1.44, (V-I)_e,0=.94, mu_V(0)=23.76, q=.58, E(B-V)=.072; independent TRGB DM_0=27.77+/-.04, D=3.58+/-.07 Mpc |
| Carlsten et al. 2019, ApJ 879, 13; arXiv:1901.07575v1 Table 1, section 3.1 | CFHT integrated Sersic, g shape then i normalization, AB extinction-corrected | D=3.66 Mpc, Re=35.3 arcsec (axis convention not explicit in inspected text), mu_i(0)=23.9+/-.1, g-i=.39+/-.10, Mi=-12.6+/-.1; derived g0=15.6074 and i0=15.2174 at DM=27.8174 |
| Okamoto et al. 2019, ApJ 884, 128; arXiv:1909.12997 Tables 2–3 | completeness-corrected resolved RGB density, luminosity reconstructed from stars | Rh=81.6+/-.6 arcsec, n=.40+/-.01, h_exp=44.4+/-2.4 arcsec, King Rc=66+/-12, Rt=318+/-24 arcsec, q=.72, PA=53.1 deg; D=3.60+/-.43 Mpc, MV0=-13.38+/-.52, (V-I)0=1.36+/-.22 |

Sources:
- https://cdsarc.u-strasbg.fr/vizier/ftp/vizier/aa/papers/0363001/2300117.pdf
- https://academic.oup.com/mnras/article/384/4/1544/959646
- https://adsabs.harvard.edu/pdf/2008MNRAS.384.1544S
- https://academic.oup.com/mnras/article/406/2/1152/1001553
- https://arxiv.org/pdf/1901.07575 (served draft v1; journal table not retrieved)
- https://arxiv.org/pdf/1909.12997
- https://doi.org/10.3847/1538-4357/ab44a7

Sharina et al. section 2.2 uses both circular and elliptical isophotes;
the exact KDG61 radius-axis convention requires confirmation. Integrated
V/I magnitudes are finite-aperture values, not total flux. Their large-galaxy
radius/scale uncertainties can reach ~30%; quoted central-SB fit errors are
not full systematic uncertainties. SDSS B/R values are not raw Sloan g/r.
Makarova's background galaxy near the center and projected HII knot are
physically relevant contaminants (HII coordinates J2000 09:57:07.48 +68:35:53.9);
the central GC is a different object, not automatically a foreground star.

Potential additional references not yet numerically audited: Cook et al.
2014 MNRAS 445, 881 (VizieR J/MNRAS/445/881, tables 2–4, optical R25 / IR /
UV matched apertures; AB ugriz where available); Carlsten et al. 2021 ApJ
922, 267 (J/ApJ/922/267), 2022 ApJ 933, 47 (J/ApJ/933/47), inspect
actual rows and photometry origin before using. Direct CDS row retrieval
failed in this session. Carlsten et al. 2021 ApJ 908, 109 explicitly reuses
Okamoto et al. for KDG61, MV=-13.4; not an independent luminosity.
Kim & Lee 2021 ApJ 923, 152 is SBF-region photometry, not necessarily
global colors. Chiboucas et al. 2013, AJ 146, 126 also warrants checking
row provenance. No additional unverified numbers adopted. Some PDF
screenshot requests failed; textual table extraction available, visual
cross-check and Carlsten journal-version row still pending.

### P6.4 — conditional comparison from existing target receipt (PARTIAL_COMPLETE)

Input: benchmark-spatial-target-20261130T152209793543Z.zip,
SHA256 effc2e7991d6ae0dc4e663c493ec82806cfd508c00c1a3167389c9de80f0c12a.
Frozen median_free / gaia_astrometric / P5.3 / zero, no extinction:
m_g=14.9618293, m_r=14.2608763, g-r=.700953,
a_e=65.60318/65.11234 arcsec, n=1.118189/1.115244,
q=.56149498, PA=49.077789 deg. Pixel area=.068644 arcsec^2.
Derived circularized radius a_e sqrt(q)=49.15841/48.79061 arcsec.
Derived intrinsic model SB (g/r, AB mag arcsec^-2):
mu0=24.08826/23.37611, mu(Re)=26.16562/25.44711,
mean within Re=25.41527/24.69801.
Definitions: mu0=22.5-2.5log10(I0/pixel_area),
mu(Re)=mu0+(2.5/ln10)*b_n, mean=m_tot+2.5log10(2*pi*q*a_e^2).
These are model-derived diagnostics, not calibrated observational central SB.

Circularized radii numerically close to Sharina's 48 and 49 arcsec;
do not infer exact agreement absent matching axis, passband, aperture
and estimator definitions. Major-axis Re is below Okamoto's RGB Rh
by ~20%, but tracer mismatch prevents an accuracy verdict.
PA difference from Okamoto ~4 degrees, q difference from catalogue
Makarova ~.019. Carlsten reconstructed g0=15.6074 differs from uncorrected
DESIDERA g by -.6456 mag; positive extinction correction to DESIDERA makes
that difference more negative. Filter transformation and catalogued source
membership not controlled; not a calibrated residual. No z/i comparison.
No tuning to literature, no adopted asymptotic magnitude, science HOLD.

Next minimal step: obtain published catalogue rows for Cook/LVL and ELVES
where accessible, then matched aperture comparison on existing DESI images
only when actual external apertures and passbands are known; no new
third-party images. Assess DESIDERA uncertainty using existing injections,
geometry/sky/source stress; do not treat sensitivity ranges as confidence
intervals or repeated overlapping trials as independent.

## P6.5 — uncertainty evidence budget (ASSESSED; CALIBRATION HOLD)

Recomputed directly from existing uploaded archives, no FITS acquisition
or new fit:
- spatial-target: effc2e7991d6ae0dc4e663c493ec82806cfd508c00c1a3167389c9de80f0c12a
- stratified-injection: 281b64bfbe994582865e38ff0284a3533c3901a004bb002c6d4843bdc4dbf953
- external-transfer: 6a7424b53d3f035447a3812882d3bf45ffdc89febf05268bf83c3896aaa7c162
- earlier annular and annular-GLS receipts.

Reference: median_free / gaia_astrometric / P5.3 / zero, conditional, no adoption.
Paired changes relative to this reference (magnitudes in AB; Re major in arcsec):
| Control | dm_g | dm_r | d(g-r) | dRe_g | dRe_r | dn_g | dn_r |
|---|---:|---:|---:|---:|---:|---:|---:|
| environment 3 constant | -.03750 | -.02503 | -.01247 | 1.6883 | 1.1109 | .01911 | .01280 |
| environment 6 constant | -.05362 | -.03850 | -.01512 | 2.4290 | 1.7175 | .02730 | .01965 |
| two-source stress | .00095 | .00818 | -.00723 | .3405 | -.2414 | .01271 | .00055 |
| fixed_seed geometry | -.02224 | -.02730 | .00506 | 1.2053 | 1.5521 | .04439 | .05158 |
| P5.2 estimator | .00028 | .00053 | -.00024 | -.02784 | -.03977 | -.00207 | -.00194 |

Nine eligible P5.3 target configurations, conditional extrema:
g [14.883946,14.962783], r [14.192949,14.269057], color [~.678,.706],
Re_g [65.60318,69.44254], Re_r [64.87092,68.58541],
n_g [1.118189,1.192506], n_r [1.115244,1.189152].
Six target fits coverage-blocked across both estimators; no extrapolated
result for blocked support. Extrema are not uncertainty intervals.
Reference finite observed support flux g/r = 821.993218 /1552.886713 nMgy,
AB 15.212829/14.522151; sum of diagonal variance from annular receipt gives
formal sigma_F=0.962514/2.501076 nMgy, formal linearized sigma_m=.001271/.001749.
Primary intersection removed zero pixels in the three eligible target
configurations. These are formal observed-aperture errors, not total/model
errors. Two-source mask changes observed aperture g/r by +.05539/+.03700 mag
on different support, not a pure estimate of source contamination.
Model residual signed support flux 37.487783/49.326653 nMgy in reference;
not a systematic error bar. Model unconvolved light outside 110 is
.241467/.237739. No independent correction for the tail.

External-field 110 arcsec recovery, recovered minus true; median and
descriptive 16th/84th percentiles across interior full-rank fits only.
Denominators exclude geometric coverage failures but include failed fits;
quantiles are not confidence intervals and are not calibrated for KDG61.

| Estimator/truth/sky | interior / attempted | dm_g median [16,84] | dm_r median [16,84] | dcolor median [16,84] |
|---|---:|---|---|---|
| P5.3 extended zero | 12/12 | -.0643 [-.1035,-.0413] | -.0764 [-.1132,-.0483] | .0098 [.0062,.0284] |
| P5.3 extended local | 12/12 | -.0571 [-.1070,-.0472] | -.0918 [-.1160,-.0340] | .0127 [-.0008,.0375] |
| P5.3 Subaru zero | 11/13 | -.0839 [-.1661,-.0522] | -.1156 [-.1587,-.0682] | .0304 [.0009,.0411] |
| P5.3 Subaru local | 11/13 | -.0804 [-.2012,-.0337] | -.1284 [-.2029,-.0693] | .0309 [-.0321,.0700] |
| P5.2 extended zero | 12/12 | -.0797 [-.1323,-.0609] | -.0959 [-.1601,-.0788] | .0143 [.0070,.0343] |
| P5.2 extended local | 12/12 | -.0899 [-.1360,-.0581] | -.1154 [-.1855,-.0594] | .0168 [-.0008,.0626] |
| P5.2 Subaru zero | 11/13 | -.0977 [-.2305,-.0591] | -.1258 [-.2277,-.0718] | .0275 [.0102,.0448] |
| P5.2 Subaru local | 12/13 | -.0972 [-.2598,-.0410] | -.1450 [-.2899,-.0858] | .0370 [-.0116,.0882] |

P5.3 extended zero: median relative Re error g/r=.0503/.0583,
q16–q84=[.0293,.0682]/[.0324,.0990]; median dn=.0356/.0490.
Max abs(dm) g/r=.2162/.2506; Subaru zero=.3217/.2091.
Repeated truths, skies, nearby positions and exposures cannot be treated
as independent measurements.

Critical transfer-domain diagnostic: sum counts of stratum 1 divided by
sum of all counts, using P5.3 tile_id third coordinate and counts.
| Cohort at a=110 arcsec | eligible scenes | min / median / max fraction |
|---|---:|---|
| development replay extended | 14 | .17727/.23976/.44759 |
| development replay Subaru | 14 | .18852/.25644/.43462 |
| external extended | 12 | .18006/.24955/.37332 |
| external Subaru | 13 | .18212/.25199/.35473 |
| actual target median_free Gaia | 1 | .977637 |

The real scene lies well outside tested source-stratification occupancy.
Even P5.2 recovery is not a calibrated error model for the target because
fixed-catalogue injections lack target-associated detections/deblending.
No direct transfer of injection quantiles to target error bars, no bias
subtraction, no quadrature combination of correlated sky/mask/geometry
changes. GLS validation: 29 held-out tiles, standardized RMS g/r
2.95224/2.59682; max absolute residuals 14.29324/10.75159. Do not repair
by multiplying model errors by RMS. Missing calibration/PSF wings,
membership, geometry and extrapolation remain distinct unresolved terms.

Decision: development benchmark characterized; absolute-accuracy and
uncertainty-calibration gates not passed. Preserve DB01 conditional
photometry and limitations, no final science values with +/- uncertainties.
P7 may close the development case with HOLD rather than continue fitting
to this one object. Keep P5.3 as a frozen experimental candidate, not a
generic adopted default. Next object DB02 BK5N should test transfer and
saturation without retuning on DB01. Published Cook/LVL and ELVES rows
remain pending due to CDS availability; no new third-party imaging.

## P7 — development closeout

See [final report](DB01_KDG61_FINAL_REPORT.md) and [42-file evidence ledger](DB01_KDG61_EVIDENCE.csv). Case complete with limitations; science, z, uncertainty and absolute-accuracy gates remain blocked. No generic adoption, numerical changes, new data acquisition, scientific regression or test execution in this documentation closeout. Parent snapshot gap and local evidence verification are documented in the final report. DB02 is next, not yet executed.
