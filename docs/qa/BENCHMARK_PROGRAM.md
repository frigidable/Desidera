# DESIDERA observational benchmark programme — checkpoint 2026-11-30

**Research validation programme, not an accepted photometric release.**
This index was initialized on science/kdg61 and is continued on the authorized science/bk5n branch. The object
sample is fixed; the candidate algorithms and adoption gates are distinct
from the sample selection. Do not treat this branch document as merged main.

## Sample registry

Source selection: `DESIDERA_benchmark_24.csv`, SHA-256
`5bc93a05ff59cf4483e7cb5a3f80c2e71fb41e010d95af3aa0438e7d8136d20a`.
The following is a transcription of its identity, split, field and test
class columns, not a replacement for the complete original CSV and its
literature metadata. Coordinates are ICRS degrees. Coverage is not inferred
from selection or a viewer-layer hint. Status concerns the benchmark programme
only, not all other historical experiments on a galaxy.

| ID | Name | RA | Dec | Split | Field group | Test class | Programme status |
|---|---|---:|---:|---|---|---|---|
| DB01 | KDG 61 | 149.261250 | 68.591667 | development | M81 | regular | [COMPLETE_WITH_LIMITATIONS / SCIENCE HOLD](DB01_KDG61_FINAL_REPORT.md) |
| DB02 | BK5N | 151.167917 | 68.255556 | development | M81 | regular | [ACTIVE / RECOVERY-13a–j, APERTURE-F6a/b, PSF-F3a, CCD-F9a–j AND BENCHMARK-F11a COMPLETE_WITH_LIMITATIONS / F9j FORWARD HOLD / F11b PARTIAL / ACCURACY NOT PASSED / UNCERTAINTY, PHYSICAL PSF, z AND SCIENCE HOLD](DEVELOPMENT_CHECKPOINT_20261201.md) |
| DB03 | DDO 44 | 113.547083 | 66.886111 | development | NGC2403 | tidal_stress | DEFERRED / NOT RUN |
| DB04 | KDG 90 | 183.741250 | 36.218889 | development | NGC4214_region | regular | DEFERRED / NOT RUN |
| DB05 | DDO 125 | 186.924583 | 43.499444 | development | CVn_field | outer_component | NOT RUN |
| DB06 | NGC 4163 | 183.037083 | 36.169444 | development | NGC4214_region | outer_component | NOT RUN |
| DB07 | NGC 4190 | 183.435833 | 36.633333 | development | NGC4214_region | outer_component | NOT RUN |
| DB08 | UGC 8508 | 202.685000 | 54.910000 | development | UGC8508_field | outer_component | NOT RUN |
| DB09 | LV J1228+4358 | 187.187083 | 43.971667 | development | CVn_field | regular | NOT RUN |
| DB10 | UGCA 365 | 204.128333 | -29.236389 | development | UGCA365_field | regular | NOT RUN |
| DB11 | KKH 98 | 356.391667 | 38.717778 | development | KKH98_field | irregular | NOT RUN |
| DB12 | Leo P | 155.437917 | 18.088111 | development | LeoP | semi_resolved_stress | NOT RUN as DB12; prior separate PSF pilot exists |
| DB13 | UGC 2162 | 40.096250 | 1.229167 | development | Stripe82_M77 | irregular | NOT RUN |
| DB14 | DDO 190 | 216.181250 | 44.525833 | holdout | DDO190_field | outer_component | RESERVED |
| DB15 | NGC 4258 DF6 | 184.777083 | 47.730833 | holdout | NGC4258 | regular | RESERVED |
| DB16 | KDG 101 | 184.787917 | 47.089722 | holdout | NGC4258 | regular | RESERVED |
| DB17 | M101 DF1 | 210.937500 | 53.944444 | holdout | M101 | regular | RESERVED |
| DB18 | M101 DF2 | 212.156250 | 54.325278 | holdout | M101 | regular | RESERVED |
| DB19 | M101 DF3 | 210.773750 | 53.615556 | holdout | M101 | regular | RESERVED |
| DB20 | M96 DF1 | 162.054583 | 11.968333 | holdout | M96 | regular | RESERVED |
| DB21 | M96 DF4 | 162.613333 | 12.359722 | holdout | M96 | regular | RESERVED |
| DB22 | M96 DF6 | 162.721250 | 12.742778 | holdout | M96 | regular | RESERVED |
| DB23 | Scl-MM-Dw1 | 11.895542 | -26.388806 | holdout | NGC253 | resolved_reference | RESERVED |
| DB24 | Scl-MM-Dw2 | 12.571083 | -24.749606 | holdout | NGC253 | tidal_stress | RESERVED |

13 development objects, 11 reserved holdouts. NGC2146sat is a separate
regression anchor, not one of these 24. Related fields and shared exposures
cannot be treated as independent realizations. Before evaluating holdouts,
freeze all methods, acceptance tolerances and grouping/statistical analysis
rules using only development evidence. No tuning on holdout photometry or
reclassification based on its agreement. A prior literature-informed sample
is not a blindly selected statistical population.

## Repeatable object-case contract

Use the existing project root and per-object science branch only when
authorized. Do not create a branch for each trial, download implicitly,
modify original data, or merge main automatically. DB01 case scripts have
object-specific configuration and must not be presented as generic CLI
capabilities. Extract generic changes into separately reviewed code with
regression tests only after transfer evidence is established.

| Stage | Required evidence / decision |
|---|---|
| A. Identity and inputs | Object ID, coordinates, release/region/bands, native FITS quartet, catalogue provenance, per-pixel target and sky coverage, WCS and units, hashes. |
| B. PSF and background | Finite core vs wings, disjoint training/holdout, local transfer, guard size, nearby giant-galaxy masks, constant/plane alternatives and held-out diagnostics. Explicitly record blocked cases. |
| C. Scene and geometry | Target/contaminant ambiguity, source-partition occupancy, multiplicity and radial/block-level support; candidate q, PA, center, radial shape; fixed/free robust comparison. |
| D. Photometry | Signed aperture and annular flux, exact native support, PSF response, conditional model totals and extrapolation fraction, separate per-band failures. Do not silently fill masked data. |
| E. Recovery | Prespecified synthetic shapes, sky fields/positions and thresholds; fixed support and frozen comparators; numerical closure, real-background bias and failure accounting. Establish transfer domain. |
| F. Literature | Published photometric quantities only by default. Record exact source/version, passbands, extinction, aperture/model, tracer, radius convention, uncertainty and lineage. No new third-party imaging or independent reduction required. |
| G. Uncertainty | Distinguish formal noise, empirical recovery, correlated systematic sensitivities and unresolved terms. Calibrate intervals before assigning final errors. |
| H. Closeout | Evidence ledger, exact commits, reproducibility steps, conditional outputs, separate development/accuracy/adoption statuses, residual blockers and reopening conditions. |

Failure is a valid development outcome. Missing evidence is NOT RUN or HOLD,
not an implicit pass. A numerically completed fit is not scientifically
validated. Record attempted, eligible, coverage-blocked, failed and successful
counts separately, with explicit denominators. Never tune merely to published
values or relax an already declared gate to improve pass fractions.

## DB01 transferable checkpoint

- [Final report](DB01_KDG61_FINAL_REPORT.md): consolidated measurement,
  recovery, transfer-domain diagnostics, literature and uncertainty results.
- [Chronological protocol](DB01_KDG61_BENCHMARK.md): experimental details and
  recorded decisions.
- [Evidence ledger](DB01_KDG61_EVIDENCE.csv): 42 supplied files with exact
  hashes and recorded commits.
- Frozen P5.2/P5.3 implementation:
  `scripts/benchmark_kdg61_spatial_injection.py` at
  `baa05c39c8816fc5fc8a52760ab8814415339482`,
  blob `47ea0675aa2533349d66456f1205f369bab2a88f`.
- Relative improvement in fixed-catalogue coadd recovery, but absolute
  accuracy and uncertainty calibration not passed. Actual DB01 source
  occupancy 97.76% is well outside the control-scene domain.

DB02 next: compare frozen methods and characterize occupancy before tuning.
BK5N is a different object but in the same M81 field; it is not an independent
environment test. Subsequent development fields should test genuinely
different scene conditions. Do not propagate DB01's object-specific settings
as universal defaults. NGC2146sat numerical regression and object-level
holdout testing remain outstanding before scientific promotion.

## 2026-11-30 — methodological pause

DB02 P6 remains READY / NOT RUN. Object-specific tuning is paused while the [scientific foundation programme](../architecture/SCIENTIFIC_FOUNDATION_20261130.md) is reviewed and the next general diagnostic increments are prepared. All prior evidence and frozen estimator comparisons remain intact. No new acquisition, science adoption, holdout evaluation or change to the sample. This is not a closeout of DB02.

## 2026-11-30 — DB02 methodological closeout and DB03 transfer

The pause recorded above was followed by the foundation experiments, ending at T02c. See [sections 17–40 of the scientific foundation](../architecture/SCIENTIFIC_FOUNDATION_20261130.md) for immutable receipt hashes, quantitative results, failures, and next-object protocol. DB02 is complete with limitations as a development diagnostic case, not an accepted photometric product. DB03 discovery-only P0 is ready, no FITS download authorized by this record. Sample split unchanged; DB14–24 reserved. Continue on the existing branch, no new branch or main merge.

## User-directed continuation

DB02 reopened for observation-level investigation; DB03 deferred at user's request. See foundation section 41. No acquisition from DDO 44 or reserved objects, no change to the sample.

## 2026-12-01 — consolidated development checkpoint

See [development checkpoint and priority gates](DEVELOPMENT_CHECKPOINT_20261201.md), recorded after T05j. Pause the object-specific experimental sequence; BK5N remains active as the first real-data test for generic core increments. T05j relative-scale diagnostic completed, not calibrated; four individual exposures read, nine of twelve CP archive products byte-verified, three DQ masks forensic only. No scientific adoption or accuracy pass. CORE-01 proposed as the next bounded implementation increment; DB03 deferred and all 11 holdouts reserved. No new acquisition, branch, issue closure or main merge. Historical status records above remain evidence of their own dates.


## 2026-12-02 — RECOVERY-13e diagnostic closeout

See checkpoint section 53 for the verified receipt and paired GLS comparisons. DB02 tuning paused: no additional experiments on the same nine positions solely to optimize scores. Full uncertainty calibration, upstream transfer, PSF and science adoption remain HOLD/OPEN; no generic default promoted. DB03 remains deferred, DB14–24 reserved. DB04 KDG 90 is proposed as the next distinct development-field preflight, discovery-only pending user execution and explicit authorization of FITS acquisition. No changes to sample or split, no new branch, no main merge. Generic extraction remains pending transfer evidence.


## 2026-12-02 — researcher correction: BK5N remains active

Checkpoint section 54 supersedes the proposed DB02 closeout and DB04 transfer above. RECOVERY-13a–e diagnostic results are retained; stop redundant tuning on the same nine sites, not the BK5N development programme. Complete remaining conditional covariance, PSF, scene/sky, fractional photometry, native CCD/upstream transfer, recovery and generic production-core work on BK5N, with explicit blockers and unchanged scientific gates. DB03 and DB04 deferred; no next-object discovery/acquisition or reserved holdout evaluation until researcher authorization. Proposed next increment RECOVERY-13f, not yet implemented. Independent-field validation remains deferred and cannot be claimed from BK5N alone. No numerical changes, new branch, new file or merge.


RECOVERY-13f conditional white response diagnostic executed (25/26 admissible); RECOVERY-13g coherent group stress and fixed-geometry GLS ready for local validation, see checkpoint section 56. BK5N remains active; no other object or holdout acquisition authorized.


RECOVERY-13g executed (195/200 GLS admissible); no calibrated coherent hypothesis or improved total accuracy demonstrated. RECOVERY-13h shared aperture/geometry covariance and exact-curvature GLS sensitivity ready for local validation, checkpoint section 57. BK5N remains active; no other object or holdout acquisition authorized.


RECOVERY-13h executed (195/195 previously admissible GLS responses passed); fixed-geometry versus full exact-curvature SD changes typically below 1 percent. RECOVERY-13i fixed-donor alternative covariance and finite donor-switch diagnostic ready for local validation, checkpoint section 58. BK5N remains active; no other object or holdout acquisition authorized.


RECOVERY-13i executed (75 fixed-donor responses, 300 aperture/geometry covariance cases, 200 finite geometry stresses); donor-switch effects small on integrated 75 arcsec flux for tested perturbations. RECOVERY-13j finite profiled active-set perturbation refits ready for local validation, checkpoint section 59. No calibrated covariance or science adoption. BK5N remains active; no other object or holdout acquisition authorized.


RECOVERY-13j executed (52/52 local perturbation refits; selected profiled groups all excluded from measured aperture support). Conditional response diagnostic series closed with limitations; no calibrated covariance or science adoption. APERTURE-F6a native WCS fractional aperture convergence ready for local validation, checkpoint section 60. BK5N remains active; no other object or holdout acquisition authorized.


APERTURE-F6a executed (104/104 measurements); good numerical convergence, accuracy gates unchanged. APERTURE-F6b native matched footprint and color products ready for local validation in receipt-only mode, checkpoint section 61. No calibrated uncertainty or adopted color/PSF; BK5N remains active; no other object or holdout acquisition authorized.


APERTURE-F6b executed (104 archive color products and four TAN-WCS cases); all numeric diagnostics reproduced. PSF-F3a strict finite-core matching on frozen BK5N native scenes ready, checkpoint section 62. Physical wings remain blocked by P18/P20 cohort support; no gate relaxation or PSF adoption. No next-object or holdout acquisition authorized.


PSF-F3a executed: 26 scenes, median common area 31.08% at 75 arcsec after strict convolution support erosion (71.17% before), no general color accuracy improvement. Retain diagnostic, no adoption. CCD-F9a offline metadata inventory ready, checkpoint section 63. No new FITS acquisition or next-object/holdout transfer authorized.


CCD-F9a executed: 18 CCDs / 15 unique exposures within 210 arcsec rectangle triage, 14 CCDs / 12 exposures within 75 arcsec. CCD-F9b metadata-only archive lookup ready, checkpoint section 64. No FITS acquisition or quarantine promotion authorized; no next-object/holdout transfer.


CCD-F9b executed: 31 HTTP200 receipts, 15 exact metadata triplets, 45 unique ls9 products. Historical z OOD mismatches unresolved. CCD-F9c four-exposure g/r pilot (12 files) ready for explicit opt-in bounded retrieval, checkpoint section 65. No z acquisition, alternate reduction substitution, next object or holdout transfer.


CCD-F9c partial: 11/12 products verified by archive MD5 in local report, missing 82230079 OOW timed out, all 90Prime header identities HOLD (EXPNUM not present). CCD-F9d targeted one-file retry and native evidence audit ready, checkpoint section 66. No science or calibration adoption; no z access or other acquisition.


CCD-F9d executed: 12/12 archive products, four complete 90Prime triplets, DTACQNAM identity independently replayed from headers, exact sampled intra-triplet WCS agreement. CCD-F9e offline diagnostic native support/weight/scale reader ready, checkpoint section 67. No calibrated native science, no static-mask or amp/shotnoise correction yet, no z access or further acquisition.


BENCHMARK-F11a executed on frozen TOTAL-10f evidence, checkpoint section 68. Approximate Caldwell V and equal-area model-profile agreement is encouraging; CFHT corrected-total difference ~0.2 mag remains unresolved. ELVES object row and observed numerical profiles not retrieved. No refit or literature-driven model selection; accuracy and science gates unchanged. F11b OPEN; CCD-F9e READY in parallel. BK5N remains active; no next-object acquisition or holdout transfer.


F11b partial: real coadd annular fluxes compared with the published Caldwell analytic model, additional Carlsten 2019 reference and central-component provenance conflict recorded in checkpoint section 69. Numerical observed literature profile, exact ELVES catalog rows and native galaxy measurements remain outstanding. F9e receipt required before native calibration/PSF/sky comparison. No scientific adoption or next-object transfer.


CCD-F9e executed: four native pilot exposures, all in-detector pixel centers within 75 arcsec pass strict diagnostic CP/weight validity, adjacent-pair standardized robust scales .944–.984. CCD-F9f native stellar-pair finite growth and relative scale diagnostic ready, checkpoint section 70. F11b remains partial (VizieR unavailable). No scientific adoption or next-object transfer.


CCD-F9f executed: 88 accepted stellar measurements, 14 g and 12 r paired stars, median 8 arcsec offsets +.0380/+.0696 mag. CCD-F9g masked signed native/coadd galaxy profiles and external sky sensitivity ready, checkpoint section 71. No PSF/calibration/sky or scientific adoption; no next-object transfer.


CCD-F9g executed: six native/coadd grids, 20/24 sky cases, 200 sky fits and profiles; relative stellar scaling fails to improve 46/48 native paired ring cases at 10–75 arcsec. External differential sky F9h ready, checkpoint section 72. No adopted photometric calibration, PSF, sky, outer detection or total flux; BK5N remains active.


CCD-F9h executed: 10/16 differential sky configurations, 100 fits, no consistent gain over separate planes, stellar scaling still worsens most paired ring comparisons. Stop additional local sky prescription search on same support. F9i ready: common native/native/coadd footprint, fixed prior sky and mask, 8/16 quadrature, checkpoint section 73. No science adoption; BK5N remains active.


CCD-F9i executed: all 64 ring/cumulative common-area gates passed, q16 area spread <0.14%, common footprint reduces median native SB disagreement only 3.5/4.2% in g/r, outer r sign discrepancy persists. Finite stellar growth feasibility on 88 F9f measurements favors circular Moffat over Gaussian, empirical nearest-eight held-out growth prediction better than either. Checkpoint section 74. No additional aperture or sky tuning; next bounded task is pixel-integrated native per-exposure PSF validation and frozen forward comparison. No new driver ready; physical PSF and science gates remain HOLD, BK5N active.


CCD-F9j ready: frozen F9f star pixel-integrated circular Moffat and held-out finite growth, followed by fixed TOTAL10f native forward comparison on F9i q8 support. Idealized full-annulus feasibility suggests finite diffuse core differences are much smaller than observed discrepancies; actual native masked forward test pending. Checkpoint section 75. No science adoption, no additional sky/aperture tuning or next-object transfer.


CCD-F9j executed: all 176 pixel fits converged, only 1/4 exposures passed frozen finite-growth prediction gate; both galaxy forward tests HOLD_STELLAR_CORE. Empirical nearest-eight growth predictions outperform circular pixel-fit Moffat; no validated 2D/physical PSF. Checkpoint section 76. Stop local core/sky/aperture tuning on these exposures; no gate relaxation, science adoption or next-object transfer. F11b and independent recovery/negative controls remain open.

## 2026-12-10 — SBF17 batch benchmark collaboration

See [batch acquisition and handoff protocol](SBF17_BATCH_BENCHMARK.md).
SBF investigation of DB02 closed NO_DISTANCE (see SBF16B); other
photometric statuses unchanged. Fixed 24-object registry preserved.
New diagnostic plan/run runner reuses existing survey and coverage
services, with explicit downloads and one compact ChatGPT handoff ZIP.
DB03 deferred, holdouts locked. No distance estimator promoted.

## 2026-12-10 — supplemental KDG 64 development case (user-directed)

The original 24-object registry, split, and denominators remain unchanged.
The supplemental case below is outside that frozen sample. It is not an
independent M81 environment test, not a positive control established by
distance recovery, and must not enter the original holdout statistics.

| ID | Name | RA | Dec | Split | Field group | Test class | Programme status |
|---|---|---:|---:|---|---|---|---|
| DEV-KDG64 | KDG 64 | 151.758333 | 67.828722 | development | M81 | extended_dSph | INPUT PLAN READY / NOT RUN |

Alias UGC 5442. Coordinate origin: 2019 ApJ structural study,
doi:10.3847/1538-4357/ab44a7, Table 2 (10h07m02.0s, +67d49m43.4s).
Published star-count structural radius 1.11 +/- .03 arcmin; axis
ratio .65, Sersic n .70 +/- .07, PA 22.3 deg. These values are
planning context, not imposed photometric or SBF fit parameters.
Other useful literature: doi:10.1093/mnras/stad559 and
Makarova et al. 2010 MNRAS 406, 1152. No reference distance
in the acquisition plan or fit. Use DR9 North g/r, 12 arcmin
field, circular target radius 150 arcsec, sky annulus 270–330
arcsec for coverage screening only. Larger sky annulus motivated
by published King tidal radius 4.1 arcmin, not a guarantee of
uncontaminated sky. Do not reuse BK5N masks/PSFs, or choose the
sky model using reference distance. DB04/DB06 plan generated
locally (48 URLs), acquisition not required for this next case.

## 2026-12-10 — KDG64 input preflight

32/32 FITS products recorded downloaded (204.3 MB), 78.0 s total.
Main candidate 1515p677, essentially full target coverage, sky partial.
See [SBF17B scene inventory](SBF17B_SCENE_INVENTORY.md). Input receipt
hashes checked, actual FITS replay pending. DR9 strict Gaia PSF blocked
by DR11-only matcher; next read-only scene/cross-band inventory.

## 2026-12-10 — KDG64 scene and strict PSF bridge

DR9 scene inventory complete (19.4 s), 1028318 common target pixels
in 1515p677. See [scene audit and DR11 PSF bridge](SBF17C_KDG64_SCENE_PSF.md).
DR11 same-release acquisition proposed for strict PSF; DR9 retained as
comparison, not independent data. Generic scene+PSF executor prepared;
no PSF, photometry or SBF adoption. Original sample and holdouts unchanged.
## 2026-12-10 — KDG64 DR11 transient transfer interruption

Console reports 29/32 products obtained; three transient network errors.
PSF not run due to missing main-brick r NEXP. Retry existing plan and
cache, no new catalogue discovery. Generic bounded serial retry added
(see SBF17 batch protocol); no scientific gates relaxed.

## 2026-12-10 — KDG64 DR11 finite native PSF and geometry bridge

All 32 products present; both finite PSF cores constructed, 19/19
holdouts each. See [SBF17D](SBF17D_KDG64_SKY_GEOMETRY.md).
Explicit central EXP candidate differs from DR9 SER; conditional
source-masked pooled sky and joint geometry runner prepared.
No adopted PSF, photometry or SBF distance. Original split unchanged.
