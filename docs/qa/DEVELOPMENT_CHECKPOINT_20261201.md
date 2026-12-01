# DESIDERA development checkpoint — 2026-12-01

**Planning and diagnostic checkpoint, NOT science acceptance.** Baseline for new work: science/bk5n at 2e291243846ccd10004d53d8a825f63e2a15e361 (T05j execution commit). BK5N remains active; DB03 deferred per researcher direction; DB01 frozen; DB14–24 reserved. No sample change, new branch, new data acquisition, numerical change, issue closure or main merge. This document consolidates priorities, not a replacement for the chronological evidence.

## 1. Authority and scope

Read [AGENTS.md](../../AGENTS.md), [canonical roadmap #44](https://github.com/frigidable/Desidera/issues/44), [core plan](../validation/PHOTOMETRY_SCIENCE_CORE_PLAN_2026-11-09.md), [methodology mechanics audit](../architecture/SCIENTIFIC_METHODOLOGY_MECHANICS_AUDIT_20261113.md), [F0–F13 foundation and all experiments](../architecture/SCIENTIFIC_FOUNDATION_20261130.md), [benchmark registry](BENCHMARK_PROGRAM.md), [DB01 closeout](DB01_KDG61_FINAL_REPORT.md), [NGC2146sat regression anchor](NGC2146SAT_ANNULAR_DIAGNOSTICS_20261128.md). The 15 checked Issues #44,45,46,47,50,53,55,56,58,59,62,65,66,67,68 are all open. F0–F13 below are the Nov30 foundation work-package IDs, not the differently numbered atomic audit requirements (e.g. original F02/F03 under #62). Reuse existing issues and implementations rather than duplicate issue trees or rewrite historical evidence. This is a document/receipt review, not a complete current-source or CI audit. The PR-filtered workflow lookup for 2e29124 returned no runs; cannot infer test success or absence of all CI. No local FITS or exact-commit regression suite run in this checkpoint.

## 2. Close T05j diagnostic evidence

Receipt benchmark-bk5n-ccd-star-scale-20261130T225028940451Z.json, 401817 bytes, SHA-256 efc0aeec7e982442ec9a2be79fb90863dc7db9cde3c68cf8876c68b8f013a7cd. Local clean execution 2e291243846ccd10004d53d8a825f63e2a15e361; originals_unchanged=true, quarantine_used=false, calibration_adopted=false, uncertainty_calibrated=false, science_adopted=false. All five mounted parent receipts independently hashed and matched. Recomputed all 345 magnitude differences from individual reported fluxes and exact common-ID cohorts; max arithmetic discrepancy 1.3877787807814457e-17 mag; median/mean/MAD/min/max checks passed. All 24 native sky tile-count/quadrant gates and eligible median offsets reproduced. Source pixels and full star selection not independently remeasured; self-test and 38 immutable input checks are local receipt evidence.

7752 catalogue rows, 33 selected Gaia IDs. Eligible diagnostic stellar measurements coadd/77275/82106/101637/123206 = 30/22/15/19/15. Delta magnitude is m(left)-m(right); per-pair cohorts differ. Table gives median and 4-arcsec MAD sigma (mag), no calibrated uncertainties.

| Pair | N | R2 | R3 | R4 | MAD R4 |
|---|---:|---:|---:|---:|---:|
| coadd / 77275 | 20 | .036849 | .041325 | .042414 | .043524 |
| coadd / 82106 | 15 | .047630 | .063152 | .069529 | .026258 |
| coadd / 101637 | 18 | .039165 | .027452 | .024960 | .043526 |
| coadd / 123206 | 12 | .060575 | .060701 | .058429 | .033210 |
| 77275 / 82106 | 9 | -.012073 | .001664 | .000264 | .046353 |
| 77275 / 101637 | 15 | .011800 | -.002377 | -.025658 | .079875 |
| 77275 / 123206 | 10 | .033405 | .031083 | .026888 | .018733 |
| 82106 / 101637 | 10 | -.014519 | -.053292 | -.065420 | .069553 |
| 82106 / 123206 | 0 | — | — | — | — |
| 101637 / 123206 | 6 | .014287 | .018913 | .024346 | .062784 |

Last two small-cohort blocked. Only six common Gaia IDs across coadd and three central exposures; zero across all five datasets. On those six, coadd-minus-77275/82106/101637 R4 medians .052558/.086631/.012256; not a new qualified cohort. Gaia 1067176880589255552 on 82106 formally passed, but aperture flux 12.78456/100.74361/396.99589 nMgy and local sky p99 628.87012 vs median 74.15440 counts/s; R4 coadd-minus-CCD 3.71033 mag. A direct example of inadequate stellar QA with positive flux/centroid alone. Do not silently drop it and adopt a corrected scale. Aperture dependence, PSF, selection, DQ and calibration are confounded. Coadd-derived selection/shared photons are not independent absolute photometry. No zeropoint correction adopted.

Native sky gate: 77275 and 101637 each 6/6 conditional, 82106 and 123206 each 0/6 due to absent quadrants. For 128px guard and inner120/150 arcsec, tile counts 62/39, 36/23, 35/23, 22/16 respectively in exposure order 77275/82106/101637/123206. 77275 offsets 62.01532677/62.01568177 counts/s independent of guard; 101637 142.34712661/142.35221129 at128px. No guard solves missing quadrants. Weight-only diagnostics except 77275; no quarantine pixels. T05j COMPLETE_DIAGNOSTIC / RELATIVE SCALE HOLD / SKY SUPPORT 12 OF 24 / SCIENCE HOLD. End current object-specific experiment chain; next work is bounded generic implementation, not immediate T05k.

## 3. Evidence baseline and unresolved scientific gates

- DB01 KDG61 COMPLETE_WITH_LIMITATIONS: P5.2→P5.3 replay paired median mean abs gr magnitude error .126666→.093221, joint pass30→48/112; external .1343→.1009,20→32/98. Actual target catalogue occupancy97.7637% outside injection domain. Conditional total g/r14.961829/14.260876, ~24% model tail outside a110; no adopted photometry. Heldout normalized residual RMS g/r2.95224/2.59682. One historical parent receipt hash missing (see DB01 report).
- DB02 BK5N ACTIVE, ACCURACY NOT PASSED: P5.2→P5.3 paired .224897→.161837,6→12/72 joint passes. P4 P5.3 reference conditional g/r16.976870/16.344276, Re26.597159/26.151150 arcsec, n.706108/.696877, tail~2%; no accepted extinction-corrected or total result. P7b Gaussian scene conditional white-only median mean abs gr error .083772 and20/72 joint passes; P7c compact prediction does not beat diffuse-only aggregate and severe core leverage limitation; no adoption. T02c separable precision/robust-transition factorial shows physical transition scale explains most apparent white-only improvement, not evidence to omit covariance. Preserve joint candidate and separate transition definition. No tuned defaults.
- PSF: KDG61/BK5N g negative mass fails current 2.5% screen; fixed-cohort experiments reduce some residuals, but no validated core-plus-wing response or local spatial transfer. Do not lower existing screen or relabel normalized finite Moffat as full PSF.
- F8: BK5N nine usable injection sites, repeated truths/sky modes not independent; T10a fully safe controls essentially absent at galaxy scales (5/10/20/40/60/75 arcsec full safe 424/24/0/0/0/0 for 3FWHM), no calibrated target-scale intervals. NGC2146sat regression also lacks full aperture controls and outer-component accuracy. Conditional numerical closure is not calibration.
- F1/F4/F9: T05b same physical DR9/DR11 CCDs, changed skyver/co_sky. NOIRLab 4 exposures x ls9 OOI/OOW/OOD, nine archive MD5 verified; three OOD internally valid but archive identity HOLD. T05e–g positive inner residual on77275; dominant NE25–30 arcsec residual confined to track-like feature, DQ=0; T05h does not reproduce inner excess on101637, feature absent on other central CCDs; T05i southern structure82106 confined to detector edge, candidate DQ flags it. All finite OOI/OOW, positive OOW does not substitute for DQ. T05j scale differences not established as zero-point errors. No measured upstream attenuation factor. Do not infer or force z via g/r color, bias correction, or raw sky subtraction. z HOLD.
- NGC2146sat is a separate regression anchor, not a holdout or source of universal defaults. Existing measured-support flux and covariance diagnostics not final science. Need replay after generic changes. DB01 and DB02 same M81 environment; no independent object-field transfer demonstrated. Preserve 13 development and 11 reserved objects, no DB03 or new acquisition now.

## 4. Priorities tied to foundation F0–F13 and existing issues

Priority is ordering of next development increments, not a blanket scientific gate or percentage complete. All acceptance proposals below require explicit science review; inherited engineering tolerance unchanged.

| Priority | F package | Existing issue(s) | Next bounded deliverable | Exit evidence |
|---|---|---|---|---|
| P0.1 | F0 + F13 bootstrap | #45 #50 #53 #68 | Consolidated evidence manifest, dependency/config fingerprints, status and per-quantity schema; preserve frozen comparators | Exact baseline replay on mounted receipts and local regression, negative tests on changed source/schema; no promotion |
| P0.2 | F1 + F9 input slice | #46 #47 #53 | Native observation/lineage contract and coadd vs CCD product eligibility; verified/forensic/blocked masks separated, raw weight convention explicit | Synthetic malformed WCS/HDU/units/DQ/MD5 and shared exposure tests, verified 77275 triplet real test, other 3 OOD remain HOLD |
| P0.3 | F2 | #59 #47 | Fixed-ID core PSF and stellar growth/relative calibration with predeclared star QA and holdout | Pixel-integrated synthetic oracles, disjoint IDs; heldout flux/shape/centroid/aperture ratio, test saturation/edge/blend/PM/sky contamination; no absolute claim |
| P0.4 | F5 + F4 | #55 #56 #58 | Reviewed scene contract, operation-specific masks, explicit artifact/edge reasons, protected target; jointly identifiable residual sky candidates | Synthetic and real controls, no invalid-pixel restoration, no catalogue membership inference, independent contiguous sky prediction and target signal preservation |
| P0.5 | F8 | #58 #66 | Native flux covariance operator, separate white/coherent/cross-stratum and band terms, shared sky dependence | Analytic covariance oracles and correlated-noise simulations; calibrate heldout at actual aperture scale or HOLD |
| P0.6 | F10 continuous | #67 #65 | Generic recovery harness L0/L1 plus independently generated L2 scene, re-detection and negative controls | Exact frozen comparators, prespecified field groups, all attempts/blocked/failures, signed bias/coverage metrics; no tuning holdout |
| P1.1 | F6 + F7 | #62 #66 | Shared sky geometry with native fractional apertures, signed observed flux, conditional structure/total and matched colors | Exact area/ring/growth/covariance closure; predictive structure comparison and calibrated errors or explicit underconstraint |
| P1.2 | F3 | #59 #56 | Spatial core/wing/halo and sky degeneracy, local enclosed energy | Heldout spatial/bright-star and blank tests, tail continuity and target impact, no arbitrary threshold waiver |
| P1.3 | F9 + F4 upstream | #46 #47 #56 #58 #67 | Native per-exposure joint model; stage-specific diffuse transfer pilot only when prerequisites met | Independent exposure predictions, correct PSF/WCS/integration/noise, injection before suspected operator, never double count coadd photons |
| P1.4 | F11 | #65 #67 #68 | Independent reference estimands + development field transfer, then frozen object holdout | Exact reference rows/version/passband/aperture/tracer; grouped metrics and uncertainty; NGC2146sat regression |
| P2 | F13 complete | #50 #53 #55 #68 | One scientific workspace, actionable statuses, resume/export, manual QA and exact CI | Separate engineering and scientific acceptance, no unqualified results |
| P3 | F12 | #44 downstream WPs | Distance and physical modules (TRGB/SBF, WISE, GALEX, HI, stellar populations/SED) | Independent module validation; no propagation of non-adopted optical magnitudes |

F2/F5/F4/F8 can develop atomic headless increments in parallel after F0/F1 baseline contract; maintain actual user-workflow order: preliminary scene → PSF → reviewed Scene_v1 → galaxy sky/noise → fixed observed flux → optional inference. F3 starts from F2, not required for every diagnostic. F10 accompanies each increment. No complete implementation of any entire issue claimed. F9 is conditional, not mandatory for all objects. For release, reconcile the explicit all-optical-science-band empirical PSF prerequisite of P1.3 with #68 per-quantity proposal; keep current science gates until written approval. Preserve signed flux, observed support, infill, model tail, total, common-aperture color, physical inference as distinct quantities; do not silently remap conflicting historical M-number labels.

## 5. Next executable development increment — CORE-01 (proposed)

Do not add another BK5N-specific analysis driver now. First inspect current source/test contracts in src/lsbpipe (native_fits, contracts, workflow_dependencies, scene/sky_masks, profiles, aperture_systematics, psf empirical, uncertainty), retain src/desidera public alias, verify branch and exact source/test baseline. Reuse existing data structures; add the smallest generic contract/test increment, not a parallel framework. Suggested deliverables:
1. Inventory source/receipt lineage and existing tests for F0/F1; build a typed eligibility record differentiating byte identity, physical integrity, detector/WCS/units, analysis validity, and science adoption. Coadd, CCD, forensic-only DQ and failed/partial inputs must not share a single boolean valid. Preserve original bytes and frozen baseline. Include reason codes, related-exposure graph and versioned provenance, no automatic network.
2. Numerical and negative tests: mixed units/exposure-time double scaling, mismatched HDUs/WCS, positive-weight + bad DQ, quarantined checksum mismatch, edge and partial support, duplicate exposure lineage, signed negative flux and no masked-light invention. Test exact same support and reproducible dependency keys. Only after inspecting source determine exact code paths/test files. Do not change science algorithms in this planning commit.
3. Run offline relevant tests then full scientific regression where feasible; exact command/versions/commit and all failures recorded. Replay stored DB01/02 and NGC2146sat reference definitions; no synthetic replacement of missing historical parent. Use BK5N verified 77275 as first real CCD test, original coadd for same-photon comparison, quarantine forensic only. No new data or branch.
4. Freeze CORE-01 result and decide the next atomic increment (stellar PSF/scale or scene/sky/measurement covariance) from actual baseline failures. Keep a single active work item and explicit acceptance gate. Prefer extracting general tested functions from benchmark scripts, not copying object constants or rewriting mature core.
5. For actual local synchronization use git pull --ff-only origin science/bk5n and stop if $LASTEXITCODE nonzero. No run of old driver after failed pull.

## 6. Scientific acceptance and stop rules

Retain current exploratory joint thresholds |dm_g|,|dm_r|<=.10 mag, |d(g-r)|<=.05, both relative Re errors<=.10, both |dn|<=.15. Proposed later development targets from foundation: median signed bias<=.05 mag and >=80% of eligible independent-test-group cases meeting joint tolerance; not ratified release criteria. Assess interval 68/95% coverage and uncertainty in coverage using independent fields/groups, not repeated injections as independent realizations. No global performance percentage until requirements-to-test traceability is complete. Separate numerical closure, comparative accuracy, uncertainty calibration, independent field transfer, engineering release and scientific adoption.

Stop a repeated experiment series when new runs cannot distinguish hypotheses, test coverage insufficient, or systematic effect is smaller than uncalibrated error; mark HOLD/UNDERCONSTRAINED and prioritize missing evidence. No arbitrary guard relaxation, post-hoc threshold tuning, forced z recovery, selection of historical literature agreement, or absorption of galaxy outskirts by flexible sky. Raw/alternate CP retrieval, exact OOD provenance resolution, independent external imaging and new development fields need separately scoped approved acquisition/experiment. Keep BK5N active, DB03 deferred until researcher approves transfer. Can complete useful generic coadd/gr increments while z is held, but not override existing science adoption rule. Defer SBF/SED/WISE/GUI expansion until base photometric operators, masks, covariance and relevant release gates are credible.

This checkpoint contains proposed prioritization and implementation stop conditions, not changes to release criteria. No tests of numerical source performed here; independent receipt checks only. All current science holds remain.


## 7. CORE-01a implementation checkpoint — READY FOR LOCAL VALIDATION (2026-12-01)

Researcher authorized CORE-01 after the checkpoint. Inspected actual source: photometry/contracts.py ec5ee8407bc70c8978792deef6a3fe1cb47080eb; native_fits.py 4b054a8aa1999224100715da4c26010b93096479; surveys/observation_lineage.py 20a804f307ae53d3f81b8366b60e9e8ec6c3aff7; dataset_registry.py 393fc804fff959800a7b87dc332fa1139c0db459; legacy_ccd_catalog.py 00f055ab112f5f3875c265effa1667e53349e662; workflow_dependencies.py; existing test_photometry_contracts.py and test_observation_lineage.py. Existing immutable coadd frame, metadata-only CCDIdentity, registry and DAG are preserved. No parallel registry, science gate relaxation or changes to existing numerical operators.

Implemented bounded, opt-in observation evidence adapter src/lsbpipe/photometry/observation_evidence.py (commits 7c9898b, 1ae110e, final blob b528bbead7b3df42f99e43af2461be904a8a2b82). Reuses CCDIdentity and NativeBandFrame. Typed expected CCD/product identity, independent local SHA256 and expected archive MD5 checks, physical FITS checksum/datasum, exact selected HDU, exposure/detector/processing identity, shape, raw units, strict DQ=0 candidate support, edge guard, signed negative pixel census, deterministic evidence key. No implicit counts/exposure-time conversion, variance calibration, flux measurement, WCS reprojection or independence certification. Local digest evidence does not authenticate coadd archive. The first actual CCD adapter deliberately supports only legacy_surveys/mosaic, z header 'zd DECam k1038', InstCal OOI counts/s, explicit processing identifiers from the supplied ls9 manifest. It is not a generic DECam/BASS/raw/external loader. WCS checks use 25 sampled roundtrips and great-circle coordinate differences <=0.05 arcsec, not exact global distortion/solid-angle certification. Missing aux WCS holds. Strict DQ=0 and optional edge guard are diagnostic, not final instrument policy. Raw OOW is not calibrated IVAR. Forensic/mismatched DQ bytes may be hashed but never opened as FITS or used in pixel selection; no support mask when triplet incomplete. All outputs have photometry_ready=false and science_adopted=false. Existing catalogue lineage remains unverified assertion, not a proof of independence.

Added tests/test_observation_evidence.py (aa7dfe8, blob b53c9d29fbfac1027a137d98c3791c3be48ad387): 14 parameterized test cases intended to check signed flux support, exact input immutability, deterministic keys, edge guards, missing/forensic/mismatched DQ, incorrect units/HDU/detector/exposure/shape/checksums/WCS, duplicates and coadd bridge. Test count is source-derived, not observed pytest collection. Added scripts/validate_observation_evidence.py (12f598c, 0466773, blob b85cbddf89341d1613aac1c62d5567c4deea13c2): explicit local receipts and SHA256, rehash every recorded input before/after, reuse coadd loader, select exact CCD rows by exposure/detector/HDU, invoke core, keep association separate from hashed core evidence, require expected gates while reporting unexpected failures; no network, no science output. For BK5N expected: 38 immutable inputs, one verified triplet (77275 CCD3) diagnostic-only; three OOD archive mismatches expected blocked, their other six products verified if all checks pass. No pixel use of quarantines. Core adapter and real driver NOT RUN in this chat; original FITS on researcher's machine, no local repository checkout or Astropy in the available container. Exact branch test/CI status unverified. No new issue, branch, project directory, data acquisition or main merge. Source files verified through GitHub fetch; do not mark CORE-01 complete.

Local acceptance, run from existing repository after successful fast-forward (stop on failure):
```powershell
Set-Location "C:\Users\frigi\Documents\PhD\Desidera"
git pull --ff-only origin science/bk5n
if ($LASTEXITCODE -eq 0) {
    python -c "import astropy, numpy, pytest; print(astropy.__version__, numpy.__version__, pytest.__version__)"
    if ($LASTEXITCODE -eq 0) {
        python -m pytest -q tests/test_observation_evidence.py tests/test_photometry_contracts.py tests/test_observation_lineage.py
        if ($LASTEXITCODE -eq 0) {
            $root = "C:\Users\frigi\DESIDERAProjects\BK5N"
            python scripts/validate_observation_evidence.py --directory "$root" --release dr11 --region north --brick 1508p682 --download-report "$root\download-report-after-20261130T1622019588573Z.json" --download-sha256 ce551fbcfde3a3ad8008e9ec6c1f8b9f769151dd26c18cbf69c17a2e6898ebcc --lineage-report "$root\benchmark-bk5n-ccd-lineage-20261130T212251334160Z.json" --lineage-sha256 2359b6e2fe6bb7f06dd7c88ff09c1c60d9e88c9d86b118389041ca18c2e02e36 --ccd-report "$root\benchmark-bk5n-ccd-download-20261130T220622106175Z.json" --ccd-sha256 2de8cb0700416327050395cc0adba04378d0169c9cdff5cfff1ebe2fd8dba425
        }
    }
}
```
Return pytest summary and core-01a-observation-evidence-*.json or traceback. Then inspect exact gate records and compare 77275 DQ/positive weight census with T05i; resolve unexpected failures before next increment. Full scientific regression, source-to-test inventory, canonical result states, actual integration into stage DAG and release-policy reconciliation remain subsequent CORE-01 work. No existing adoption policy changed.


## 8. CORE-01a execution — real diagnostic input gate passed

Receipt core-01a-observation-evidence-20261130T232806052872Z.json, 24457 bytes, SHA-256 e4d84add7f44ae7566630d8f920c972a1ed04fa62a6b71dd1be0f974529a39fa, reported clean 957255b12818369a560b572d7f2170a966e11ab0. Independently rehashed all three mounted parents and six canonical evidence records; recomputed eight physical CCD/exposure IDs. Matched all twelve product SHA/MD5/size/HDU fields to T05d retry, four selected CCD shapes, PLVER/PLPROCID, EXPTIME and CCDZPT to T05b, all four coadd hashes to original download. Reported 38 originals unchanged, all 45 embedded CHECKSUM/DATASUM pairs valid for nine read products. Actual FITS not mounted for independent rehash. Coadd z main brick 12944306/12960000 usable pixels, image and IVAR units confirmed. CCD77275 16536266 finite positive-weight image pixels, 96785 with nonzero DQ, 16439481 strict DQ0; exact agreement with T05i full detector census. Edge guard0, 25-point auxiliary WCS maximum separation zero. Three other CCDs BLOCKED only due to OOD MD5/forensic status, OOD FITS not opened, no candidate support. Expected gates 5/5 pass. No calibrated weight, PSF, sky, photometric or independence adoption. Pytest output not attached; cannot independently confirm earlier 14 cases or full existing suite. CORE-01a REAL_INPUT_GATE_PASS / SYNTHETIC_SUITE_EVIDENCE_PENDING.

## 9. CORE-01b first increment — frozen receipt provenance

Created docs/qa/DB02_BK5N_RECEIPTS.tsv (commit ea18c66; blob b8410afae1b7c14249dedc23a83392989f3d6ed4; SHA-256 9039dcfdc962bed5034dbd358e284e05e82de1aec27e0a191880823337116c47). Manifest of all 38 mounted BK5N receipt artifacts (includes failed archive searches and historical alternatives, 28 ZIP/10 JSON, 98085033 bytes); explicit basenames, exact SHA256, JSON ZIP member, reported commit and parent count. Original download and preflight are roots in the declared top-level graph, not proof of no other dependencies. No duplicate download alias, candidate URL file, log, raw FITS or unrelated object included. All 175 top-level parent references (parent_sha256 map and four explicit legacy fields) resolve to manifest entries, acyclic. Not an exhaustive audit of nested metadata, software versions or original image provenance.

Added scripts/validate_frozen_receipts.py (6d4e7db, blob 6686f60b9fd4f80cbb91fe5cfd7a69c6375c3120), generic standard-library offline validator. Exact manifest hashes, ZIP CRC, declared parent counts and graph resolution, commit metadata, clean/not-adopted reported state, no symlink or path traversal, optional exclusive-create JSON output. Does not authenticate trusted manifest by signature, validate actual Git history or re-execute any scientific operation. Exact same script and manifest bytes executed in isolated container on all mounted 38 files; RECEIPT_GRAPH_VERIFIED, 175 refs, 28 ZIPs. Git blob hashes independently checked against repository. Added tests/test_frozen_receipts.py (127d2ec, blob 7ac1a0bc39c9c01951a5ecdca704f196be0c390e), exact file executed in isolated container with exact script: 8 passed in 0.07s. Positive graph test with immutable files, negative changed/missing receipt, unknown parent, missing ZIP member, wrong parent count, dirty and adopted state. This is not a full checkout test or numerical science replay. No new branch, project directory, acquisition, scientific algorithm or status change. Full KDG61/NGC2146sat regression and broader source/test inventory remain pending. Do not mix byte integrity with predictive accuracy.

Local verification (all commands offline after pull, stop on nonzero exit; no unnecessary FITS re-read):
```powershell
Set-Location "C:\Users\frigi\Documents\PhD\Desidera"
git pull --ff-only origin science/bk5n
if ($LASTEXITCODE -eq 0) {
    python -m pytest -q tests/test_frozen_receipts.py tests/test_observation_evidence.py tests/test_photometry_contracts.py tests/test_observation_lineage.py
    if ($LASTEXITCODE -eq 0) {
        $root = "C:\Users\frigi\DESIDERAProjects\BK5N"
        $stamp = [DateTime]::UtcNow.ToString("yyyyMMddTHHmmssfffffffZ")
        python scripts/validate_frozen_receipts.py --directory "$root" --manifest docs/qa/DB02_BK5N_RECEIPTS.tsv --output "$root\core-01b-frozen-receipts-$stamp.json"
    }
}
```
Return pytest summary and core-01b-frozen-receipts-*.json or traceback. Next CORE-01b source/regression inventory, then CORE-01c scientific status/dependency integration. CORE-02 stellar calibration/PSF follows core readiness. Existing PSF/z/accuracy/uncertainty/science holds unchanged.


## 10. CORE-01b execution — local frozen receipt graph confirmed; numerical regression next

Receipt core-01b-frozen-receipts-20261201T0018402086749Z.json, 32457 bytes, SHA-256 1125575b4520554b332c0842dbd2603c8b5206a29c42beb87b060b763a4c8b4a. Independently rehashed every one of the 38 mounted historical files; all agree, exact sizes and 28 ZIP CRC checks. Reconstructed each original JSON's declared parent mapping and commit/status, exact equality with report. All 175 references resolve and graph acyclic, two declared roots, 98085033 bytes. Report manifest raw SHA256 2cd1e815104d4d8b261c8c15306228098978517cdd325fd74873e1d8e890d0b6 differs from earlier LF hash only due to Windows CRLF. Independently reconstructed all rows from the original files and both exact hashes: LF 9039dcfdc962bed5034dbd358e284e05e82de1aec27e0a191880823337116c47 (Git blob b8410afae1b7c14249dedc23a83392989f3d6ed4); CRLF 2cd1e815104d4d8b261c8c15306228098978517cdd325fd74873e1d8e890d0b6. Preserve raw-byte fingerprints; no need to rewrite manifest or change checkout configuration. Local report has no execution commit of validator or pytest results; command previously supplied gated report execution on pytest exit 0, but observed counts and skips not independently established. No new FITS validation or numerical rerun. CORE-01b RECEIPT_GRAPH_PASS (both local and independent audit). Historical result immutability is not current-code numerical equivalence.

### CORE-01b numerical regression baseline — READY NOT RUN

Select an explicit headless suite from the current source, not all GUI/network tests or new object-specific drivers. Fetched and inspected these exact existing test files; source blobs at this checkpoint:

| Scope | Test file | Git blob |
|---|---|---|
| CORE-01a integrity and support | test_observation_evidence.py | b53c9d29fbfac1027a137d98c3791c3be48ad387 |
| CORE-01b receipt graph | test_frozen_receipts.py | 7ac1a0bc39c9c01951a5ecdca704f196be0c390e |
| Native units, WCS and masks | test_photometry_contracts.py | 8723e537b8ce1f5f36b2318b3559d1be92a7a8b5 |
| CCD overlap | test_observation_lineage.py | 219ad8a9f06e59db64604b118d227b2e1b4e48c3 |
| Assets, cache key, dataset combinations | test_dataset_registry.py | ec8c2e3c48c5776a97a9f37469c33493820c5af1 |
| Uncertainty propagation | test_uncertainty_budget.py | e057c2eadd03304deb6e75c8609b0e1c5b5aa3f2 |
| Stellar contamination, annular inference | test_stellar_annular_diagnostics.py | 6675af1cf4ace077be2ca0590f7f802b2b187867 |
| Radial models | test_radial_models.py | 2f8196d825b6cbe01c4249ad74d33160fab03795 |
| Native annular diagnostics | test_native_annular_diagnostic.py | 7b7b87b3a5f82c326eb426281b065f69220633cf |
| Block covariance | test_block_covariance.py | 61f164ffe119abe1b36cc9dcd7e71192d0c99a09 |
| Geometry inference | test_geometry_inference.py | ad6fc01d14d60d1b56b94ca24c034993f84e9a90 |
| Native workflow | test_native_workflow.py | 9caa41adc851e9b45ccde5e46b51fd6feaa201e4 |
| Asymptotic diagnostic | test_asymptotic_diagnostic.py | 82abd2c71934b7c7d1099e343cf13b4e98fe6529 |
| Pixel injection | test_pixel_injection.py | 2a379f4a36afd9d9afdafaf95eda40f42d50ce9e |

These tests are selected because they cover existing numerical operators and data contracts, including regression cases documented in NGC2146sat annular diagnostics. They are not full real-data replays of that galaxy or KDG61. No current test success claim. PySide-dependent joint-launch/review suites are excluded from this increment. A source path named tests/test_workflow_dependencies.py did not exist; inspect actual DAG test names when starting CORE-01c, rather than invent coverage. No numerical changes or full-suite acceptance. Run from clean authorized branch, capture exact commit, interpreter, versions and module import path plus actual JUnit XML, exit status and all skipped/failed cases. Test outputs in existing BK5N project root. No new survey acquisitions, no new source directories. Require astropy and photutils import preflight so missing scientific optional dependencies are not confused with a passing skipped suite. If an exact checkout or dependency preflight fails, stop; if any test fails, keep XML/log and diagnose before further core changes. Use existing tests, no duplicate framework. Original FITS real-data regression remains separately pending; no holdouts touched.

```powershell
Set-Location "C:\Users\frigi\Documents\PhD\Desidera"
git pull --ff-only origin science/bk5n
if ($LASTEXITCODE -ne 0) { throw "Git update failed" }
if (git status --porcelain) { throw "Require clean checkout" }
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
$stamp = [DateTime]::UtcNow.ToString("yyyyMMddTHHmmssfffffffZ")
$base = Join-Path $root "core-01b-regression-$stamp"
$commit = git rev-parse HEAD
$envinfo = python -c "import sys,json,numpy,scipy,astropy,photutils,pytest,lsbpipe; print(json.dumps(dict(python=sys.version,executable=sys.executable,numpy=numpy.__version__,scipy=scipy.__version__,astropy=astropy.__version__,photutils=photutils.__version__,pytest=pytest.__version__,lsbpipe=lsbpipe.__file__)))"
if ($LASTEXITCODE -ne 0) { throw "Scientific dependency preflight failed" }
$tests = @(
    "tests/test_observation_evidence.py"
    "tests/test_frozen_receipts.py"
    "tests/test_photometry_contracts.py"
    "tests/test_observation_lineage.py"
    "tests/test_dataset_registry.py"
    "tests/test_uncertainty_budget.py"
    "tests/test_stellar_annular_diagnostics.py"
    "tests/test_radial_models.py"
    "tests/test_native_annular_diagnostic.py"
    "tests/test_block_covariance.py"
    "tests/test_geometry_inference.py"
    "tests/test_native_workflow.py"
    "tests/test_asymptotic_diagnostic.py"
    "tests/test_pixel_injection.py"
)
python -m pytest -q -ra --junitxml="$base.xml" @tests 2>&1 | Tee-Object -FilePath "$base.log"
$code = $LASTEXITCODE
[ordered]@{
    git_commit = $commit
    git_commit_after = (git rev-parse HEAD)
    git_dirty_after = [bool](git status --porcelain)
    environment = ($envinfo | ConvertFrom-Json)
    tests = $tests
    pytest_exit_code = $code
} | ConvertTo-Json -Depth 5 | Set-Content -Encoding utf8 "$base.json"
Write-Host "pytest exit code: $code; reports: $base.*"
```

Return XML and JSON and log if any fail/skip. Next audit actual per-test outcomes and exact source commit, then address CORE-01c using existing workflow DAG and science-adoption gate. Keep existing science holds; neither a receipt graph nor a green synthetic suite can establish predictive accuracy. No new algorithms changed at this checkpoint.


## 11. CORE-01b.2 execution — selected numerical regression PASS WITH SKIP

Researcher supplied core-01b-regression-20261201T1052059112700Z.log, 738 bytes, SHA-256 bd4c0eaada8a1b9eae8fb3775949dbbb8c8c72472bed9b82dab5dfb368268064, UTF-16 BOM. Observed pytest summary: 93 passed, 1 skipped in 31.44s; no reported failures. The skip is tests/test_dataset_registry.py:244, filesystem does not allow creating symlinks. Inspected exact current test source (blob ec8c2e3c48c5776a97a9f37469c33493820c5af1): test attempts a symlinked index and directory pointing outside project, so skip leaves that negative-control coverage unconfirmed in this Windows environment. Do not disable or weaken this test. JUnit XML and environment/commit JSON not supplied. Cannot authenticate the exact execution commit, per-test identities or dependency versions from log alone. Record researcher-reported selected suite PASS WITH SKIP, provenance partial. Same historical receipt report SHA256 as section 10; independently rehashed 38 underlying files and checked all 28 ZIP CRCs again. This is not a new observational replay or full repository CI. CORE-01a real input gate and CORE-01b receipt graph previously passed; no new scientific adoption.

## 12. CORE-01c first increment — diagnostic receipt freshness, isolated tests PASS

Extended existing src/lsbpipe/photometry/workflow_dependencies.py in place (commit 72278b399427525fcd853005ee92f3e1342b7176, blob 77d57779dad7b8d6df1669dd50eb39b4d43bc7b1). Existing 11-stage DAG, invalidation function, PSF lineage and all-required-band science gate untouched. Add make_diagnostic_stage_receipt and inspect_diagnostic_stage_receipts. Scoped receipt binds stage, explicit recipe SHA256, artifact SHA256, exact named immediate-parent receipt hashes and canonical receipt digest. Recipes must be supplied by caller and bind actual relevant source/config/environment fingerprints; helper does not derive or authenticate them. Exact expected recipe map for all 11 stages; distinguish CURRENT_DIAGNOSTIC, MISSING, INVALID_RECEIPT, STALE; propagate upstream invalidity and changed dependency identity in topological order. No mutation, I/O, scheduling, persisted-schema migration, science gate relaxation or automatic numerical reuse. All outputs scientific_photometry_authorized=false, artifact_bytes_verified=false, science_adopted=false. A self-consistent SHA256 record is not a signature or evidence of actual artifact content. Actual artifact rehash, recipe construction from real inputs, explicit status persistence and executor integration remain pending. A single graph scope is deliberately explicit; PSF reuse across contexts is not inferred.

Added tests/test_stage_receipt_freshness.py (commit 908b4c19c512d4dcab316409e87f34a32b4db6ab, blob 1d430cec6eb7267751a86e4c3ddaba21f5f4724f). Executed exact module and exact test file in isolated Linux container, both Git blob hashes matched current repository fetch: 28 passed in 0.08s. All 11 recipe mutations, four representative upstream artifact replacements, manual mask-only rebuild, missing PSF, invalid hash/identity/status/adoption/parent map, invalid expected map, deterministic dependency ordering, immutability and preserved empirical PSF gate. This is not a full checkout integration test. Scope chosen by developer for bounded metadata change, not scientific release. No new source directories, branches, survey acquisition or numerical algorithm modifications. BK5N remains active, DB03 deferred. CORE-01c DIAGNOSTIC_FRESHNESS_CONTRACT_IMPLEMENTED / ISOLATED_TESTS_PASS / LOCAL_INTEGRATION_PENDING.

Next run previously selected 14 headless test modules plus tests/test_stage_receipt_freshness.py in existing Windows checkout, preserving actual XML and environment/commit metadata (section 10 command with that one test appended and output basename core-01c-regression). Confirm source import from this checkout; report skip honestly. After that prioritize CORE-02 stellar growth QA/PSF implementation rather than prolonged provenance-only work. Real-data numerical regression KDG61/NGC2146sat and actual executor integration remain explicit outstanding tasks; do not mark whole CORE-01 or science validated. Do not use any of the 11 reserved holdouts, and do not weaken all-optical-band empirical PSF requirement.


## 13. CORE-01c local validation — PASS WITH SKIP; exact execution provenance supplied

First local attempt used stale e7520b94 and collected no tests (pytest exit4); no numerical failure. After explicit fetch and fast-forward, researcher supplied three matching artifacts core-01c-regression-20261201T1101210737169Z:
- XML 16424 bytes, SHA256 adefad626f5dbee3e9ac267636f5f04ce90c716dfe499c450f4fbcc76ffdcc60.
- JSON 1696 bytes, SHA256 03523dd5946f42b2f04f7885040d0e710d25728e5feb6bc41531778dd444b179.
- LOG 740 bytes, SHA256 e4fdda969930ef75c9a2690bd866d53782dc1df1e954ab3759f25d91e4a5f299.

Independently parsed XML and JSON and checked the log. Exact reported execution commit before/after c2886fbaf809fdced0de3d80dc9a87bb44748928, clean after, exit0, lsbpipe imported from the existing local src checkout. Python 3.10.11, NumPy 2.2.6, SciPy 1.15.3, Astropy 6.1.7, Photutils 2.0.2, pytest 9.2.0. 15 requested modules represented, 122 unique test identities, 121 passed, 1 skipped, 0 failures/errors, 18.409s XML. 28/28 freshness, 14/14 observation evidence, 8/8 frozen receipts, 18/18 photometry contracts, 8/8 observation lineage, 10/11 registry, 5/5 uncertainty budget, 8/8 stellar annular, 3/3 radial models, 2/2 native annular, 7/7 block covariance, 4/4 geometry, 2/2 native workflow, 2/2 asymptotic, 2/2 injection. Same registry symlink negative-control skip; no attempt to weaken protection. This is selected headless regression, not full CI or real FITS numerical replays. CORE-01c CONTRACT LOCAL REGRESSION PASS WITH SKIP. CORE-01a synthetic evidence now present. Recipe fingerprint construction, artifact byte verification, executor and persisted-state integration and real KDG61/NGC2146sat regressions remain open; scientific gates unchanged. Proceed to CORE-02 rather than expand infrastructure indefinitely.

## 14. CORE-02a — signed stellar growth and sky-tail QA

Inspected actual existing psf_empirical.py (blob 7e0d16753b709819315a3cacdc584e1811d02d76), psf_star_quality.py (c46e439f57c4725c7a9527214571a90e779e6060), psf_holdout_qa.py (81c2e84afba2fd8249e2adfc30932867f217169b), psf_moffat.py (a0ed3f50f8bd3df9f9610466c21665a325398672), frozen BK5N factorial/joint-radius drivers and T05j reader. Existing core moments, Gaia-only nonholdout sample width, local annular sky sensitivity, signed model/holdout growth, independent wing tests are retained. Do not conflate pre-fit observed aperture growth and model-vs-heldout growth. T05j contamination example motivates a separate pre-fit observable, not another PSF solver.

New src/lsbpipe/photometry/psf_growth_qa.py commit c1ec2d9607830e0c88009dd3f3738378b78ec4e6, blob 498c25c17877afd19d34170bb5cd41f3fa02c5fe. Pure opt-in inspect_stellar_growth: ordered positive radii, explicit per-ratio bounds, signed aperture and shell flux, normalization to largest *sampled* aperture only, local p01/p99 distances from median in supplied MAD-sigma units, explicit unavailable/nonpositive/nonfinite flags. No data modification, calibrated encircled energy, significance, PSF or sample adoption. Caller must ensure consistent native support and local sky; no independent proof of validity. No default screening thresholds, automatic holdout exclusion or integration into build_empirical_coadd_psf. tests/test_psf_growth_qa.py commit b869849e6ad731f8885d9769a36d88eaf0ce50c8 blob 5433657601d4104d6d65bd11b5540dd3cad72b6d. Exact module/test file executed in isolated Linux package path; 14 passed in .05s. Both tested Git blob hashes independently matched repository fetch. Cases: good growth, polluted growth/sky, signed negative shells, zero/negative/nonfinite flux, unavailable MAD and sky ordering, malformed explicit recipe, positive flux-scale and affine sky invariance. Full checkout regression of new module not yet run.

Offline diagnostic replay on original T05j JSON SHA256 efc0aeec7e982442ec9a2be79fb90863dc7db9cde3c68cf8876c68b8f013a7cd. Only previously eligible measurements (status DIAGNOSTIC, centroid_screen and positive_flux). Diagnostic recipe explicitly chosen after seeing the historical contamination example: R=2,3,4 arcsec, F2/F4 in [.5,1.2], F3/F4 in [.75,1.1], both sky-tail distances <=8 MAD-sigma units. Not preregistered independent validation, not a calibrated threshold or universal FWHM-independent rule. Coadd/77275/82106/101637/123206 original eligible 30/22/15/19/15, within bounds 30/22/14/19/15; one flagged, no underconstrained within eligible subset. 101 measurement records of 33 selected Gaia IDs; not 101 independent stars. Gaia 1067176880589255552 on82106 only: ratios .0322032582/.2537648779 and lower/upper sky tails 3.30210566/774.5995322 MAD-sigma, all three flags. This reproduces already known anomaly, not discovery or completeness proof. All original pairwise common-ID cohorts and 345 magnitude differences recomputed (tolerance 1e-12 mag). Conditional subset comparison for R4:

| pair | old N | subset N | old median dm | subset median dm |
|---|---:|---:|---:|---:|
| coadd / 77275 |20|20|.04241431|.04241431|
| coadd / 82106 |15|14|.06952891|.06849643|
| coadd / 101637 |18|18|.02495971|.02495971|
| coadd / 123206 |12|12|.05842863|.05842863|
| 77275 / 82106 |9|8|.00026368|-.00179508|
| 77275 / 101637 |15|15|-.02565757|-.02565757|
| 77275 / 123206 |10|10|.02688774|.02688774|
| 82106 / 101637 |10|9|-.06541999|-.05096848|
| 82106 / 123206 |0|0|--|--|
| 101637 / 123206 |6|6|.02434568|.02434568|

Retain original T05j cohorts/reports; subset medians are sensitivity only. The large 82106 outlier is not the main cause of the coadd-relative median difference, while some inter-CCD differences are sensitive. Other CCDs still weight-only, no quarantine pixels used. No correction adopted and no independent calibration. This replay was directly executed using the exact new helper on stored summaries, not a new native pixel measurement. Reproduction uses the following simple adapter: for each eligible record v, inspect_stellar_growth(radii=(2,3,4), signed_fluxes=[v["flux_nMgy"][str(float(x))] for x in (2,3,4)], ratio_bounds=((.5,1.2),(.75,1.1)), sky_median=v["sky_raw"]["median"], sky_mad_sigma=v["sky_raw"]["mad_sigma"], sky_quantiles=v["sky_raw"]["p01_p99"], max_sky_tail_sigma=8). Compare median of existing delta_mag["4.0"] for common Gaia IDs before and after restricting both records to WITHIN_DIAGNOSTIC_BOUNDS. Do not use this to censor independent PSF holdout performance.

Next: local selected 15-module regression plus tests/test_psf_growth_qa.py (expected 135 passed, 1 known skip, not actual until run). Reuse exact prior JSON tests list, check branch/fetch/fast-forward and minimum commit before run. CORE-02b should move from fixed summary-based flags to native pixel-integrated, seeing-aware growth, local sky and centroid response on same frozen Gaia cohorts; measure on identical support with independent heldout validation, distinguish training screening from holdout diagnostic flags, propagate all failure reasons. Include synthetic contaminated stars and actual BK5N PSF baseline; no new acquisition. Do not add automatic PSF selection or replace existing empirical gates on the basis of T05j. No new branch/directory or main merge. CORE-02a IMPLEMENTED / ISOLATED TESTS PASS / HISTORICAL DIAGNOSTIC REPLAY COMPLETE / LOCAL REGRESSION PENDING.


## 15. CORE-02a local regression — PASS WITH SKIP

Received core-02a-regression-20261201T1111104534455Z JSON (1123 bytes, SHA256 e4b3cb88cd61cc1ddb62d1d895481c6ed323b10da5f7beb51eb4df102d2e024a), XML (17765 bytes, aa1ba2cd54c55c2e207a5a3d2ee7df029a99ec673f0d31fbd7b2cfce22194a38), LOG (740 bytes, 502e72253c74fb00db1025fbd11b098143b3adfc3f98718f1ae5683d81f8b5fe). Independently parsed all three: exact reported ee05f562bf75cc7e387ddfc04e95fa795ae71a27 before/after, clean after, exit0, 16 requested modules and 136 unique cases, 135 passed, 1 skipped, no errors/failures, XML 20.296s. All14 growth QA cases passed. Same Windows symlink skip. Environment versions not recorded in this run; do not assert identical versions from earlier run. No new scientific acceptance.

## 16. CORE-02b first increment — native growth on fixed cohorts, READY NOT RUN

Extend existing psf_growth_qa.py commit 4e29dd12215098e8bafb92c904314e9ee4631707, blob 6f86d4d7c2d02f101aaf69a70aedc4e9339f4805. Native pixel-plane circular fractional aperture weights via 16x16 midpoint boundary quadrature, no image interpolation or exact celestial solid angle claim. Explicit boolean support, disjoint sampled sky annulus, sky >=35 valid pixels, >=50% center samples, >=4 occupied octants, plane rank/condition gate. Compare median constant versus unweighted plane using identical sky samples, no clipping or adoption. Signed measured-support fluxes, geometric and valid fractional areas, ratios only when every aperture has full support and all fluxes positive. No restoration or total flux inference. The fractional integration assumes uniform intensity within a native pixel, not a model-integrated subpixel stellar response. Fixed centers in this increment; centroid sensitivity, calibrated errors and predictive model comparisons remain subsequent work. New 8 cases appended to tests/test_psf_growth_qa.py (8990c86, blob 16e38bd379da31487b1ca7ab97d5c5b090c5bf79) check plane/area closure, missing core, negative flux, sky/stamp failure, malformed recipe and invalid native support. Not executed here.

New scripts/validate_native_stellar_growth.py commit 0aa1c2e59e442eff04208e53c342c9c830b42ec6, blob 3d4a6fa06acaa0f6b14d7774275a079870b2ab44. Derived from inspected frozen T03b driver (blob 2add0e1b71c9c962b8ada33e81ee2874f1578f1a); original frozen driver unchanged. Six parent hashes including exact T03b 4ebb21eca6476fab265088c995062e4b3b45d071f89d8fa5a44628fa1f5d3c4b, exact prior dependency versions, original22 file hashes before/after, identical star records and mask support hashes to T03b. All288 attempts, prior eligible61/78/78 in g/r/z, 217 total; train/holdout roles unchanged. Conditional comparison radii1/2/3 times original prior FWHM versus geometric mean of axes from frozen training-only joint4FWHM Moffat (no active bounds per receipt); same DAO centroid, sky 4.25–4.75 times prior FWHM and same masks for both. Prior FWHM 8.2254/5.5222/4.8867 px, trained axes g5.9252/5.6194 r4.5192/4.2340 z3.8215/3.6879 px. No new fit, no local spatial FWHM claim, no thresholds applied to select stars, no holdout exclusion on residuals, no empirical kernel adoption. Compare native growth only, not transfer or true total encircled energy. New helper, tests and driver not executed in this chat; no assertion of PASS. No new acquisition, branch or directory. Next local selected16-module regression (8 new cases expected, 143 pass/1 known skip if successful), then real replay. Preserve all failures. CORE-02b READY / VALIDATION PENDING.

## 17. CORE-02c — fixed robust sky sensitivity (PROPOSED / LOCAL REPLAY PENDING)

Input review: all six frozen parent SHA-256 values match the CORE-02b receipt; the local regression XML reports 144 cases, 143 passed and one skip, with no failures or errors. CORE-02b ZIP SHA-256 86f39c65122d569da4918d89a98aff9ba8b97a90c21c958406e9ec1680e46bde. Retain the existing driver and default behavior. Optional `--previous-report` activates exact parent verification and replay of legacy band records (float tolerance rtol=1e-10, atol=1e-12; identities and structure exact). The four comparative recipes share all sky center pixels and the same fractional aperture support. New fixed exploratory recipes: Huber IRLS with residual MAD scale, c=1.345, 100 iterations, relative tolerance 1e-8, max weighted design condition 1e6; and the same IRLS with initial weights inverse to occupied octant counts, mean normalized to one. Neither is optimized on observed training or holdout data. No noise likelihood or calibrated uncertainty; weights are robustness diagnostics, not IVAR. Retain failed fits, signed flux and full-support positive-only ratio convention; no restriction to [0,1]. Existing holdout already inspected: no independent adoption evidence. Save per-pixel sky values, effective weights, residuals, sector medians and the masked stress-star stamp for g/star-0114, alongside paired CSV and frozen cohort records. Stress stamp uses zero outside valid support, not an unmasked science image. Model closure deferred to CORE-02d; frozen signed ePSF arrays and Moffat artifacts exist but sampling conventions need verification. No PSF, wing, spatial transfer, covariance or sky adoption. Five new synthetic tests plus 22 existing growth tests passed in isolated Linux environment (27 passed); exact Windows regression and native FITS replay not run here. No new acquisition, branch or project directory.


## 18. CORE-03d local replay — bounded PSF sensitivity complete (2026-12-01)

Receipt `core-03d-psf-stress-20261201T145253677158Z.zip`, SHA-256 ff849e3ade614cac66c3c55f7105f06e70db97effde9cc303b56a2fd0f274c49, execution commit 1a23d15532e007942245614224659b934ea17c48. ZIP CRC clean. Six of ten immediate parent hashes independently matched (download, Moffat, aperture, spatial target, original joint scene, finite bridge); the other four parents were not independently mounted for this review. All 18 baseline numerical parameters, magnitudes, compact fluxes and objectives exactly reproduce archived P7a values. Group IDs, counts, data means, formal variances, original compact templates, scales, skies, support digest and source record equal archived values. 171884 pixels / 546 groups. All 144 alternative fits diagnostic-not-adopted, no blocked fits. Recomputed all paired magnitude, color, Re and n deltas exactly; largest flux closure error 8.53e-13 nMgy. Raw FITS not mounted; original input immutability and self-test pass are reported by local driver. No new pytest receipt.

Across eight artificial unit-mass redistribution cases (1/3/5% in 4–8 or 8–22 FWHM in both g and r, plus 5% outer component in either band alone), maximum absolute diffuse magnitude changes g=.00136459, r=.00224467 mag; color=.00163054 mag. Baseline 18-configuration magnitude spans g=.17166778, r=.19610898, color=.04485599 mag. Max fractional Re shifts 2.05194/1.47284%, max absolute n shifts .00855170/.01117926. Outer 5% both-band case: compact fitted flux increases 5.11–5.51% for nonzero point/Gaussian components. These are sensitivity comparisons, not decomposed error variances or bounds on real scattering. No empirical physical wing kernel, no neighbor-light or new sky model, no adopted photometry, z HOLD. Propose stopping additional same-brick wing experiments for diffuse gr integrated photometry under checkpoint stop rule; scientific wing validation remains HOLD/UNDERCONSTRAINED.

Retrospective CORE-04 pilot using archived CORE-02d finite F1/F2 residuals, training FWHM and joint_4fwhm model: for each band fit an intercept or OLS plane in standardized native x,y (standardization from training only), using all observation/model-supported rows and fixed roles; no ePSF-common-support restriction required for this single-model diagnostic. Train/holdout counts g42/15, r59/14, z57/17. Holdout MAE in percentage points, intercept to plane: constant sky g1.85159->1.94122, r1.54003->1.06477, z2.42536->1.70481; Huber sky g2.38824->2.42597, r1.54480->1.11782, z2.58160->1.84404. Previously inspected holdout; no correction selected, no independent spatial or exposure transfer. CORE-04 retrospective pilot only; independent validation remains HOLD. Proposed next active increment: review frozen T10a controls, T02a weight audit and T02c robust-scale factorial against existing block_covariance/uncertainty operators; avoid re-running frozen benchmark solely to increase sample counts. No target-scale covariance calibration, no science flags promoted, no new branch or directory.
