# DB01 KDG 61 — development benchmark closeout (2026-11-30)

**Development case: COMPLETE_WITH_LIMITATIONS. Photometric accuracy: NOT PASSED. Uncertainty calibration: HOLD. Scientific adoption: HOLD.**

This is the consolidated end-of-case record, not a release certification. The chronological [protocol and quantitative checkpoints](DB01_KDG61_BENCHMARK.md) retain detailed settings, literature provenance, per-trial comparisons and decisions. The [evidence ledger](DB01_KDG61_EVIDENCE.csv) identifies the available local receipts by SHA-256, JSON member and recorded execution commit. This report supersedes initialization NOT_RUN labels only where execution evidence exists.

## 1. Identity and benchmark scope

KDG 61 / KDG 061, DB01, RA 149.261250 deg, Dec +68.591667 deg (ICRS), M81 group; development, regular (initial sample class, not a conclusion about the morphology). Source branch science/ngc2146sat at 01670fbee0eb46cd7f0a9f643e1f8ba88a3f4c97; DB01 branch science/kdg61. The initial benchmark sample has 24 objects (13 development, 11 holdout); NGC2146sat remains a separate regression anchor. Do not select or tune a method on holdout objects. External-field injections below are not object-level holdouts.

Original data root: `C:\Users\frigi\DESIDERAProjects\KDG61`. Source checkout: `C:\Users\frigi\Documents\PhD\Desidera`. Native DR11 North g/r are the primary data; DR9 North is a related-reduction diagnostic only. z is blocked by a diffuse-profile anomaly. No Legacy i measurement. External validation uses published reference parameters only; no CFHT/HSC re-reduction or additional FITS acquisition required. Public-image discovery/retrieval is historical optional evidence, not an acceptance prerequisite.

## 2. Execution map and scientific disposition

| Work package | Executed evidence (see ledger for exact timestamp/hash/commit) | Outcome |
|---|---|---|
| Input and native footprint | preflight (112127, 124359, 133008), candidate manifests | Initial 33 products downloaded across three bricks; five-brick gr wide field; per-pixel coverage and WCS assessed. Main target brick 1492p685. No automatic science selection. |
| PSF0 baseline | psf0 (112900) | Empirical g blocked for negative ringing (2.546% vs 2.5% screen); r/z experimental core only. |
| PSF alternatives | psf0-seeing-scaled, psf0-moffat-baseline | Seeing-scaled g isolation insufficient; baseline Moffat positive finite 31-pixel kernels with disjoint held-out stars. Core hypothesis only; not adopted. |
| Broad wings | wings | 16 disjoint bright stars per band; no validated wing or spatial transfer model. |
| Single-brick sky | sky | 24 hull-blocked configurations; field too limited for required target guard; no plane or sky adoption. |
| Native aperture and band audit | aperture, band-audit, release-audit | Common grz aperture stress; diffuse z profile anomalous in both related DR9/DR11 North products; stellar flux comparison cannot certify diffuse calibration. z HOLD. |
| Geometry | geometry, geometry-stability | Linear free fit unstable and dominated by a few blocks; robust fixed/free trials more stable. Freeze median free geometry as diagnostic, not final structure. |
| Signed native annuli | annular | 240 profiles; 22 five-arcsec rings to 110 arcsec, eight sectors, explicit support and coverage. Keep observed flux separate from extrapolation. |
| Conditional GLS and residual atlas | annular-gls, residual-atlas | 24/32 interior full rank; 8 coverage-blocked. Held-out noise validation failed; positive residuals not evidence for a halo. |
| Initial injection | injection | No injection executed: six positions coverage-blocked and three guard-blocked. Do not count as successful recovery. |
| Wide field environment | widefield, widefield-mask-audit, widefield-environment | Five native primary bricks; M81 giant catalogue disk identified (L4/5022052, 2430 arcsec radius). Omission tested only as environmental stress, not clean-sky classification. |
| Extended support and scene | extended-aperture, outer-scene | Signed curves through 300 arcsec, no demonstrated asymptote; outer catalogue masking removes substantial area and blocks coverage. No physical truncation at 140 arcsec. |
| P5.1 annular injection | wide-injection | 20 planned positions, 4 guard-blocked, 16 scene footprints; 56 eligible/72 coverage-blocked truth-mask-radius configurations. Numerical closure; real recovery inadequate. |
| P5.2 robust spatial | spatial-injection | Same observed support, native 64-pixel block responses, joint gr soft-L1; improves recovery over GLS. |
| P5.3 stratified spatial | stratified-injection | Exact support/flux/variance recombination, same finite core; further relative improvement; freeze candidate at baa05c39c8816fc5fc8a52760ab8814415339482. |
| P5.4 external-field transfer | four preflights (145629, 145712, 145756, 145854), external-transfer | Predeclared distinct sky fields, no retuning. Relative advantage reproduced; absolute accuracy still fails exploratory targets. |
| P6.1 target replay | spatial-target | 18/24 interior fits, 6 coverage-blocked; P5.2/P5.3 almost identical for actual galaxy. |
| P6.2 partition audit | target-partition-audit | 97.7637% of native observed support inside catalogue disk union; out-of-domain relative to injections. |
| P6.3/P6.4 literature | protocol reference audit and conditional comparison | Published integrated-light and resolved-star references distinguished. Significant CFHT magnitude discrepancy unresolved; some catalogue rows and radius conventions pending. |
| P6.5 uncertainty | protocol uncertainty budget | Sensitivity and recovery distributions assessed; not calibrated for target, no final error bars. |
| P7 closeout | this report + evidence ledger | Development record complete with limitations; no promotion of scientific results or candidate defaults. |

## 3. Quantitative algorithm comparison

The replay cohort uses the same eligible 56 truth/radius configurations (two skies each, 112 real-background trials). Four extra tested centers are a small additional cohort, not pooled here. The external cohort has 16 prespecified positions, 49 eligible/15 coverage-blocked truth/radius configurations, 98 real-background trials per estimator.

| Estimator | Replay interior / 112 | Replay joint pass / 112 | External interior / 98 | External joint pass / 98 |
|---|---:|---:|---:|---:|
| Annular GLS | 88 | 5 | not run | not run |
| Spatial linear | 95 | 11 | not run | not run |
| P5.2 spatial robust | 110 | 30 | 95 | 20 |
| Stratified linear | 93 | 11 | not run | not run |
| P5.3 stratified robust | 110 | 48 | 94 | 32 |

The joint engineering test uses both abs(dm)<=0.10 mag, abs(dcolor)<=0.05 mag, both abs(relative Re error)<=0.10 and both abs(dn)<=0.15. These are exploratory tolerances, not science certification criteria. Failed fits are retained in the denominators; coverage-blocked cases are reported separately.

Replay paired interior trials: 105/110 improve in mean absolute g/r magnitude error, paired median 0.126666 -> 0.093221 mag (26.4% reduction). External: 91/94 improve, 0.1343 -> 0.1009 mag (24.9% reduction). P5.3 joint pass is 42.9% in replay and 32.7% in external scenes; relative superiority does not establish absolute accuracy. The four external fields are 1444p685, 1539p685, 1491p665, 1491p705. Relative improvement is present in all four, but repeated modes, nearby positions and common exposure lineage are not independent samples. Signal-only maximum magnitude error ~5e-6 mag demonstrates numerical closure under the same known geometry and finite core, not independent recovery of real galaxies. No upstream detection, deblending, PSF estimation, source photon-noise or CCD reduction in these injections.

### Why the real target is different

Native support within a=110 arcsec, median geometry, Gaia astrometric mask: 310022 pixels. 303089 inside and 6933 outside the ordinary source partition. 243 intersecting catalogue rows (218 centroids inside); mean multiplicity 3.9092; 90.0975% of support inside at least two disks. REX union 82.5622%; 16 capped 30-arcsec disks cover 77.1829%. The ordinary partition contains observed target light as well as contaminants; membership is not determined by the audit.

Comparison with injected extended truth at 110 arcsec: development median 23.976%, maximum 44.759%; external median 24.955%, maximum 37.332%; actual target 97.7637%. Consequently the P5.3 spatial partition essentially degenerates toward the unpartitioned estimator in KDG 61. The numerical improvement in low-occupancy control scenes cannot be directly transferred to its uncertainty or membership assignment.

## 4. Conditional photometry (not adopted)

Reference configuration: median_free / gaia_astrometric / P5.3 / zero additional sky / 110 arcsec. Native signed observed support, no correction for extinction. AB magnitudes, angles in arcsec except PA in degrees east of north.

| Quantity | g | r |
|---|---:|---:|
| Observed aperture flux, nMgy | 821.993218 | 1552.886713 |
| Observed aperture magnitude | 15.212829 | 14.522151 |
| Conditional model total magnitude | 14.961829 | 14.260876 |
| Re semimajor axis | 65.60318 | 65.11234 |
| Circularized Re | 49.15841 | 48.79061 |
| Sersic n | 1.118189 | 1.115244 |
| Central model SB, AB mag/arcsec^2 | 24.08826 | 23.37611 |
| Model SB at Re | 26.16562 | 25.44711 |
| Mean model SB within Re | 25.41527 | 24.69801 |
| Model fraction outside a=110 arcsec | .241467 | .237739 |

Shared q=.56149498, PA=49.077789 deg; geometry center offset east +3.866235 arcsec, north +3.425250 arcsec from input coordinate. Observed aperture g-r=.690678; conditional model g-r=.700953. Not reconstructed observed whole-galaxy flux. Nine eligible P5.3 configurations span g=14.883946–14.962783, r=14.192949–14.269057, g-r=.678–.706, Re_g=65.60318–69.44254 and Re_r=64.87092–68.58541 arcsec. The ranges are sensitivity extrema, not confidence intervals. No adopted value or symmetric uncertainty.

## 5. Independent literature comparison

See full reference register and source caveats in the protocol, P6.3/P6.4. Earlier ground-based values are sometimes available only through the 2000 literature discussion; these are not independently reverified primary tables.

- Carlsten et al. 2019, CFHT integrated light: preprint Re=35.3 arcsec (axis convention unresolved), M_i=-12.6, (g-i)_0=.39; reconstructed g_0=15.6074 for D=3.66 Mpc. Model g is .646 mag brighter even before extinction correction; observed aperture g is .395 mag brighter. Filter, extinction, aperture and scene differences remain uncontrolled. Do not force agreement.
- Sharina et al. 2008: Re=48 arcsec (HST), 49 arcsec (SDSS transformed B/R). Close numerical agreement with circularized DESIDERA Re, but exact radius definition and aperture need confirmation.
- Okamoto et al. 2019: resolved RGB density Rh=81.6 arcsec, n=.40, q=.72, PA=53.1 deg. Different tracer; cannot be used as exact integrated-light ground truth. PA difference ~4 deg.
- Makarova et al. 2010: compiled q=.58; close numerical match, not independent new integrated photometry. Projected HII and central GC require physically distinct treatment.
- Cook/LVL and ELVES rows pending, CDS availability limitation. Kim & Lee HSC regional SBF color is not a global color.

## 6. Uncertainty and failure register

| Term | Evidence | Status |
|---|---|---|
| Formal diagonal aperture noise | .001271/.001749 mag (g/r) | diagnostic only |
| Additional sky | up to .05362/.03850 mag in paired trials | sensitivity measured, no adopted sky |
| Geometry | .02224/.02730 mag for fixed_seed vs median_free | partial sensitivity |
| Two-source stress | .00095/.00818 mag model change; aperture support also changes | partial, not membership truth |
| Recovery | external 110-arcsec medians -.057 to -.084 g, -.076 to -.128 r across tested truth/sky combinations | out-of-domain for target |
| Noise covariance | 29 held-out tiles, RMS 2.95224/2.59682, maximum standardized residuals 14.29324/10.75159 | failed calibration |
| PSF | finite core hypotheses; wide wings/local transfer not validated | HOLD |
| Extrapolation | ~24% of model light outside fitted radius | HOLD |
| Source membership and shredding | nearly saturated partition | HOLD |
| Calibration/passband transformation | not measured here | HOLD |
| z diffuse profile | persists in related North releases | HOLD |

Do not add heterogeneous sensitivity ranges in quadrature, multiply errors by the held-out RMS as a repair, infer a confidence interval from fit extrema, or correct target magnitudes by subtracting an injection median bias. No science acceptance based on a single literature radius or engineering recovery pass.

## 7. Transferable engineering lessons and next gates

Keep all DB01 findings experimental. The following are **requirements/proposed diagnostics**, not evidence of generic implementation or adoption:

1. Native coverage: enforce observed support and primary ownership; separate target and sky footprints, retain negative bins and do not fill excluded flux.
2. Environment-aware sky: explicitly report when a nearby giant galaxy's catalogue mask destroys background support. An unmasked environmental control is not automatically clean sky.
3. Spatial robust estimator: keep P5.2 and P5.3 frozen at their tested source version, compare on identical support and retain signed flux. Separate source strata without pretending cross-stratum covariance is known.
4. Occupancy diagnostics: record total/radial/block-level partition fraction, multiplicity, available strata, difference from injection calibration domain. Do not choose a universal cut at a threshold fitted on DB01.
5. Semi-resolved scene: distinguish target-associated detections, background sources and foreground stars. Frozen-catalogue coadd injections do not simulate detection/deblending; design independent scene tests before adopting this method for such objects.
6. Noise/PSF: independently validate wings, local core transfer, block covariance, calibration and interval coverage. Do not replace missing uncertainties by zero.
7. Multi-band QA: block anomalous bands, preserve passband conventions, avoid identifying related releases as independent.
8. Keep DB01 as a frozen development case. Next DB02 BK5N (151.167917, 68.255556 deg), same group but different scene. No tuning on DB01 to match literature. Compare frozen estimators before any separate generic change. NGC2146sat regression and untouched object-level holdout remain mandatory before promotion.

Reopen DB01 only for a documented generic improvement, calibrated uncertainty or new independently comparable published parameters. Retain the old receipt and fit configuration. Do not silently overwrite the baseline. A future benchmark status transition requires explicit gate evidence, not simply more iterations on KDG 61.

## 8. Reproducibility and archival checks

The ledger contains 42 files: 25 ZIP archives, 14 JSON documents (including the mutable download-report snapshot), two ECSV metadata tables and the original selection CSV. All 25 archive CRC checks and primary JSON parsing succeeded on the supplied copies. SHA-256 computed over original file bytes. ECSV hashes recorded; no claim of independent archive retrieval in the closeout. A check of available top-level parent-hash fields found 92 matching references and one missing distinct hash (three references): `f444df4f61b6080c2b04b603f9b9ffb62eac9d0bf320d47186efadb87581442b`, the initial PSF download-report snapshot. The available `download-report.json` has a different hash; it is a mutable historical snapshot, not that parent. Initial preflight embeds individual download hashes; recover the exact earlier report if possible. No synthetic replacement. Raw FITS are on the researcher's machine; immutable-original assertions are from the supplied run receipts, not newly verified remotely. Ledger references are not copies of the large archives in Git.

Use a clean checkout of science/kdg61. The evidence ledger records exact execution commits; inspect the corresponding scripts and --help at the indicated commit if replaying early steps. Existing later scripts require exact parent receipt hashes, so regenerated timestamped ZIPs are not interchangeable with historical parents. Prefer original receipts for audit and make separately labelled replay outputs. Do not rerun all downloads. To audit the local evidence without touching FITS:

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\KDG61"
$ledger = Import-Csv ".\docs\qa\DB01_KDG61_EVIDENCE.csv"
$results = foreach ($row in $ledger) {
    $p = Join-Path $root $row.filename
    $state = if (!(Test-Path -LiteralPath $p -PathType Leaf)) {
        "MISSING"
    } elseif ((Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash -ieq $row.sha256) {
        "MATCH"
    } else {
        "DIFFERENT"
    }
    [pscustomobject]@{File=$row.filename; State=$state}
}
$results | Group-Object State | Select-Object Name,Count
$results | Where-Object State -ne "MATCH" | Format-Table -AutoSize
```

The selection CSV or discovery metadata may live elsewhere; MISSING here means not present at this root, not scientific failure. A mutable download-report difference must be interpreted using its recorded historical role.

For explicit P6.2 audit replay only, from the existing repository (no downloads or new fits):

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\KDG61"
python scripts/benchmark_kdg61_spatial_target.py `
  --directory "$root" `
  --annular-report "$root\benchmark-annular-20261130T131238493374Z.zip" `
  --aperture-report "$root\benchmark-aperture-20261130T123517405094Z.zip" `
  --moffat-report "$root\benchmark-psf0-moffat-baseline-20261130T113534328645Z.zip" `
  --gls-report "$root\benchmark-annular-gls-20261130T131956973810Z.zip" `
  --environment-report "$root\benchmark-widefield-environment-20261130T134848461523Z.zip" `
  --external-report "$root\benchmark-external-transfer-20261130T151801260473Z.zip" `
  --partition-audit-parent "$root\benchmark-spatial-target-20261130T152209793543Z.zip"
```

This command is a documented existing entry point, not a new successful replay in the closeout. No numerical code changes, new science fits, independent raw FITS verification, test suite/CI execution or NGC2146sat regression performed during documentation closeout. No change to main, no merge, no new branch. 
