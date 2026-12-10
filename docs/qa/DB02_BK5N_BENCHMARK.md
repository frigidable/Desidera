# DB02 — BK5N: native Legacy photometry benchmark

Opened 2026-11-30. Development case initialized; P0 NOT RUN; accuracy NOT RUN; uncertainty HOLD; science HOLD. No target fit or adopted measurement. Parent checkpoint 9ec9a49ffb91e84b46289ad31150a654775b20af (science/kdg61; remote compare identical before branch creation). See [DB01 closeout](DB01_KDG61_FINAL_REPORT.md), [DB01 evidence](DB01_KDG61_EVIDENCE.csv), [programme](BENCHMARK_PROGRAM.md). Do not alter DB01 or main.

## Fixed sample identity and literature register

Original attached selection CSV verified SHA-256 5bc93a05ff59cf4483e7cb5a3f80c2e71fb41e010d95af3aa0438e7d8136d20a. DB02, BK5N, RA 151.167917 deg, Dec +68.255556 deg ICRS; development, M81, regular (selection labels). Identity/centroid cross-identification still to verify. Reference row: D=3.70 Mpc (TRGB compilation; individual provenance/error pending), Re=24.4 arcsec (Sersic radius convention/error pending), central i=24.3 +/- 0.1 mag/arcsec^2, g-i=0.52 +/- 0.10, Mi=-11.6 +/- 0.1, CFHT MegaCam. Selection planning width 300 arcsec. These are comparison references, not fit seeds or priors.

- Carlsten et al. 2019, https://arxiv.org/abs/1901.07575, preprint Table 1 per selection; HTML retrieval failed in this session; journal table and conventions pending.
- Kim & Lee, https://arxiv.org/abs/2110.02522; regional SBF colour is not global photometry. Primary table audit pending.
- Caldwell et al. 1998 and M81 dwarf WFPC2 work (2000) are literature leads, not verified quantitative references here.
- Legacy release documentation: https://www.legacysurvey.org/dr11/files/ and https://www.legacysurvey.org/dr11/description/. North BASS/MzLS grz is the initial candidate; native i unavailable. DR9/DR11 North are related, not independent. No CFHT/HSC FITS acquisition, no individual CCD reduction. Reconcile extinction, passband, aperture/model and radius/tracer conventions after freezing estimates.

## P0 — input discovery and coverage triage (NOT RUN)

Use existing generic scripts/benchmark_preflight.py (checkpoint blob 87975ec04b9cebb8a178b1fa17267c66fef2868a); actual CLI and coverage, manifest, transfer source inspected. No numerical changes. Proposed initial width 8 arcmin, circular target radius 100 arcsec, sky annulus 150–210 arcsec. These are provisional field-support diagnostics, not structural parameters or adopted masks; the wider footprint compared with 300 arcsec selection width permits initial sky triage. No presumed brick or band-level scientific acceptance. Native IMAGE/INVVAR/NEXP/MASKBITS and Tractor; coverage uses quartet WCS and mask semantics. P0 does not establish Tractor membership, local PSF, diffuse fidelity, or clean sky.

Run in PowerShell with the existing Python environment. Explicit download authorization is the local invocation with --download. Stop on dirty checkout, failed Git operation, branch mismatch or divergence. Keep originals and previous receipts. Snapshot mutable download-report.json before and after invocation; post-run snapshot alone is not proof of a new download. Candidate/preflight names already have unique timestamps. Send only new JSON/logs, no FITS.

```powershell
& {
    Set-Location "C:\Users\frigi\Documents\PhD\Desidera"
    $ErrorActionPreference = 'Stop'
    $dirty = git status --porcelain
    if ($LASTEXITCODE -ne 0 -or $dirty) { throw 'Checkout not clean' }
    git fetch origin
    if ($LASTEXITCODE -ne 0) { throw 'Fetch failed' }
    $base = '9ec9a49ffb91e84b46289ad31150a654775b20af'
    git merge-base --is-ancestor $base origin/science/bk5n
    if ($LASTEXITCODE -ne 0) { throw 'Unexpected remote ancestry' }
    git show-ref --verify --quiet refs/heads/science/bk5n
    if ($LASTEXITCODE -eq 0) { git switch science/bk5n }
    else { git switch --track origin/science/bk5n }
    if ($LASTEXITCODE -ne 0) { throw 'Switch failed' }
    git pull --ff-only origin science/bk5n
    if ($LASTEXITCODE -ne 0) { throw 'Pull failed' }
    if ((git rev-parse HEAD) -ne (git rev-parse origin/science/bk5n)) {
        throw 'Local and remote HEAD differ'
    }
    if (git status --porcelain) { throw 'Checkout not clean after switch' }
    $root = "C:\Users\frigi\DESIDERAProjects\BK5N"
    New-Item -ItemType Directory -Force -Path $root | Out-Null
    $stamp = [DateTime]::UtcNow.ToString('yyyyMMddTHHmmssfffffffZ')
    $receipt = Join-Path $root 'download-report.json'
    if (Test-Path -LiteralPath $receipt) {
        Copy-Item -LiteralPath $receipt -Destination (Join-Path $root "download-report-before-$stamp.json")
    }
    $log = Join-Path $root "benchmark-p0-$stamp.log"
    $p0 = @('scripts/benchmark_preflight.py','--ra','151.167917','--dec','68.255556','--width-arcmin','8','--release','dr11','--region','north','--bands','g','r','z','--target-radius','100','--sky-inner','150','--sky-outer','210','--directory',$root,'--download')
    try {
        python @p0 2>&1 | Tee-Object -FilePath $log
        $code = $LASTEXITCODE
        Write-Host "P0 exit code: $code"
    } finally {
        if (Test-Path -LiteralPath $receipt) {
            $snapshot = Join-Path $root "download-report-after-$stamp.json"
            Copy-Item -LiteralPath $receipt -Destination $snapshot
            Get-FileHash -LiteralPath $snapshot -Algorithm SHA256
        }
    }
    Get-ChildItem -LiteralPath $root -File -Filter 'benchmark-*.json' |
        Sort-Object LastWriteTimeUtc -Descending | Select-Object -First 4 Name,Length
}
```

Exit 2 = incomplete evaluation; exit 0 does not imply science acceptance. Review actual manifest, receipt and preflight for candidate count, file census/hashes, per-band support, units/WCS, and missing/blocked items. If sky support inadequate, justify widening rather than copying DB01 radii.

## Subsequent gates (NOT RUN)

1. P1 local PSF core and held-out stars; sky and scene QA, giant-mask environment stress, band-wise diffuse signal, and partition occupancy/multiplicity before fitting. No inherited z HOLD, DB01 Moffat parameters, sky mask, geometry or brick.
2. Independently determine center, q, PA, Re and n; robust fixed/free comparison; signed observed annuli and common gr support, no implicit flux filling. Distinguish observed aperture and conditional total; report extrapolation.
3. Compare P5.2 and P5.3 using the frozen algorithm from baa05c39c8816fc5fc8a52760ab8814415339482, blob 47ea0675aa2533349d66456f1205f369bab2a88f. The frozen source was checked: 64 native pixels per block, normalized positive finite PSF adjoint response, joint gr soft-L1 c=2, partition count/flux/variance closure. Its optimizer seeds/bounds, truth magnitudes/radii, brick list, parent hashes and local geometry contain DB01 assumptions. Do not execute it unchanged for BK5N. Adapt only object-specific configuration with documented tests; separate from algorithm changes. Prespecify local injection controls before reference residuals; report occupancy domain, failure and coverage denominators. Same M81 group is not an independent environment.
4. Literature comparison on frozen results. Uncertainty calibration and covariance validation remain separate from numerical fits. Do not turn sensitivity extrema into final uncertainties or subtract an uncalibrated injection bias.
5. Closeout with exact commit, original hashes, immutable receipts, evidence ledger, observed tests and explicit development/accuracy/uncertainty/science statuses.

DB01 remains COMPLETE_WITH_LIMITATIONS / accuracy NOT PASSED / uncertainty HOLD / science HOLD. No new local scientific computation or regression suite run during DB02 initialization. No numerical code changed; no new observation has been retrieved. Holdout and NGC2146sat regression remain outstanding before method promotion.

## 2026-11-30 — P0 execution checkpoint (COMPLETE, INPUT TRIAGE ONLY)

User supplied five receipts; bytes of all five hashed. See [DB02 evidence ledger](DB02_BK5N_EVIDENCE.csv). Manifest and download census match exactly: 22 distinct native paths, 22 DOWNLOADED, total 162953280 bytes. Both standalone download receipts byte-identical; parsed contents equal preflight embedded download. All six brick/band coverage rows present. Python 3.10.11, execution commit 110ac29ef2de95b5fcccd96a82ed1f72c037d04f, git_dirty=false. P0 log reaches report output; exit code itself not in supplied log. Remote checksums not supplied and local FITS bytes not independently rehashed in chat. No accepted science product.

Primary candidate 1508p682, adjacent 1515p682; both DR11 North grz. For 100 arcsec target and 150–210 arcsec sky circle, native geometry fractions 0.999989599/0.696362244 and 0.178607242/0.404631940 respectively; cannot sum overlaps. All six rows 3600x3600, HDU1 quartet, BUNIT nanomaggy and 1/nanomaggy^2 for IMAGE/INVVAR. Main target: 457662 sampled and usable each band, finite IMAGE, positive NEXP/IVAR all 100%, no SATUR or ALLMASK; mean NEXP g/r/z 3.219208/3.248111/3.238499. Main target NPRIMARY 26512 (5.7929%), GALAXY 28903 (6.3154%), MEDIUM 637; semantic flags not blanket masks. Sky main usable counts g/r/z 687714/687707/688080 out of 688396; neighbor 400005/400005/399812 out of 400005. Both partial sky footprints: use unique native primary ownership for joint sky, no overlap averaging or false independence; assess hull/support and catalogue/environment veto separately. Main target native full-footprint can be used as single-brick diagnostic with explicit ownership sensitivity. No wider download yet. All bands remain candidates; diffuse fidelity and clean sky not assessed. P0 does not select adopted brick (selected_brick=null).

## P1.0 — empirical PSF baseline (prepared, NOT RUN)

New driver scripts/benchmark_bk5n_psf0.py at 9cc511b55cd62fe6bf585199f9f97ff15dfd16d0 is a minimal object-specific adaptation of DB01 PSF0 blob d3779f5b5dfea3a4a60200fd8c39562b9fda8416, not a new core method. Native target/brick changed, guard 120 arcsec = P0 diagnostic target radius + 20 arcsec buffer, not fitted geometry; local seeing comes from current frame/Tractor metadata, no KDG61 kernel/FWHM/beta. Retain baseline Gaia-strict screening and disjoint train/holdout; record positions, approximate separation from BK5N and center NEXP. No local transfer or wings certified by this baseline. Do not select alternative recipes to force pass; use only for diagnosed failure. Verify frozen P0 and download SHA-256, main brick 11 FITS before/after, local quartet hashes and Tractor hash. Adjacent brick original verification deferred to sky-stage; no network or new download. Code inspection/adaptation only; syntax and execution tests pending local run. Output ZIP with JSON plus successful kernel arrays, failed bands preserved, exit 2 if not all kernels produced. Science HOLD.

Run from clean science/bk5n checkout after fast-forward pull:
```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_psf0.py --directory "$root" --preflight "$root\benchmark-preflight-20261130T162209744976Z.json" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --recipe baseline
```
Return one benchmark-bk5n-psf0-baseline-*.zip (or error output if no receipt). Next gate depends on band outcomes, including whether core-only finite alternative or wider/local stellar assessment needed; sky/occupancy follow on both existing bricks where appropriate.

## 2026-11-30 — P1.0 execution (COMPLETE WITH BAND BLOCK; SCIENCE HOLD)

Receipt benchmark-bk5n-psf0-baseline-20261130T162733474926Z.zip, SHA-256 a1f9acaa8698587dd53778b06e651edafc8c63d5f4724120d4904371166f6c80. CRC all members passed; both saved NPY hashes equal outer report, arrays 31x31, finite nonnegative, unit sums. Execution e188cd053196e382bccda96080cc4792ba4bd389, clean checkout, Python 3.10.11. Report echoes frozen P0 and download SHA-256; 11 original main-brick hashes verified before/after by local driver. No direct FITS access here, adjacent brick not yet reverified. Actual shell exit not supplied (driver returns 2 for incomplete bands). Train/holdout Gaia IDs disjoint within each band. No adopted PSF.

| Band | Tractor PSFSIZE arcsec (heuristic) | Detected | Train/holdout | Signed negative absolute mass fraction | Finite core axial geometric mean FWHM arcsec | Outcome |
|---|---:|---:|---:|---:|---:|---|
| g | 2.155057 | 1900 | 75/20 | 0.03047446 | — | QUALITY_BLOCKED: STRONG_NEGATIVE_EPSF_RINGING |
| r | 1.446826 | 1587 | 75/22 | 0.01769641 | 1.241097 | EXPERIMENTAL_CORE_ONLY |
| z | 1.280321 | 885 | 75/21 | 0.01506928 | 0.994870 | EXPERIMENTAL_CORE_ONLY |

Threshold 0.025 unchanged. Signed g remains QA only, not clipped/adopted. Detection FWHM 8.2254/5.5222/4.8867 px; fixed stellar sky annulus 10–15 px = 1.216–1.824 / 1.811–2.716 / 2.046–3.070 guessed FWHM. Sky-wing degeneracy plausible, not causal proof. Finite core width r/z measured on clipped, normalized finite array, not true physical PSF FWHM. Signed holdout median stellar absolute residual over peak in core <=1 guessed FWHM: g/r/z 0.010231/0.014005/0.013493 (same statistic; distinct from legacy holdout_median_abs_core_residual_over_peak). Full holdout apertures at 2 guessed FWHM: 0/22/21; at 3: 0/0/8; at 4: 0/0/0. No validated wings, spatial representativity, coadd covariance or contamination model. At <=300 arcsec approximate target separation, train/holdout counts g 22/6, r 22/4, z 23/3. Median holdout separation 354.45/468.13/382.75 arcsec; no local transfer certified. These are diagnostic counts, no new acceptance cut. No exclusion of z based on DB01.

## P1.1 — two prespecified PSF sensitivity recipes (READY, NOT RUN)

Reuse unchanged DB02 driver blob 9fddd850ae71e8e340ba337bb83fd63156824843. Run seeing-scaled (cutout half=ceil(5*guessed FWHM), sky 4–5 guessed FWHM, isolation max(32,cutout width)) in all bands to test sky-window/selection sensitivity, and moffat-baseline (finite positive Moffat M1, same baseline screening) in all bands to compare an explicit conditional core hypothesis. Retain all outcomes, no automatic selection or threshold relaxation. Seeing-scaled changes several factors/cohorts; not a controlled single-factor test. Compare by Gaia ID and retain both counts; reused holdouts are not independent validation across recipes. Moffat positivity by construction is not an accuracy pass. Do not infer physical wings or choose based on lowest residual alone. Both runs offline, no downloads; original hashes checked. Return two ZIPs; if one exits 2, continue the other. Next stage will assess scene and unique-ownership sky support irrespective of whether science PSF is adopted; no forced completion of all bands.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
foreach ($recipe in @('seeing-scaled','moffat-baseline')) {
    python scripts/benchmark_bk5n_psf0.py --directory "$root" --preflight "$root\benchmark-preflight-20261130T162209744976Z.json" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --recipe $recipe
    Write-Host "$recipe exit code: $LASTEXITCODE"
}
```

## 2026-11-30 — P1.1 execution (COMPLETE WITH EMPIRICAL g BLOCK; SCIENCE HOLD)

Both receipts CRC-clean, all five new NPY arrays finite, nonnegative, unit sums and matching outer report hashes. All three PSF receipts have identical original hashes and frozen P0 lineage; P1.1 execution 2555faf06a515be9ad45456a019ff4ca57bb93c1, clean; local 11 originals unchanged, adjacent not yet checked. No measured shell exit code. See evidence ledger.

| Recipe/band | Train/holdout | Negative mass fraction | Core FWHM arcsec | Median holdout absolute core residual / peak (core <= 1 guessed FWHM) |
|---|---:|---:|---:|---:|
| seeing-scaled g | not split; 6 eligible vs min 13 | — | — | — |
| seeing-scaled r | 31/8 | .00905155 | 1.257246 | .01297414 |
| seeing-scaled z | 52/13 | .01456047 | 1.003791 | .00759467 |
| Moffat g | 75/20 | 0 by construction | 1.561950 | .01295819 |
| Moffat r | 75/22 | 0 by construction | 1.193133 | .01571199 |
| Moffat z | 75/21 | 0 by construction | 1.017735 | .01433522 |

Moffat beta g/r/z 3.679644/3.763232/3.249866; 31x31 finite kernels, not validated infinite wings. Gaia ID sets exactly same per role in baseline and Moffat all bands; within each run no train/holdout overlap. Baseline g signed QA core median .01023095 versus Moffat .01295819; baseline r/z final .01400450/.01349314. Moffat not selected for lower residual; common positive conditional finite-kernel hypothesis available in all bands. Seeing-scaled r/z train/train intersections with baseline 24/40, holdout/holdout 2/4, new train/old holdout 5/11, new holdout/old train 6/9. Across recipes holdouts therefore not a common independent test; no ranked accuracy inference. g underflow before reconstruction (1900 screened, 6 accepted, min 10 train + 3 holdout); hypothesis of sky-induced ringing remains unresolved. No threshold lowered, no automatic PSF adoption. Seeing-scaled r/z retained for sensitivity. Core FWHM measures finite native kernel peak-axis intercept, not Tractor PSFSIZE equivalence.

## P2.0 — native scene and residual sky, PREPARED NOT RUN

Driver scripts/benchmark_bk5n_scene_sky.py introduced at a1b18fb0cbcb01524bc2f56aff1464b0fc97d7b5. All 22 inputs rehash before/after; exact P0 and Moffat receipt hashes. Use Moffat finite core widths for diagnostic catalogue disks only, including heuristic width transfer to adjacent brick. Native sky tiles pooled in a shared approximate east/north tangent coordinate system using original WCS pixel centres; no resampling, no averaging overlap. Native NPRIMARY=0 intersected with disjoint P0 primary RA/Dec bounds, report ownership discrepancies; no claim of pixel-level mosaic closure. Approximate common coordinates use delta RA cos(target Dec), delta Dec, no flux transformation; compare native tile means in nMgy/pixel. Exclude native BRIGHT/MEDIUM/GALAXY/CLUSTER for sky only, all inclusive catalogue rows from both bricks for uncapped max(k FWHM,3 SHAPE_R) sky veto. No environmental mask relaxation. Guards 120/150 arcsec, outer 210 arcsec; 64px tiles with >=50% support and no safe-pixel quadrant crossing, robust equal tile weight constant and plane using existing candidate/hull and quadrant holdouts; required hull 100 arcsec. Empty aperture calibration deliberately deferred, not passed. No source subtraction/photometry. Main brick occupancy in 0–25–50–75–100 arcsec rings and total 0–100: primary rows from both bricks; capped 30 arcsec disks max(3 FWHM,3 SHAPE_R); compare all and excluding L* references as sensitivity, neither is adopted ordinary-source mask; identify explicit object/environment exclusions after reviewing inventory. Counts/multiplicity diagnostic only, duplicate primary physical identities not resolved. Missing sizes use floor; count recorded. Outputs report and native previews. No regression or execution tested in chat; local compile/run pending. If support blocked retain the result, do not relax masks automatically. No final PSF or sky adoption.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_scene_sky.py --directory "$root" --preflight "$root\benchmark-preflight-20261130T162209744976Z.json" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --moffat-report "$root\benchmark-bk5n-psf0-moffat-baseline-20261130T164436154996Z.zip"
```
Return benchmark-bk5n-scene-sky-*.zip, or traceback if no receipt.

P2.0 pre-run code inspection correction: commit 91373fadf1346c40b5c061e259c3393cf63f570c (driver blob 630848079afb694f834e47ba7bf36266b0ed804f) uses existing survey.named_bit directly for the four sky-only vetoes. CLUSTER is a defined semantic bit but is not exposed by legacy_validity in frame.mask_reasons. No change to science policy or core library. Use latest branch HEAD, not initial driver commit. Syntax/runtime and numerical regression still not executed.

## 2026-11-30 — P2.0 execution (COMPLETE, CONDITIONAL SKY ONLY)

Receipt benchmark-bk5n-scene-sky-20261130T165502369012Z.zip, SHA-256 425c258cb6ffb25b4260d56678d3e65260f274269bb36acf91b09a4bf6df5396, 2339467 bytes, CRC clean (one JSON, six native PNGs). Clean execution 715fa9a05501ff8eb55ad21059b75a63417fcd84; frozen input receipt hashes match, local all 22 originals unchanged as reported (not direct FITS rehash in chat). All grz SCREENING_COMPLETE_NOT_ADOPTED. Main g and z previews inspected; g extended diffuse object visible, z much less apparent on independently scaled displays; no quantitative cross-band inference from previews.

Both-brick census 7752 rows, 7608 primary, missing shape_r 0. 131 primary centres within 100 arcsec, 5 G3, type counts REX 62 PSF 52 EXP 9 DEV 5 SER 3. Main valid target pixels 457660 all bands (P2 WCS offset geometry differs slightly from P0 circular screening). L4/5053914, main OBJID 3540, SER, RA 151.17236485997395 Dec 68.25715454427122, offset 8.2647609 arcsec, SHAPE_R 27.4796448 arcsec, n .7324286, e1 .0026751 e2 -.2179476; only L* in reported near/large inventory, plausible BK5N candidate, not independently identified or adopted geometry. Tractor model flux g/r/z 139.049255/258.064636/27.350100 nMgy; weak z warrants direct signed diffuse diagnostic, not exclusion based on Tractor. Do not mask L4 as ordinary source in next conditional partition; all other source memberships unresolved.

| Band | All-primary coverage R<100 | Excluding L* | Excluding L* mean multiplicity | Excluding L* ring occupancy 0-25,25-50,50-75,75-100 |
|---|---:|---:|---:|---|
| g | .35403793 | .30691124 | .35353975 | .42278384,.37133630,.26478873,.29285311 |
| r | .27906306 | .22160119 | .24384915 | .29610598,.28327932,.17281655,.21939135 |
| z | .24981646 | .18827514 | .20402701 | .24353328,.25206939,.13464509,.19137119 |

DB01 actual target occupancy .977637 is very different; DB02 coverage closer to prior injection domain, but different aperture geometry, FWHM and exclusions. Not a transfer-domain pass. Common maximum-width mask and explicit target exclusion required for matched gr partition; no claim that catalogue disk flux is contamination.

Ownership disagreement pixels zero across all six brick/band rows within R<=210. Owned hard-valid counts main/neighbor g 1477264/540378, r 1476658/540226, z 1477302/539985. Unique nominal rectangle/native NPRIMARY intersection, no resampling; not exact cross-grid area closure. 24/24 candidates have hull radius support and all four quadrant fits. Pooled block counts g/r/z by (k,guard): (3,120) 226/266/274, (3,150) 162/191/197, (6,120) 46/100/147, (6,150) 31/68/104. No empty-aperture validation.

Reference (3,120) equal-quadrant CV MAE (zero, constant, plane) nMgy/pix: g (1.1549087e-4,1.1315564e-4,1.1364451e-4), r (2.3741900e-4,2.4403191e-4,2.4681634e-4), z (3.7505969e-4,3.7012929e-4,3.7315545e-4). No systematic plane advantage; r reference zero better. Pooled fitted intercept ranges all candidates: g [-4.1232041e-5,+9.1771337e-6], r [-7.5648524e-5,-2.6061184e-5], z [+4.7676039e-5,+7.8625500e-5]. Reference tile medians main/neighbor g -5.2208233e-5/-2.5640098e-5, r -1.3344814e-4/+2.9491082e-5, z +1.0530891e-4/+6.9845279e-5. Different spatial support; not a measured seam offset. Use main-only constant as extra sensitivity, not validated alternative. No sky selected, no covariance calibrated. Retain all bands.

## P2.1 — signed common-support circular flux and partition closure (READY, NOT RUN)

Driver scripts/benchmark_bk5n_aperture.py commit 15d93d56f02853143526aad42bdcb976c4eb752e. Verify all 22 originals before/after, exact frozen scene+download receipt hashes, main grid identity across grz and P2. No new data. Two centres (original anchor and L4 candidate), common hard-valid grz support, radii 0–90 arcsec in 5 arcsec steps, full circles required for both, no ownership truncation of main native diagnostic. 90 arcsec chosen to remain inside both native apertures and P2 hull; not a measured truncation. Three shared masks: native only, significant Gaia PSF astrometry (existing DB01 rule), all G3 PSF, disks radius 3*max finite core FWHM. Use P2 g inventory because its largest FWHM provides largest near-source window. Ordinary partition: primary rows except exact target candidate ID, disk radius min(30 arcsec,max(3*max core FWHM,3*positive SHAPE_R)), union/complement of remaining support. No automatic masking or physical membership for these disks; signed flux/sky/count/formal diagonal variance exact closure checks per ring. 10 sky scenarios: zero, 8 pooled P2 candidates, main-only constant fitted to reference main-brick blocks (stress only; no separate hull/holdout). 60 centre/mask/sky trials. Signed negative bins retained; magnitudes only positive cumulative flux, no fill, extinction, extrapolation or PSF correction. Output JSON and PNG signed profiles. No calibrated errors, diffuse fidelity, final colour or sky adopted. Independent geometry fitting and local injection controls follow after reviewing actual profiles and z response. Code not executed/compiled in chat; regression pending.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_aperture.py --directory "$root" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --scene-report "$root\benchmark-bk5n-scene-sky-20261130T165502369012Z.zip"
```
Return benchmark-bk5n-aperture-*.zip or traceback if no receipt.

## 2026-11-30 — P2.1 execution (COMPLETE; gr CONDITIONAL SIGNAL; z HOLD)

Receipt benchmark-bk5n-aperture-20261130T170535712128Z.zip, SHA-256 0419ec784f524573e2715f7406c27ea8b6b32333ce6fc3bddb0332191a970679, 927826 bytes, CRC clean (JSON and PNG). Execution 5bcdcdc44729a9df327878945720eb0459f91942, clean. P2 and download parent hashes match; all 22 originals unchanged as reported by local driver, no direct FITS access here. Six centre/mask combinations x 10 skies x 18 rings x 3 bands = 3240 band-ring cases. Independently recomputed closure from JSON: max absolute count error 0, raw flux 0, sky sum 8.88e-16 nMgy, signed flux 2.5313e-14 nMgy, formal diagonal variance 8.88e-16 nMgy^2. Numerical identity only, not estimator recovery. Native crop [0,1472,803,2286], scale .262 arcsec/pix, common width 1.56195007 arcsec. Inventory 35 significant Gaia PSF, 47 all G3 PSF and 756 ordinary primary rows (counts over near/large inventory, not inside aperture).

Reference diagnostic = anchor, gaia_significant, constant_3fwhm_120 (not adopted):

| Radius arcsec | Observed g/r/z flux nMgy | Outside disks g/r/z flux nMgy | Observed g-r |
|---|---|---|---|
| 25 | 84.796/156.132/21.653 | 40.477/75.404/2.699 | .662789 |
| 40 | 138.782/249.310/38.993 | 63.577/116.923/-.838 | .636016 |
| 60 | 169.020/302.716/91.013 | 78.886/138.886/9.157 | .632741 |
| 90 | 198.715/359.842/203.843 | 82.390/136.400/9.630 | .644703 |

At 90 arcsec reference common support 99.3081% of geometric pixel centers, partition occupancy 29.9317%; inside disks signed flux 116.325/223.442/194.213 nMgy (~58.54/62.09/95.28% of observed signed flux). No physical membership or contaminating-flux classification. Native-only flux at 90 arcsec 289.83/546.57/443.81; astrometric mask materially changes outer growth despite small area fraction. Complement gr growth begins flattening after 60 arcsec in reference, not demonstrated whole-galaxy asymptote. Across all 60 scenarios complement signed flux at 40 arcsec g 61.5595–65.1216 (60/60 positive), r 114.6856–119.6895 (60/60), z -1.9642–2.0483 (12/60); at 60 arcsec g 73.3278–79.8541, r 132.5953–144.2885, z 6.3341–19.4755; at 90 arcsec g 67.9054–84.6555, r 116.8761–149.0374, z 3.0414–29.0861. Scenarios not independent; extrema are sensitivities, not uncertainties. For 40 Gaia-masked centre/mask/sky trials g-r at 40 arcsec .63033–.67323, 60 arcsec .61174–.68722, 90 arcsec .61299–.73883. Reference 90 arcsec observed AB g/r/z 16.754424/16.109721/16.726760. No extinction correction, masked light reconstruction, PSF correction or adopted flux.

Set z_status=HOLD_NATIVE_DIFFUSE_PROFILE_ANOMALY from DB02 direct signed profile and concentration diagnostics, not from DB01 precedent. z retains positive complement flux at other radii; no claim of zero physical z light or proven upstream defect. Both objects in M81 environment, not independent survey-wide verification. Retain all original z files and diagnostic results; no z model totals. Cause audit deferred, no new DR9 downloads now. gr signal suitable for conditional geometry fitting, not final photometry.

## P3.0 — conditional shared gr geometry (READY, NOT RUN)

New driver scripts/benchmark_bk5n_geometry.py at 3aace9e0b34a030d5bcab8b42fdf9e177c8ddd3d. Reuses DB01 fixed/constant linear and soft-L1 geometry function unchanged (script blob a8750a95ceb6a65e8af479700c723499bc6e9eb2, f_scale=3). Exact four parent hashes, all 22 originals rehash before/after, exact P2.1 native common grz validity and significant Gaia mask/partition hashes, reference zero-sky gr signed ring sums and counts replay before crop. Retain z hard validity solely for matched prior support; only gr intensities fitted. No new downloads. Approximate tangent offsets identical to P2.1, no reprojection. Fit circle R<=60 arcsec (reference complement growth near plateau); crop 70 arcsec with finite PSF footprint check. 32px blocks, >=65% eligible support, deterministic holdout every fourth tile in both directions and one-tile buffer. Median of P2 reference constant heldout-quadrant RMS per band (64px blocks) as descriptive 32px scales, not calibrated weights. L4 candidate centre and reduced ellipticity magnitude seed q, PA 45 deg provisional, free centre +/-18 arcsec, q .35–.96, PA -45–135 deg. Independent per-band profile seeds I0 .006/.010 nMgy/pix, Re 25 arcsec, n=1, bounds I0 1e-5–1, Re 5–100, n .35–4; no literature target imposed. Compare fixed seed and free constant ellipse, linear vs soft-L1 on same support, three sky cases (zero, pooled reference constant, main-only stress). Extra soft-L1 complement-only support stress at pooled reference constant: scores on changed support not comparable. 7 scenarios x 2 modes = 14 candidate fits, no variable radial geometry yet. Retain failure/boundary/rank and holdout diagnostics, do not auto-select. No science adoption or model total. New driver static source review only, no local syntax/runtime/regression tests in chat. Output geometry ZIP.

## 2026-11-30 — P3.0 execution (COMPLETE, CONDITIONAL GEOMETRY)

Receipt benchmark-bk5n-geometry-20261130T171307587154Z.zip, SHA-256 abdfa73d6a968773bef69faf61e9f4d0465dc3962f13e984051ba7061518be22, 34193 bytes, CRC clean (one JSON). Clean execution 931b3b92ceb1d8f35b3386bd0a02a67fff05b27a, exact four parent hashes, P2.1 replay true, originals unchanged reported by local driver; no direct FITS rehash in chat. 7/7 scenarios evaluated, 14/14 optimizer success, 13/14 interior, ranks 6/10 for fixed/free. Complement fixed hits profile bounds (g Re=100, r n=4); not acceptable interior model. All six full-support scenarios 65 training and 8 holdout blocks, complement 32/7. Same block IDs/counts and train/holdout/observed data independently checked for reference linear vs soft-L1. No calibrated covariance.

Full-support free soft-L1:
| Sky | E arcsec | N arcsec | q | PA mod 180 deg | Re_g/r arcsec | n_g/r | holdout weighted square score |
|---|---:|---:|---:|---:|---|---|---:|
| zero | 6.692763 | 5.302229 | .666047 | 136.865661 | 26.605747/25.668174 | .696939/.697810 | 22.473139 |
| pooled 3/120 constant | 6.704336 | 5.230640 | .667733 | 137.354787 | 27.466292/26.265856 | .729244/.723218 | 22.731578 |
| main-only stress | 6.711101 | 5.194277 | .668669 | 137.574243 | 27.678025/26.833848 | .737800/.745252 | 23.053012 |

Reference pooled constant same-support fixed linear/soft-L1 scores 289.863070/273.933443; free linear/soft-L1 91.579494/22.731578 (75.1783% reduction); robust fixed-to-free reduction 91.7018%. Free robust holdout soft-L1 score 20.764667 vs linear 73.402448 (71.7112% reduction); descriptive only, 8 reused test blocks, not independent validation across sky scenarios. Free linear q .643–.647 and PA modulo 180 ~151.62–151.67; loss choice matters. Robust PA near lower edge of unwrapped search range (-45 to 135), not active but local optimum/global/periodic sensitivity unvalidated. Fixed seed PA=45 was provisional, not catalogued PA; comparison does not imply Tractor geometry itself failed.

Freeze P3 reference pooled constant full-support free soft-L1 as conditional node (6.7043359322354465,5.2306401809222045,.6677327799318583,-42.64521272609347), approximate RA 151.1729439354 Dec 68.2570089556 by same tangent mapping, shift 8.503394 arcsec. Profile I0 g/r .006755999945/.012622368716 nMgy/pix. No choice by lowest score; same reference sky as P2.1. Complement free stress node (7.359727019210111,5.732643843158342,.6963678029187026,132.4979049083768), Re 20.481350/22.855977, n 1.199960/.677946; g profile sensitive to support, not member classification; scores not comparable on changed blocks. Literature Re=24.4 arcsec contextual only, passband and radius definition unresolved. z HOLD unchanged.

## P4 — frozen P5.2/P5.3 paired target diagnostic (READY, NOT RUN)

New driver scripts/benchmark_bk5n_spatial_target.py commit 080ce920d36b26003ccdd79d5d4a367519304fb0; imports exact frozen DB01 spatial estimator blob 47ea0675aa2533349d66456f1205f369bab2a88f, checks blob and runs frozen synthetic self_test (not yet executed locally). Keep original fit_blocks numerical starts (.015,45,1)/(.028,45,1) and bounds for direct transfer comparator; these are numerical initializations, not physical priors; if failure, retain outcome and separately prespecify object-specific start sensitivity. No estimator edits. Exact five receipt hashes, rehash 22 originals before/after, native grid/ownership and P2.1 support/partition/ring replay. P2 approximate tangent coordinates; frozen two geometry nodes (reference and complement stress), no refit during paired photometry. Semi-major limits 60 and 75 arcsec; 5 arcsec rings, 8 sectors; geometric finite footprint check before fit; native full-support vs explicit primary-only sensitivity (no double count because target fits one brick). Gate ring .8, cumulative .9, sector .5 as DB01; blocked coverage retained. 2 geometries x 2 apertures x 2 ownership supports x 3 constant sky scenarios x 2 estimators = up to 48 fits. Joint gr soft-L1 c=2, exact finite PSF radial interpolation/adjoint closure; 64px native tiles, partition recombination count/raw flux/formal variance; same observed support and area-scaled diagonal scale hypothesis using P3 inherited 64px quadrant RMS, not calibrated cross-stratum/coadd covariance. Record signed aperture flux and ring data separately from conditional model totals, tail fractions, predicted observed support, fit ranks/boundaries and blocked fits; no extinction or reconstruction. P4 tests sensitivity on target, not truth recovery. P5 local injection/recovery and uncertainty calibration remain outstanding. New driver static source inspection only, no execution/compile/regression in chat.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_spatial_target.py --directory "$root" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --scene-report "$root\benchmark-bk5n-scene-sky-20261130T165502369012Z.zip" --aperture-report "$root\benchmark-bk5n-aperture-20261130T170535712128Z.zip" --moffat-report "$root\benchmark-bk5n-psf0-moffat-baseline-20261130T164436154996Z.zip" --geometry-report "$root\benchmark-bk5n-geometry-20261130T171307587154Z.zip"
```
Return benchmark-bk5n-spatial-target-*.zip or traceback if no receipt.

## 2026-11-30 — P4 execution (COMPLETE, CONDITIONAL TARGET FITS)

Receipt benchmark-bk5n-spatial-target-20261130T171759812344Z.zip, SHA-256 9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479, 242338 bytes, CRC clean. Clean execution f64880cf95a5d8f64ddbc51b43e76481d708e490, all five parent hashes match, frozen estimator blob 47ea0675aa2533349d66456f1205f369bab2a88f, synthetic self-test and P2.1 replay true. All 22 originals unchanged as reported by local driver, no direct FITS access here. Eight domains, all ring/cumulative/sector coverage exactly 1; 48/48 INTERIOR_FULL_RANK. For each of four geometry/aperture pairs, entire native and primary domain records identical, hence 24 distinct fits / 12 distinct paired contrasts, not 48 independent fits. Independently recomputed partition per tile: counts exact, max blank mean residual 8.674e-19 nMgy/pix, synthetic mean 1.735e-18 nMgy/pix, formal mean variance 5.294e-23. Numerical closure not recovery accuracy.

Reference node, a=75 arcsec, pooled constant 3/120: 171884 observed pixels, partition fraction .3285878849, 57 P5.2 blocks / 107 P5.3 strata. At a=60: 110021 pixels, occupancy .3601857827, 41/75 blocks/strata.

| Quantity | P5.2 | P5.3 |
|---|---:|---:|
| g total AB | 16.970869 | 16.976870 |
| r total AB | 16.335750 | 16.344276 |
| g-r | .635119 | .632594 |
| Re g/r arcsec | 27.054986/26.591832 | 26.597159/26.151150 |
| n g/r | .679047/.680622 | .706108/.696877 |
| tail g/r beyond a=75 | .01931294/.01739581 | .01982206/.01698230 |

Reference P5.3 model totals 161.901879/289.927541 nMgy; observed signed aperture 165.425634/294.219419; predicted on observed support 158.669668/284.975712; residual 6.755966/9.243707 nMgy, not isolated contaminant flux. At a=60 P5.3 tail .05522603/.05080918. Model-based extrapolation, no demonstrated observed asymptote. Max pairwise abs magnitude differences g/r .00600125/.00884980 mag; max abs color difference .00385862. P5.3 across 12 distinct configurations ranges g 16.959377–17.044788, r 16.307289–16.397549, color .629143–.655447, Re g 24.851344–26.790490, r 24.667144–26.719951, n g .631574–.716798, r .633581–.719426. Sensitivity extrema not confidence intervals. Fixed geometry, sky/PSF hypotheses and source memberships unresolved, no extinction or error calibration. Both estimators agree on target; not evidence of absolute accuracy or superiority. Retain z HOLD.

## P5 — prespecified paired real-background recovery (READY, NOT RUN)

Driver scripts/benchmark_bk5n_spatial_injection.py at 8d950da1971bc6a40da1dd639279b941dff21281. Exact six parent hashes including P4, 22 originals before/after, frozen DB01 estimator blob and self-test. No additional downloads. Native positions (600,1800,3000) x (600,1800,3000) in each of two existing bricks, 18 planned; no replacement, selection independent of recovery and residuals. Crop half-width 125 arcsec, require whole crop outside 120 arcsec target protection (approx native pixel distance), retain blocked positions. Within-brick crops nonoverlap; between bricks and exposure lineage not independent. P4 reference q/PA with known injection center; common grz hard validity, native primary and significant Gaia PSF masks; two full native catalogues, primary ordinary disks excluding exact target ID; same P4 cap and width. Local sky 95–120 arcsec on injected images, all inclusive catalogue disks uncapped and native semantic sky veto, four quadrants with frozen tile_sky gate. No guarantee of complete catalogue beyond downloaded field. Preserve zero and local-constant branches, signal-only numerical control; sky failure separately counted. Aperture a=75, 5arcsec rings, eight sectors, frozen coverage gates .8/.9/.5. Four truths (Re arcsec,n,g AB): compact (20,.7,17), reference (26,.7,17), extended (35,1,17), faint (26,.7,18); fixed g-r=.65 and common known geometry, selected to bracket conditional P4, not independent population. Up to 72 position/truth cases, 144 real-background paired trials (zero/local) and 72 signal-only paired controls, up to 432 individual fits. Same finite main Moffat PSF for generating and fitting, exact sampled radial interpolation and adjoint closure, frozen 64px blocks/joint soft-L1 c=2, original starts and bounds, same P4 area-scaled diagonal hypothesis. Identical pixels for paired fits; independently check counts/flux and verify_partition. No calibrated covariance, source photon noise, source re-detection, deblending, upstream CCD processing, geometry or PSF recovery. Neighbor core transfer heuristic. Prespecified engineering thresholds |dm_g/r|<=.10 mag, |dcolor|<=.05, |dRe/Re|<=.10 both, |dn|<=.15 both; blocked fits retained in eligible denominators, coverage and local-sky blocks tracked separately; no formal scientific accuracy claim. Compare paired error and occupancy to actual .3286, not tune to target. Source reviewed only; no compile/run/regression here.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_spatial_injection.py --directory "$root" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --scene-report "$root\benchmark-bk5n-scene-sky-20261130T165502369012Z.zip" --aperture-report "$root\benchmark-bk5n-aperture-20261130T170535712128Z.zip" --moffat-report "$root\benchmark-bk5n-psf0-moffat-baseline-20261130T164436154996Z.zip" --geometry-report "$root\benchmark-bk5n-geometry-20261130T171307587154Z.zip" --target-report "$root\benchmark-bk5n-spatial-target-20261130T171759812344Z.zip"
```
Return benchmark-bk5n-spatial-injection-*.zip or traceback if no receipt.

## 2026-11-30 — P5 execution (COMPLETE; RELATIVE IMPROVEMENT; INJECTION ACCURACY NOT PASSED)

Receipt benchmark-bk5n-spatial-injection-20261130T172516745034Z.zip, SHA-256 f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75, 1122418 bytes, CRC clean. Execution 1242dd506fad4d2ecd1add458b997aefbc9944d0, clean; six frozen parent hashes and estimator blob match. Local report confirms originals unchanged and synthetic self-test; FITS not directly rehashed in chat. Census 18 planned, 2 blocked target proximity, 7 blocked coverage, 9 evaluated (6 main / 3 adjacent), no replacements. All 36 position/truth cases have local sky; 216/216 fits interior full rank, 72 signal-only fits and 144 real-background fits. Planned real-background pairs 144, evaluated 72; 72 blocked at position level, not numerical fit failures. Independently recomputed all joint engineering flags and per-tile partition closures: max count error 0, blank mean 4.337e-19 nMgy/pix, signal mean 1.735e-18 nMgy/pix, formal mean variance 5.294e-23; max reported forward discrepancy 5.204e-18. All signal-only controls pass, max |dm| 6.753e-13 mag. This is same-model numerical closure, not astrophysical recovery.

| Real-background cohort | pairs | P5.2 joint pass | P5.3 joint pass | Median mean absolute gr magnitude error P5.2 / P5.3 |
|---|---:|---:|---:|---|
| All | 72 | 6 | 12 | .22489748 / .16183676 |
| Zero | 36 | 3 | 7 | .22746359 / .16561200 |
| Local constant | 36 | 3 | 5 | .22284736 / .15372492 |
| Compact | 18 | 4 | 6 | .090098 / .065113 |
| Reference | 18 | 2 | 4 | .143685 / .115439 |
| Extended | 18 | 0 | 1 | .296525 / .239846 |
| Faint | 18 | 0 | 1 | .468988 / .306890 |
| Main | 48 | 4 | 5 | .221426 / .170751 |
| Adjacent | 24 | 2 | 7 | .226575 / .140706 |

P5.3 improves mean absolute gr magnitude error in 62/72 pairs, median reduction 28.04%; transitions both pass 5, P5.2 only 1, P5.3 only 7, neither 59. Relative improvement consistent with DB01; absolute engineering accuracy not passed. The nine positions, four truths, two background modes and related bricks are not independent replicates. Eligible occupancy .222516–.384492, BK5N .328588 inside this marginal range. Occupancy alone does not establish transfer; brightness/distribution/source identity and same-model fixed-catalogue coadd scope remain limitations.

Uncertainty diagnostic (not a calibrated interval): real-background P5.3 median signed dm_g/r -.132903/-.169865, empirical 16th/84th percentiles g [-.444698,-.033861], r [-.475866,-.032456]; median dc=.034107, percentiles [-.040266,.083684]. Reference P5.3 median signed dm_g/r -.092995/-.137884 over 18 repeated trials; zero/local constant kept separate. Reference zero 16th/84th g [-.213486,-.041646], r [-.240719,-.039458]; reference local constant g [-.300222,-.048543], r [-.255804,-.003796]. No bias correction, no addition in quadrature to P4 sensitivity ranges; nine sites insufficient to calibrate target uncertainty, unknown covariance and geometry/PSF/detection errors. UNCERTAINTY CALIBRATION HOLD. Do not select local sky because of lower median alone; joint pass count lower for that mode.

## P6 literature audit and central-source sensitivity (READY, NOT RUN)

Post-P4/P5 literature review, no new imaging. Carlsten et al. 2019, arXiv:1901.07575v1, Table 1, sections 2 and 3.1 (https://arxiv.org/pdf/1901.07575): BK5N D=3.70 Mpc (source Karachentsev et al. 2013 compilation, individual tracer/error not yet traced), mu_i0=24.3 +/- .1, re=24.4 arcsec, g-i=.52 +/- .1, Mi=-11.6 +/- .1. CFHT MegaCam AB photometry extinction corrected unless stated; g-first Imfit single Sersic, i normalization only. Table B lists I.MP9701 and G.MP9701 (as printed; potential inconsistency with g filter nomenclature in section 2, not silently corrected). Radius axis convention not explicitly confirmed. No native i in DR11 North, no direct g-r vs g-i comparison, no filter conversion/adopted extinction; only contextual structural agreement. Source PDF text retrieved, web screenshot failed (cache miss), journal-version table not verified.

Caldwell et al. 1998 AJ 115 535, https://doi.org/10.1086/300233, preprint https://arxiv.org/pdf/astro-ph/9710286 (v2), sections 2.2,3,5 and Table 1: ground-based B,V photometry Vtot=16.72 +/- .25, B-V=.71 +/- .05, ellipticity .4, effective radius 20 arcsec, observed central V SB 24.5 +/- .2. Their exponent convention I=I0 exp[-(r/r0)^n], n=1.81 +/- .09 corresponds to modern Sersic index 1/n~.5525, first-order uncertainty .0275; do not compare unconverted indices. HST resolved TRGB modulus 27.9 +/- .15 (D~3.80 Mpc, historical distance scale; excludes possible HB systematic), E(B-V)=.048 in that work. Not an adopted DR11 extinction. HST identifies apparent central nucleus as background spiral ~2 arcsec off centre; authors interpolate across it for ground-based photometry (reported ~1% V light, residual central steepening). This is independent evidence of a projected contaminant, not proof of Tractor identity. PDF text retrieved, screenshot failed, no archival HST/CFHT FITS downloaded.

P2 catalogue near P4 reference centre: main brick primary OBJID 3541, REF_CAT empty, REF_ID 0, DEV, RA 151.17238159392537 Dec 68.25630242230564, separation ~2.65 arcsec (east -.75, north -2.54), SHAPE_R=1.048399 arcsec, Tractor model flux g/r/z 2.084296/4.678450/7.982790 nMgy. Nearest non-L4 entry to reference centre, plausible candidate for published background spiral; exact cross-identification unconfirmed. P6 only sensitivity, no membership adoption, no source subtraction or masked data fill. Do not ascribe z anomaly to this source.

New script scripts/benchmark_bk5n_central_source.py at b8a3967519db10461d0f92ee3bb2cfa6efd9479e, derivative of P4 driver blob fdde81721900676fa5c27a2ca6ab712766c0e6ee; original P4/P5 and frozen estimator unchanged. Exact seven parent receipts; P2.1 replay and P4 reference a=75 native support and fitted parameter replay. Freeze P4 reference geometry, all three constant sky cases and both estimators; 0/3/6 common-core FWHM circular exclusion centred on exact candidate ID (3/6 FWHM ~4.69/9.37 arcsec). 18 conditional fits; record removed pixels and signed flux (contains galaxy light), original coverage gates unchanged. Deliberate central hole may cause original gate failure; such results remain BLOCKED_COVERAGE_STRESS_FIT_ONLY, evaluated solely to quantify model sensitivity, never coverage-eligible or accepted totals. No change to partition definition, no automatic choice of mask or correction. No new downloads. Static source adaptation only, not compiled or executed locally. P5 accuracy and uncertainty HOLD remain irrespective of outcome. Next closeout should consolidate remaining blockers and leave general improvements for future development/independent fields.

```powershell
$root = "C:\Users\frigi\DESIDERAProjects\BK5N"
python scripts/benchmark_bk5n_central_source.py --directory "$root" --download-report "$root\download-report-after-20261130T1622019588573Z.json" --scene-report "$root\benchmark-bk5n-scene-sky-20261130T165502369012Z.zip" --aperture-report "$root\benchmark-bk5n-aperture-20261130T170535712128Z.zip" --moffat-report "$root\benchmark-bk5n-psf0-moffat-baseline-20261130T164436154996Z.zip" --geometry-report "$root\benchmark-bk5n-geometry-20261130T171307587154Z.zip" --target-report "$root\benchmark-bk5n-spatial-target-20261130T171759812344Z.zip" --injection-report "$root\benchmark-bk5n-spatial-injection-20261130T172516745034Z.zip"
```
Return benchmark-bk5n-central-source-*.zip, or traceback if no receipt.

## 2026-12-08 — SBF05–09 evidence checkpoint (DIAGNOSTIC_NOT_ADOPTED)

See [the complete scientific checkpoint](../validation/BK5N_SBF_CHECKPOINT_2026-12-08.md) and [the archived reproducibility drivers](../../scripts/bk5n_sbf/README.md). The 16 Python drivers and external evidence manifest match the checkpoint bundle's Git blob hashes. The documented population grids, original FITS and generated JSON remain outside Git. External bundle DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip SHA256 e290667bcc5094e9d2ff02b9b7935641339668ca0804aaa772637ab146feb60e; MIST return SHA256 4d3f1bde42bbe933dd0793f84f43aab8299a7a6f15703d7a59317e15749a3a41.

The previously missing fit *source scripts* were found on this branch at parent 39072a6253308c2d3fc5d64002caf804c5154cfc: scripts/benchmark_bk5n_sbf05a_joint.py, scripts/benchmark_bk5n_sbf05b_nonlinear.py and scripts/benchmark_bk5n_sbf05b_refit.py. This does not recover their unexported covariance matrices, per-realization results or prove that the archived run used exactly those source bytes. The 05A driver saves marginal validation SD and a condition number, but not the spectral covariance, design matrix, or validation draws. The historical external manifest describes availability *in the bundle*, not repository-wide absence.

Off-repository execution on the preserved source bytes: SBF06C synthetic invariants, SBF06E missing-endpoint and mapping tests, native SBF06E interpolation test, SBF09A synthetic invariants PASS. SBF09D replay from the five source JSON files matched the archived audit byte for byte (SHA256 3e160e6222efdae72864ebadab50f4b9ff82cc2bd85ee684178012d22c622aa8). No image replay, full-repository pytest or science acceptance is asserted by these checks. All 12/16 PSD-boundary solutions and conditional uncertainty limitations remain documented. No gain correction or distance adopted.

## 2026-12-08 — generalized SBF moment closure core (DIAGNOSTIC_NOT_ADOPTED)

New opt-in numerical module `src/lsbpipe/photometry/sbf_closure.py` complements the existing `sbf_moments.py`. It does not replace the historical estimator, change the fitting objective, or modify production/GUI/CLI outputs. It implements distance-independent conservative auto/cross-ratio bounds for all nonnegative SSP mixtures, exact coherence extrema, relative PSD/constraint diagnostics and signed unconstrained estimates. Shared selection, filter system, and first/second-moment normalization are required; model-bound comparisons are not a calibrated likelihood. Boundary estimates are flagged, never interpreted as an intrinsic coherence measurement. No distance, correction, or p-value is returned.

Verified on exact new source bytes in an isolated local Python environment: 11/11 tests in tests/test_sbf_closure.py passed, including randomized mixture and scaling invariants, exact interior mixture extremum, zero-cross case, invalid moments and PSD-boundary separation. Independently reproduced all 13 archived PARSEC/MIST groups from original moment arrays with maximum absolute difference 3.331e-16 in dimensionless bounds; all 12/16 constrained/PSD-boundary cases reproduced from original SBF05A rows. These are direct numerical tests, not full-repository tests. Full CI and exact-source replay of covariance exports remain pending. MIST hybrid and all earlier science limitations retained.

## 2026-12-08 — SBF10A/B conditional statistical calibration

See [SBF10A joint evidence](../validation/BK5N_SBF10A_JOINT_EVIDENCE.md)
and [SBF10B calibration](../validation/BK5N_SBF10B_CALIBRATION.md).
Full synthetic grid: 121 truths, 968 rows, 123904 attempted test fits;
signed 0/61952 failures, legacy PSD 1006/61952 failures, ten additional
returned solutions fail a stricter scaled PSD diagnostic. Synthetic noise
is not a BK5N coadd noise model. Evidence export is implemented but the
real archive replay has not been performed. No correction, detection
significance or distance adopted. External synthetic grid SHA256
aa464b4e3dd1678c05236fd4e17d768a7a33d28154677d48b428bf4630cbeda2.

## 2026-12-08 — SBF10C convex PSD projection

See [SBF10C numerical audit](../validation/BK5N_SBF10C_PSD.md).
New opt-in projected convex solver: 61952/61952 test and 61952/61952
calibration estimates certified numerically on the paired SBF10B synthetic
grid; historical test failures exactly reproduced (1006). Max computed
half-quadratic gap 1.793e-9. Null bias and weak-g bias remain even with
converged optimization. External grid SHA256
f90d8be509f402a577598f94d88fab0c9cc99b76b6453277f40c00908947ca91.
Historical solver unchanged; no real BK5N replay, no science adoption.

## 2026-12-08 — SBF10D conditional detection

See [SBF10D detection calibration](../validation/BK5N_SBF10D_DETECTION.md).
368640 synthetic fits; no exceptions. Fixed-metric global PSD improvement
with shared nuisance and conservative finite Monte Carlo ranks. At 20%
true noise excess, nominal 5% false positive rate is 96.423% fixed noise
versus 10.706% profiled; grid-envelope profiled 5.188% on the five tested
noise scales only. No astronomical detection, confidence interval or
science adoption. Real SBF10A evidence still missing.

## 2026-12-08 — SBF10E discrete confidence sets

See [SBF10E joint confidence sets](../validation/BK5N_SBF10E_CONFIDENCE.md).
121 signal nodes, five noise scales, 77440 calibration and 77440 test
fits completed. Nominal 95% mean coverage at +20% noise .9031, envelope
.9579. Finite discrete grid only; conditional on synthetic training model.
Weak-g example rejects zero but retains all five nonzero auto-ratio grid
values at 95%. No BK5N or population-model rejection. External full banks
and summary hashes in the stage document. No science adoption.

## 2026-12-08 — SBF11A joint population profiling

See [SBF11A population profile](../validation/BK5N_SBF11A_POPULATION.md).
19320 finite population rays from archived strict PARSEC and MIST hybrid
moments; exact nonnegative distance/noise profiling, 1542 synthetic
spectrum/policy fits. Raw library minima weakly discriminate injected
libraries. No calibrated composite model test or actual BK5N fit.
External receipt SHA256 ef816a05154759535940df34b3343346f218930c13314b23ff7d9b219f46862c.

## 2026-12-08 — SBF11B integrated-color feasibility

See [SBF11B color audit](../validation/BK5N_SBF11B_COLORS.md).
All nonnegative mixtures of strict PARSEC rows fail the HSC color box;
MIST hybrid can match both colors, but not within the selected old
metal-support interval. 809 finite MIST templates pass the two color
boxes, 143 additionally pass the V-light condition. Their central
SBF ratios still differ; no statistical rejection or distance adoption.
External receipt SHA256 9d4dfca30ee50ef98e244060915fea15293a885597230c6499158a633f6fb15b.

## 2026-12-08 — SBF12A observational replay preflight

See [SBF12A frozen replay](../validation/BK5N_SBF12A_REPLAY.md).
Historical JSON verified, two original archive hashes missing in accessible
files. Replay wrapper and scanner tests added. No real covariance recovered;
status BLOCKED_MISSING_FROZEN_INPUTS. No science adoption.

## 2026-12-08 — SBF12B/C recovered real native-PSF covariance

See [SBF12C recovered spectral audit](../validation/BK5N_SBF12C_OBSERVED_AUDIT.md).
16 real conditional spectral covariances and 1040 observed/holdout fits
independently audited; original SBF12A still blocked. SBF12B native scene
PSF differs numerically from historical fingerprints. All 16 conditional
null ranks saturate at 1/65; no calibrated detection. MIST hybrid has
lower finite-library profiled objective than PARSEC in every row; no
population rejection or distance adoption. Evidence and source hashes
recorded in the stage document.

## 2026-12-08 — SBF12E independent image-bank audit

See [SBF12E fixed-scene bank audit](../validation/BK5N_SBF12E_BANK_AUDIT.md).
All 7424 base simulations and 1484816 convex fits audited. Nominal
null rank 1/2049 for all 16 rows; independent 10% scale envelope
15/16 p<=.05, independent 20% only 1/16. Free-noise rows all pass
10% envelope. No population rejection: fixed injected references
are not composite libraries. Noise grid is hypothetical, real-sky
exchangeability remains unverified. Standalone audit rerun produced
byte-identical JSON. Source/evidence hashes in stage documentation.
Science HOLD.

## 2026-12-08 — SBF12G real sky and frequency sensitivity

See [SBF12G sky transfer](../validation/BK5N_SBF12G_SKY_TRANSFER.md).
82 eligible sky tiles and 31 spatial groups audited. 26/31 groups
within independent 10% scale box, all within 20%; lowest frequency
bin shows systematic positive cross residual and auto shape mismatch.
Exploratory deletion of that bin: 193544 GLS fits, nominal p<=.05 in
all eight free-noise rows, differential 10% envelope only 1/8.
No calibrated target nuisance bounds; no detection or distance adoption.

## 2026-12-08 — SBF12I returned PSD variants

See [SBF12I audit](../validation/BK5N_SBF12I_PSD_AUDIT.md).
All 8 PSDs and 124 folds verified; 32 cosine has lowest descriptive
heldout RMS in both bricks, reduces low-frequency residuals, increases
target predicted low-frequency noise. 64 fixed-metric fits show lower
SBF amplitudes and higher conditional distances. No new calibrated
significance, no adoption. Source and evidence hashes documented.

## 2026-12-08 — SBF12K finite PSD/scale null audit

See [SBF12K null audit](../validation/BK5N_SBF12K_NULL_AUDIT.md).
10240 base null draws verified; 2048008 certified GLS fits completed.
All eight free-noise rows pass nominal and common scale envelopes,
6/8 pass independent 10% and 0/8 independent 20% over all PSDs.
No post-hoc selection of rows, no target transfer guarantee, no
new distance coverage. Science HOLD. Reproducibility hashes recorded.

## 2026-12-08 — SBF13B response-identifiability audit

See [SBF13B audit](../validation/BK5N_SBF13B_IDENTIFIABILITY.md).
All eight response rows checked. Source and stellar spectral spans
nearly coincide; source-only PSD fits slightly better in all eight
rows when amplitudes unbounded. No empirical source-amplitude
constraint or model-selection significance. Avoid double counting
source power already included in external sky PSD. Science HOLD.

## 2026-12-08 — SBF13D matched catalogue receipt audit

See [SBF13D catalogue audit](../validation/BK5N_SBF13D_CATALOGUE_AUDIT.md).
15 observed sources in 5–35 arcsec, 10.776/14.229 expected after depth
matching; eight S/N>=5 and one PSF S/N>=5. Gross 22–26 flux-squared
excess strongly control-dependent and not residual contamination.
36 matched cell entries and 288 arrays verified. No adopted amplitude
bound or distance. Science HOLD.

## 2026-12-08 — SBF13F individual source retention

See [SBF13F audit](../validation/BK5N_SBF13F_RETENTION_AUDIT.md).
22 unique sources, all centers excluded, frozen POINT 3541 negligible
in fixed windows. Phase-independent bounds on saved point proxies
are tiny except an unphysical point representation of central SER.
Extended morphology, missing-source completeness and photon noise
remain unconstrained; no correction or distance adoption.

## 2026-12-09 — SBF13H extended hypothesis audit

See [SBF13H audit](../validation/BK5N_SBF13H_EXTENDED_AUDIT.md).
46/48 modeled, coherent noncentral full-flux auto power <0.018% of
observed autos; 24 fixed-metric fits change rr by <0.08%. Two blocked
sources, one missing g band; central SER separate, not a residual.
No bound on all contamination or calibrated distance. Science HOLD.

## 2026-12-09 — SBF13J blocked-source receipt audit

See [SBF13J audit](../validation/BK5N_SBF13J_BLOCKED_AUDIT.md).
Both formerly blocked hypotheses evaluated/enclosed; combined
47 noncentral template bound <0.091% of source-only rr prediction.
24 DEV-only fixed-metric fits change rr by <0.141%. Conditional
known-source result, not completeness or true contamination bound.
No adopted subtraction or distance. Science HOLD.

## 2026-12-09 — SBF14B native detector recovery audit

See [SBF14B completeness audit](../validation/BK5N_SBF14B_COMPLETENESS_AUDIT.md).
64152 injections, all 128304 threshold decisions reproduced.
Area-weighted target m50 23.686–24.545 at threshold5, paired
comparisons do not show systematic loss on target. Diagnostic
recovery only, not Tractor completeness or unresolved LF.
No adopted contamination bound or distance. Science HOLD.

## 2026-12-09 — SBF14D frozen peak census audit

See [SBF14D audit](../validation/BK5N_SBF14D_PEAKS_AUDIT.md).
Five/two annulus peaks at thresholds4/5, all 72 conditional
Gaussian null marginal tails <=.05 for each threshold. Counts,
matched depth and exact light budget checked. Excess not a
stellar-origin identification or unresolved population bound.
No combined significance or distance adoption. Science HOLD.

## 2026-12-09 — SBF14F paired population pilot

See [SBF14F audit](../validation/BK5N_SBF14F_PILOT_AUDIT.md).
All 1408 pilot configurations verified. Mono-flux r24.5 can
reproduce observed peak count pair, but larger r skew/excess
in most nominal draws. No calibrated model exclusion. Full
128-draw run next; pilot prefix reused, not independent.
Science HOLD.

## 2026-12-09 — SBF14G full population bank audit

See [SBF14G audit](../validation/BK5N_SBF14G_FULL_AUDIT.md).
11264 configurations checked; exact pilot prefix. Split-bank
exploratory joint scores leave nominal Poisson r24–25 and MIST
Gaussian hypotheses viable. No calibrated exclusions, empirical
contamination fraction or distance. Science HOLD.

## 2026-12-09 — SBF15A/B closure programme

See [SBF closure gates and physical profile](../validation/BK5N_SBF15_CLOSURE.md).
Executed discrete stellar library 357 measures, 129758 weighted nodes,
prior moments reproduced at machine precision. Exact common-rate
spectral transfer and mixed profile executor prepared and externally
unit-tested; real pixel run pending. Explicit NO_DISTANCE option.
Science HOLD.

## 2026-12-09 — SBF15C physical profile gate

See [SBF15C audit](../validation/BK5N_SBF15C_PROFILE_AUDIT.md).
All 2176 original objectives independently reproduced. Free-source
profiles yield infinity or 11.5–20 Mpc minima on extended grid,
with delta chi2 to infinity <0.097. Spectral-only NO_DISTANCE;
science HOLD pending joint discrete-population inference. Source
caps sensitivity only, no adopted constraint or distance.

## 2026-12-09 — SBF16A finite joint closure

See [SBF16A experiment](../validation/BK5N_SBF16A_CLOSURE.md).
Discrete bright marks with controlled faint Gaussian tail;
20 exact population moment comparisons passed. Fixed joint
screening protocol and six zero-stellar cases per PSD.
Full local run pending; no calibrated distance inference.
Science HOLD.

## 2026-12-10 — SBF16B final BK5N decision

See [final decision](../validation/BK5N_SBF16B_FINAL_DECISION.md).
All 12288 configurations and 64 conditional tails independently
checked. Six of 12 zero-stellar configurations pass at nominal
noise, two at photon proxy .10. Predeclared abstention gate met:
BK5N NO_DISTANCE, no adopted distance. Benchmark investigation
closed; move to SBF17 independent validation. Not production
validation or proof of absent SBF.
