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
