# SBF17A — batch acquisition and ChatGPT collaboration

State: input orchestration implementation; not a universal SBF estimator.
Continue existing science/bk5n, draft PR95. Preserve the benchmark registry
in BENCHMARK_PROGRAM.md; no separate sample list. DB14–DB24 remain locked;
DB03 remains deferred as recorded in the programme. BK5N SBF decision is
NO_DISTANCE (SBF16B); its other photometry statuses are not changed.

## Implemented interface

scripts/sbf_benchmark.py has two commands:
- plan: exact development IDs, release/region, g/r, explicit circular
  screening geometry, official catalogue fingerprints. Reuse existing
  catalogue cache and open geometry and the requested regional summary
  once for the batch. Offline by default; --discover explicitly permits
  catalogue retrieval. No FITS product download. Freeze plan SHA256.
- run: verify plan, deduplicate exact release/region/brick/product URLs,
  reuse completed files, optionally download missing products with
  --download, 1–4 workers and conservative limits. Use existing
  validated transfer and coverage code, not a parallel science loader.
  No reprojection, no FITS modifications. Shared archive root retains
  original Legacy layout. Coverage includes IMAGE/INVVAR/NEXP/MASKBITS
  WCS and instrument validity checks; Tractor acquired but not scientifically
  validated. No native PSF acquired by this command: psfsize is not a PSF.
  Missing files or incomplete coverage recorded, exit 2 with handoff ZIP
  where possible. Resource guard or invalid plan blocks before acquisition.

The file count x maximum file size is a conservative cap, not estimated
download size. Defaults 32 missing files, 512 MiB per file, 16 GiB upper
bound, 1 GiB spare disk, two workers. Explicitly review plan before
authorizing download. No HTTP byte-range continuation; rerun for missing
products, completed products retained. Existing local SHA is not verified
against remote authoritative checksum. Existing invalid-signature files
are reported, never overwritten. Lock applies only to this runner; do not
run other writers against the same cache. If interrupted and lock remains,
verify no runner active before manually removing it. Existing archive roots
with the exact release/region layout can be reused without copying.

## Collaboration contract

GitHub is canonical for code, tests, scientific decisions and protocol.
Original FITS, large arrays and model banks stay on the user's machine,
outside Git. A single compact ZIP per batch contains START_HERE.md,
plan.json, report.json, manifest.json. Preserve the ZIP and referenced
cache bytes, upload ZIP to the DESIDERA ChatGPT project. ChatGPT reviews
coverage, failures and next scientific decisions; commits reusable changes
on the existing branch. No distance reference data in fit inputs or ZIP.
No automatic acceptance, no silent selection of an individual brick, no
claim of combined pixel support from per-band coverage. Runtime reported
for benchmarking; no claimed speedup before measurement.

## Example (development acquisition smoke test, not positive SBF controls)

PowerShell from existing DESIDERA root; create a single shared cache only
if no suitable existing root. DB04 and DB06 are in the same field group;
DB08 provides another field. DR9 North g/r and 60/90/150 arcsec radii are
screening choices only, not universal galaxy/sky apertures. Review plan
and disk usage; test first two objects, then add DB08 after evidence.
python scripts/sbf_benchmark.py plan --ids DB04 DB06 --release dr9 --region north --width-arcmin 6 --target-radius 60 --sky-inner 90 --sky-outer 150 --discover --output PATH/plan.json
python scripts/sbf_benchmark.py run --plan PATH/plan.json --cache EXISTING_CACHE --output PATH/return.zip --download
Without --download, inventory and coverage only. For reruns use unused
output name; no repeated plan discovery necessary.

## Remaining gates

17B: generic native PSF and sky/scene input adapter (currently BK5N-specific
scripts/receipts include hard-coded geometry, hashes and masks). Extract
generic kernels without weakening historical regressions. Compare new
adapter on immutable BK5N data and an independent development object.
17C: physical profile and joint simulations as parameterized stages,
checkpoint with inputs/config/code hashes and controlled resource usage.
Port external 15A/15B/16A executors only after exact parity and library
provenance review. Preserve abstention semantics; BK5N negative control.
17D: freeze scientific criteria and validation protocol, run positive
controls with external references withheld; record failed/abstained cases.
17E: reserved holdouts only after freeze. SBF18 production promotion
depends on calibrated bias, coverage, domain and abstention handling.
No new GUI, public CLI change, production adoption or main merge.
Offline tests added; actual CI and first observational run pending.

## Supplemental development cases

User selected KDG 64 next. Use DEV-KDG64 from BENCHMARK_PROGRAM.md,
outside the frozen 24-case sample. Original holdouts stay locked.
Existing DB04/DB06 plan may be retained unused. Reuse catalogue and
LegacyCache. Suggested initial command:
python scripts/sbf_benchmark.py plan --ids DEV-KDG64 --release dr9 --region north --width-arcmin 12 --target-radius 150 --sky-inner 270 --sky-outer 330 --output PATH/KDG64_SBF17_plan.json
Use --discover only if catalogues missing. Inspect candidate count
and product manifest before explicit --download. No automatic
science brick selection, no PSF or distance at this stage.

## Bounded automatic transfer retry (2026-12-10)

Initial KDG64 DR11 run reported 29 DOWNLOADED and three ERROR:
1512p680 image-r timeout, 1515p677 nexp-r and 1518p680 image-g
remote disconnects. Source: user-supplied console output; return
ZIP SHA reported by local runner
06c687c3914390143f15507a867cfa507dab0b7a1b021ad399682b3daf3b6e90.
The archive itself was not independently inspected for this note.
PSF was correctly blocked by missing r coverage on 1515p677.

Batch runner now retries transient network errors after the initial
parallel pass, one file at a time, default 2 retries with 2 and 4 s
backoff (--retries 0..3). Retry selected HTTP 408/429/5xx,
timeouts, connection failures, incomplete HTTP reads and exact
Content-Length mismatch. Respect integer Retry-After up to 60 s;
otherwise leave HTTP error for review. Permanent HTTP, local cache,
FITS signature and resource errors are not retried. Record retry
history and counts. Resource cap bounds stored new bytes, not total
network traffic across retry attempts. No byte-range resume.
Existing completed files remain untouched. No change to scientific
coverage, PSF gates or original FITS transfer implementation.
Prior scene/PSF commit both CI workflows passed; new tests prepared,
new CI and actual recovery pending.
