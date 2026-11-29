# NGC2146sat-derived experimental annular diagnostics (2026-11-28)

Status: **DIAGNOSTIC_NOT_ADOPTED / SCIENCE HOLD**. The new numerical
components are opt-in research APIs, not a replacement for existing
photometry or a new default GUI workflow.

## Implemented components

| Module under src/lsbpipe/photometry | Role |
| --- | --- |
| uncertainty_budget.py | Conditional magnitude covariance with shared extinction and explicit zeropoint covariance; finite tested scenario extrema |
| stellar_contamination.py | Native-WCS stellar core and directed tapered-ray proposals; compact radial halo template; rank/condition-gated independent far-sky and near-halo block fits with buffered held-out sectors |
| radial_models.py | Explicit smooth nested ellipse hypotheses with conservative non-crossing gate; radial Sérsic intensity and untruncated model integration; signed observed growth and conditional plateau check |
| annular_inference.py | Contiguous total/ring/sector support; finite PSF adjoint; linear covariance propagation; bounded GLS and correlated holdout predictions; ring-domain control comparison |
| native_annular_diagnostic.py | Explicit native-frame/scene/correction/PSF identity checks; signed ring measurements and joint conditional Sérsic fit on exact common observed support |

All use the existing NativeBandFrame and SceneState contracts where applicable.
Original FITS remain immutable. No new external dependency is introduced.
No default star radii, sky guards, Sérsic bounds, calibration errors or
covariance kernel parameters are taken from NGC2146sat.

## Opt-in workflow

1. Load native data using the existing validated FITS loader. Preserve the
   frame input SHA-256, WCS fingerprint, release, region, brick and band.
2. Supply explicit star positions and core/ray hypotheses. Review the
   MaskLayer proposals before adding them to a SceneState. Native hard
   exclusions are always preserved by the new diagnostic.
3. Supply a strict galaxy guard and a far-star guard outside the chosen
   compact template. fit_native_independent_sky_halo returns provisional
   NativeCorrection rasters, the proposed core/ray layers, disjoint block
   samples and frozen linear influence matrices. Repeat with predeclared
   held-out sectors; never select a model by galaxy curve-of-growth shape.
   The halo contains NaN inside its excluded core by design. The strict
   implementation does not implicitly subtract a galaxy model.
4. Supply a reviewed NestedEllipse hypothesis, exact native scene,
   residual sky and any explicitly chosen source/halo corrections, and an
   explicitly same-frame empirical PSF. prepare_native_annuli returns
   signed observed fluxes, formal diagonal variance, per-sector coverage,
   and a finite PSF-response matrix. Missing rings are NaN, not zero.
   Coverage is in-frame only: geometric containment needs a separate check.
   Row chunks and an explicit default 2 million work-pixel gate limit
   memory; use validated native cutouts without changing original FITS.
5. Supply the full conditional covariance in explicit band/ring order.
   fit_common_support_sersic requires identical WCS, release/brick,
   geometry and exact valid-pixel support across bands. It uses caller
   supplied log-parameter bounds. Model extrapolations and measured
   fluxes have different meanings. No covariance rescaling by reduced
   chi-square is performed.
6. For external matched control vectors use control_model_comparison.
   Controls must have unique identities, identical declared support and
   nonoverlapping full footprints including sky-training regions. Counts
   of exceedances are not a calibrated false-positive probability.
7. Report conditional covariance and finite scenario extrema separately.
   Do not infer a probability distribution from sensitivity cases.

## Regression anchor, not scientific acceptance

NGC2146sat, DR11 North, brick 0965p780, reference
core26_compact_refit_50_L15_A50. Working hypotheses: 26 arcsec core,
tapered north ray, compact g/r halo cutoff 70/100 arcsec, independent
plane, conditional L15_A50 covariance and eligible radius 50 arcsec.
These are object-specific and must never become general defaults.

The numerical calibration regression uses the supplied
NGC2146sat_uncertainty_budget.zip manifest:

- core-mask-gls.zip SHA256:
  b677b20fa4d53beea80bf315fbeceeea1db0e00c36c2c7cc7cb125f684e38cb7
- core-publication-qa.zip SHA256:
  2c695197c2f679fb569383cc4211b6dcf31f81538e44a23c34eb2331798b775f
- outer-source-gls.zip SHA256:
  f27db2ad782425a9344b28c67bb4e76dfe9d6ab3346f2eaf23cfb8bcaee3e0f0
- full-brick-controls.zip SHA256:
  2153ed9c0b5b3a2255e8e05d356d5080ee518f43d92a8e6472b765d6aa879e84

Working color 0.313993 mag; conditional plus assumed calibration
sigma 0.095326 mag. Alternate halo changes the color substantially.
No independent CCD zeropoint calibration; no full confidence interval.
The observed outer excess is diagnostic, not an adopted second component.
Only two strict nonoverlapping controls at 80% coverage were available,
and none at 95%. Do not claim a confirmed physical envelope.

## Verification and outstanding gates

Tests are in tests/test_uncertainty_budget.py,
tests/test_stellar_annular_diagnostics.py, tests/test_radial_models.py
and tests/test_native_annular_diagnostic.py. They include synthetic
geometry/masks, direct vs adjoint PSF, signed flux, correlated holdout,
a real numerical covariance excerpt and a synthetic end-to-end native
scene. Execution status must be read from exact-commit CI, not inferred
from test presence.

Prior exact commit 724b1db9c581f271e5fdeff10a88464a3ad28df4 passed Survey
Explorer tests but failed the Windows offline GUI smoke suite in
test_sga_informed_radial_initial_ellipse_requires_explicit_review.
See Actions runs 46084871418 and 46084871407. No GUI changes in this series.

Still required before any default workflow/science adoption:
full exact-commit CI; full real-FITS replay against archived object
diagnostics; review of memory/edge support and sky/halo transfer;
calibration of joint block covariance and independent noise;
explicit fit/selection and regularization of varying geometry (the new
geometry class evaluates supplied hypotheses only); wider empirical
pixel injection/control selection; independent CCD calibration; full
publication/export and GUI workflow review. Existing diagnostic figures
remain external research products, not generated by this new API.
Never modify or merge main without approval.


## Follow-up: spatial block covariance, archive replay and export

- `block_covariance.py` builds the conditional spatial covariance from
  supplied ring-by-tile counts, design sums and fixed fitted sky/halo
  influence matrices. It rejects overlaps between training tile footprints
  and observed aperture tiles, supports matched far-control residuals for
  robust marginal scales and cross-band correlations, and evaluates
  explicit exponential kernel length/mixing hypotheses. It does not select
  a covariance scenario automatically or certify independent controls.
  Tile arrays must still be assembled from the exact native pixel support;
  the automatic adapter from native scenes is not yet implemented.
- `annular_export.py` writes a new ZIP with signed ring measurements,
  fit JSON, numeric NPZ and a SHA-256 manifest. Optional matplotlib
  figures show observed-support curves of growth and signed mean radial
  intensity (not reconstructed surface brightness). Exact fit input and
  covariance digests must match. It is not the complete six-figure
  publication exporter and is not wired into the GUI.
- `scripts/replay_ngc2146sat_annular.py` reads the historical template NPZ
  member in full_brick_controls_script.zip, core-mask-gls.zip and
  core-publication-qa.zip with the original SHA-256 checks. It tests the
  new GLS solver and correlated holdout against the archived 20-ring
  observed vector and PSF operators. It never downloads FITS or reruns
  scene preparation.

Example (PowerShell, from repository checkout with the package installed;
archives stay in the existing project thesis_figures directory):

```powershell
$d = "C:\Users\frigi\DESIDERAProjects\NGC2146sat\thesis_figures"
python scripts/replay_ngc2146sat_annular.py --template-archive "$d\full_brick_controls_script.zip" --reference-archive "$d\core-mask-gls.zip" --holdout-archive "$d\core-publication-qa.zip" --output "$d\desidera-annular-replay.json"
```

An independent SciPy calculation on the archived arrays reproduced the
reference chi-square 65.35565473 (12 degrees of freedom), maximum ring
prediction difference 2.27e-6 nMgy, and holdout chi-square 18.76479051
with residuals [3.63703817, 1.46130443] nMgy. This is numerical evidence
for the ring-domain reference, not a claim that the exact-commit package
suite or the full native FITS replay has passed.

New tests: tests/test_block_covariance.py and archive identity/no-overwrite
checks in tests/test_native_annular_diagnostic.py. CI must be checked for
the final head; intermediate runs can be canceled by successive commits.
The prior GUI failure is a Windows native access violation during
test_sga_informed_radial_initial_ellipse_requires_explicit_review, with
the worker stack in ellipse_seed._outer_boundary. Root cause is not
established; do not disable the test or change scientific algorithms
merely to make CI pass.


## Native covariance adapter (follow-up)

The previously missing native adapter is now implemented as
`native_scene_block_covariance` in block_covariance.py. Opt-in sequence:

1. Fit each native band with fit_native_independent_sky_halo; use a
   common block lattice and explicit holdout angular sector. Far held
   blocks are retained separately, not used to fit sky or halo.
2. Review and add the proposed core/ray layers, then intersect native
   validity with common_native_validity. Use that mask and
   retain_pixel_support=True when preparing each annular record.
3. Pass the exact frames, records and independent halo fit results to
   native_scene_block_covariance. It verifies grid, data and correction
   identity, exact observed ring support, and disjoint training/control
   tiles. Far controls must match both tile positions and pixel-mask
   fingerprints across bands. Block means, counts and formal IVAR
   variances are retained in the halo-fit results.
4. Use fit_native_covariance_sersic to bind the conditional covariance
   to the exact annular records and export as before.

This is a NEW conditional covariance hypothesis, not an exact
reimplementation of the archived L15_A50 matrix. It models coherent
tile fluctuations as additive to independent pixel-IVAR noise. It
subtracts the median formal block-mean variance from the robust
paired far-control covariance, rejects unresolved or indefinite
coherent covariance, and propagates independent IVAR through ring sums
and fixed sky/halo influence matrices. No covariance eigenvalue
clipping, arbitrary jitter or automatic fit acceptance is used.
The control residuals still include uncertainty of predicted sky;
robust scales and clipped correlation are approximate, and spatial
stationarity, independence of pixel IVAR and transfer from held-out
control tiles to aperture tiles remain hypotheses. The model does not
propagate compact-source or geometry refits. An insufficient control
sample is a failure, not permission to relax the support criteria.

New tests exercise the noise decomposition, exact formal IVAR
propagation, and a synthetic native two-band pipeline. Their presence
does not establish execution. Real FITS replay, comparison against
archived covariance, empirical calibration, geometry optimization,
and GUI integration remain open. Do not update adopted photometry.


## Regularized geometry inference (follow-up)

`geometry_inference.py` adds three PSF-forward hypotheses on the same
predeclared native block support: fixed reference, free constant ellipse,
and two smoothly varying nested endpoints. The geometry midpoint and
endpoint differences are bounded; the entire variable parameter box
must satisfy the conservative non-crossing certificate of NestedEllipse.
The user supplies explicit regularization scales, profile bounds, block
size, minimum usable fraction, holdout buffer and block intensity scales.
There is no automatic geometry selection or calibration of the diagonal
block score as a chi-square. The penalty is recorded separately.
A finite PSF convolution footprint is required inside the native frame.

The native adapter verifies frame, WCS, mask and correction/PSF identities,
uses common_native_validity, and preserves the split and geometry
configuration. The selected geometry can be returned only after explicit
review via reviewed_geometry_candidate; this does not adopt a measurement.
Geometry candidates with failed or boundary-constrained optimization
are rejected by that review helper. The entire result is diagnostic.

Historical NGC2146sat_reggeom_fits.csv, variable, all, g, gives endpoint
q=0.5604268448317696 and 0.67487168 (rounded), PA=44.867813 and
50.866228 degrees, and transition 10–70 arcsec. The conservative nesting
margin for these archived parameters is 0.14809569. An independent
calculation on 100000 uniform tangent-plane test positions reproduced
the original 52-step bisection using the new endpoint/transition
shortcut to max absolute 2.73e-11 arcsec. This checks the radius algorithm,
not an end-to-end real FITS geometry fit or a package CI result.

Regression tests in tests/test_geometry_inference.py cover synthetic
PSF-convolved geometry recovery, radius equality, holdout leakage,
bounds, native identity and explicit review. Full CI is still required.
At exact prior commit cac0414fcc7b7f9a3f81c20c4c3dbdd1328c1c2e,
Ubuntu Python 3.12 reported 1058 passed, 49 skipped and one failure:
test_native_joint_workflow_on_synthetic_frames had insufficient inner
ring sector support. The test fixture now samples the same 40 arcsec
field at 0.5 arcsec/pixel instead of 1 arcsec/pixel, preserving the
coverage gate and a hard exclusion. This repair requires exact-commit CI.
The prior Windows GUI access violation remains unresolved.

Outstanding: evaluate geometry candidates on real native frames with
predeclared bounds/splits, joint empirical covariance calibration,
full real-data replay, profile family and pixel injection studies, six
publication figures, end-to-end workspace orchestration and GUI review.
No new method is science-adopted.


## Staged native workflow (follow-up)

The exact prior commit b1edfc217850dd065202be62e0e74a6834c5772e
passed all six Survey Explorer jobs (Ubuntu and Windows Python 3.10
and 3.12, package wheel and GUI import) and the Windows UI baseline.
Actions runs 46139519136 and 46139519113. The earlier native access
violation did not recur; its root cause has not been established.

`native_workflow.py` composes the previously separate research APIs:

- prepare_scene_candidates fits each band on its existing native scene,
  constructs candidate additional mask layers, and retains correction
  rasters, PSF identities and block fits. Original scenes stay unchanged.
- geometry_candidates optionally evaluates PSF-forward fixed, constant
  and varying geometry after explicit mask review.
- run_reviewed_annular_workflow requires mask confirmation and an
  explicitly reviewed NestedEllipse, computes common valid support,
  measures signed annuli, checks finite PSF footprint around the
  measured pixels and contiguous coverage of requested rings, builds
  conditional covariance, fits the joint Sérsic model and optionally
  writes a new diagnostic archive.

There is no fallback to a different radial limit, mask, geometry or
noise hypothesis. WorkflowBlocked carries the failed stage and reason
for expected scientific/input gate failures. Failed, boundary or
rank-deficient fits are not exported by this workflow as complete.
The PSF footprint check does not certify geometric containment of an
entire contour; in-frame coverage is still explicitly labelled as such.
The workflow uses an independently fitted single-star compact halo
per band and fixed compact-source corrections. It does not estimate
geometry uncertainty, select a covariance model, calibrate the noise,
or validate independent full-brick controls. No scientific acceptance
is implied by an archive or the DIAGNOSTIC_COMPLETE stage.

The in-memory candidate bundle is a research API, not a persistent
review token or an immutable serialized provenance artifact. Callers
must preserve the prepared results unchanged. Geometry provenance
from geometry_candidates should be preserved separately; passing an
explicit NestedEllipse is also supported. A dedicated GUI integration
and persistent review state remain outstanding.

tests/test_native_workflow.py adds a synthetic two-band end-to-end
fixture with different PSFs, bright star and correlated block noise,
plus review, coverage and archive tests. The new test execution
requires exact-commit CI. No real native FITS replay or additional
scientific adoption was performed in this follow-up.


## Asymptotic flux decomposition and differential injections (follow-up)

The exact prior commit 5e05ef5b77f7c47fd5fbba04e8c8aac336f3ca9a
had successful Ubuntu Python 3.10/3.12 scientific jobs and package wheel
in run 46145869317. The remaining jobs were canceled on subsequent
pushes. Do not attribute these results to the new head.

`asymptotic_diagnostic.py` requires the optional full in-frame
aperture PSF operator from prepare_native_annuli. It reports separately:
the signed valid-pixel aperture sum, model missing-pixel increment,
hybrid in-frame aperture flux, intrinsic Sérsic enclosed flux and
outer tail, PSF/sampling transfer (intrinsic enclosed minus full
in-frame convolved model), pure model total and hybrid corrected total.
The latter equals observed valid flux plus model total minus predicted
valid flux. No masked observational pixels are filled. Full finite PSF
footprint around in-frame aperture pixels is required; full geometric
containment of the actual contour remains unverified. Model magnitudes
are before extinction. Negative measured flux is retained.

The outer tail is integrated directly, with the regularized upper
incomplete gamma function for the constant-q outer domain. Conditional
component covariance uses the Gauss-Newton response of the parameters
to the training measurements and propagates the full ring covariance
through the total data-plus-model derivative. This retains the cross
term and does not add a separate independent parameter variance.
Neither the model total nor a plateau check establishes an empirical
asymptote or constrains arbitrary additional light outside the fit.
Optional workflow asymptotic_settings (including predeclared
aperture_count and optionally all three plateau settings) includes
asymptotic.json and full operators in arrays.npz. No automatic adoption.

`pixel_injection.py` creates a separate NativeBandFrame with an explicit
positive native-sampled Sérsic signal convolved with the empirical PSF.
It retains original invalid pixels, native masks, IVAR and NEXP, records
parent and model identities, and does not simulate additional noise.
Original FITS and in-memory observations stay unchanged. Annular records
carry the synthetic parent identity and the observational exporter rejects
them. The differential wrapper re-runs both the original and injected
workflow with matched hypotheses, checks identical measurement support,
refits sky/halo and covariance, and reports expected valid ring signal,
measured ring-flux change, biases and fitted model-total response.
Geometry and compact-source amplitudes remain fixed. This is a
differential stress test, not independent recovery of a component or
a calibrated coverage/false-positive experiment. The wrapper returns
a diagnostic result only; it does not write an observational archive.

Added tests in test_asymptotic_diagnostic.py, test_pixel_injection.py
and extended end-to-end native workflow tests. New tests still require
exact-commit CI. No additional real NGC2146sat measurements have been
made in this follow-up. Independent control positioning, replacement
injections and full noise/geometry/source refits remain outstanding,
along with real-FITS replay, full publication figures and GUI integration.


## Six-figure diagnostic export (follow-up)

`publication_products.py` provides an opt-in native-grid figure set.
Call run_reviewed_annular_workflow with publication=True and an explicit
new output ZIP path. Matplotlib is the existing optional demo extra.
The workflow passes the exact frames, reviewed scenes, fixed corrections,
PSFs, annular records, fitted parameters and covariance to the exporter.

Before rendering, publication_arrays independently reconstructs the
common validity, native annulus labels, corrected data and the finite
PSF-convolved model using the fitted radial interpolation. It verifies
native input/grid/scene identities, correction and PSF checksums, and
both observed and model ring-sum closure against the fit. A mismatch
blocks the export. No masked observational pixel is reconstructed.
The displayed model is masked to the same observed support as the data.

Six PNG/SVG pairs:
- 01_stellar_halo: before halo removal, halo model, corrected image;
- 02_prepared_images: corrected native images and geometry contours;
- 03_curve_of_growth: signed measured cumulative flux and same-support model;
- 04_surface_brightness: positive eligible measurements, before extinction;
- 05_model_residual: observed, PSF-convolved model, signed residual;
- 06_radial_model: signed mean radial intensity and raw model residual.

Native image axes are pixels, not claimed north-up sky coordinates.
Nonpositive flux stays in numerical tables but cannot be expressed as
a finite magnitude. Positive bins whose conditional lower flux interval
crosses zero are marked separately, without fabricated symmetric
magnitude errors. All error bars are conditional and all figures are
marked DIAGNOSTIC_NOT_ADOPTED. Raw residuals are not the correlated
conditional held-out residuals.

publication_arrays.npz contains the actual plotted rasters, common mask,
radius/annulus index, signed ring fluxes, conditional covariance and
support metadata. publication_qa.json records closure errors and
provenance. All members are covered by the existing ZIP manifest.
The full contour containment and empirical uncertainty calibration
remain unverified. These are publication-format diagnostics, not
scientifically approved final article figures.

Extended test_native_workflow.py checks all twelve image members when
Matplotlib is installed, manifest hashes, signed residual identity,
masked pixels and rejection of a substituted correction. CI installs
the existing exact,demo,test extras. New code has not yet passed
exact-commit CI and no real FITS publication figures were rendered
or visually inspected in this follow-up. Prior run 46146235229 for
742e2829 was canceled before completing. GUI integration and real
NGC2146sat replay remain separate open gates.


## Photometry Workspace: archive review acceptance plan

Source review: existing PhotometryWorkspace has four functional stages,
and stage/band navigation is persisted elsewhere. Introduce an explicit
Joint QA dialog from the Apertures stage, not another automatic analysis
or an incompatible navigation key. Use the existing project UUID,
selected release/region/brick and target position as the review context.

Acceptance cases before UI approval:
- Unbound/no target/no dataset: the action is disabled with a clear reason.
- Explicit local ZIP selection: a bounded read-only worker validates the
  complete diagnostic manifest, member hashes, dataset/anchor identity
  and signed ring tables before enabling review. Opening the dialog or
  canceling a file chooser performs no science operation.
- Missing, malformed, incompatible, changed and injected evidence must
  not appear as a successful review. Retain explicit recovery actions.
- Show band/radius/observed/model/conditional sigma and coverage without
  converting signed flux to magnitudes. Existing verified PNG figures
  can be inspected; absence of figures must be explicit.
- A project-bound review receipt is an explicit new JSON file selected
  by the researcher. It binds the archive digest, UUID, target and source
  selection; reopening verifies them again. It is not saved science,
  automatic adoption, or a checkpoint of a running numerical calculation.
- Empty, loading, populated, error, and resized states need offline
  regression coverage. Actual screenshot capture and inspection, Windows
  high-font/DPI and keyboard review remain separate GUI gates.

The archive schema does not currently encode a project UUID, and a
matching brick or nearby anchor does not prove galaxy identity or that
original FITS are still unchanged. Display this limitation; an explicit
researcher association is necessary before creating a receipt. This
increment intentionally does not launch the new multiband optimizer,
edit saved masks or automatically convert earlier PSF/Scene drafts.


### Implemented archive review increment

The existing fourth Photometry Workspace tab (Apertures) now provides
**Joint photometry QA…**. No fifth navigation key or new project
directory is introduced. The action is disabled without saved target
and dataset; on click the project passport is reread and UUID/source
identity rechecked. No FITS, network or science worker is opened.

`joint_archive_review.py` validates the supported ZIP schema, member
set and sizes, all manifest SHA-256 entries, exact selected source,
band order, target-anchor proximity within the existing project target
radius, signed ring table and fit/optional asymptotic/publication QA
provenance. It does not extract ZIP members or load NPZ arrays. PNGs
have size limits. These are integrity and association checks, not
authentication, numerical reanalysis, original FITS verification or
scientific validation.

`joint_archive_dialog.py` displays a loading/error status, provenance
summary, signed ring table and archived PNG selector. Existing figures
are viewed at fit-to-viewport or native display size. A read-only worker
is used for archive validation; new selection invalidates prior review.
A separate explicit confirmation enables a new JSON association receipt.
The receipt stores the exact archive SHA-256, absolute path and current
project context. Reopen is explicit, checks the current context and
revalidates the archive; moved/changed archives require a new review.
No project passport or adopted result is changed.

Tests: tests/test_joint_archive_review.py checks archive-format fixtures,
negative signed flux, association/receipt safeguards, corruption and Qt
empty/loading/populated/error/narrow states. test_native_workflow.py
also reads the actual exporter result from the synthetic native workflow.
scripts/capture_gui_baseline.py now captures four additional screenshots
with an explicitly synthetic archive-format fixture and action bounds.
No real research-object images are included in these fixtures.

Evidence at implementation time is E0 (source review). Exact new-head
CI and screenshot capture/inspection are pending; no visual approval
or on-device claim. The prior 230a07a CI was not observed completing
successfully before these edits. This increment is an archive review
interface, not yet a GUI launcher for the new numerical pipeline.
Next: integrate reviewed native Scene/PSF input snapshots, explicit
parameter setup and staged cancellable worker runs. Full resumable
computation state, original FITS verification, and real NGC2146sat
replay remain open. No changes to the numerical photometry algorithms
or science-adoption status in this GUI increment.


## Native launch bridge: acceptance plan

Prior exact head 36428dab865322c5e9856b7b88c22ab579da907f passed
scientific and Windows offline GUI Actions (46147055701, 46147055697).
Screenshots have not been visually inspected.

Reuse the current Scene snapshot and the existing local original-cutout
loader for explicitly requested additional bands. Require the same
project, source triplet, anchor, cutout width, full local quartet hashes,
draft digest, catalogue hash, grid fingerprint, and exact matching saved
PSF-0 source hashes. Preserve the current contamination-policy settings;
rebuild masks in the same native grid, never reproject. Sky-only target
protection and ambiguous-source veto must not become photometric
exclusions. No automatic star selection or model subtraction.
A mismatch must block preparation. The saved PSF's finite kernel is
experimental, not a science-accepted spatial PSF. Tests must exercise
stale source, mask and PSF evidence and preserve original support.

A staged GUI launch must expose input settings and explicit review,
run local I/O and calculations off the Qt event loop, and refuse stale
results. A complete run must not automatically update last_science.


### Implemented native launch increment

Photometry → 4 · Apertures → **Run joint photometry…** now opens a
staged diagnostic dialog. A currently loaded original Scene and current
prepared catalogue masks are required. The launch does not read FITS
until the explicit settings selection. No network or automatic download.
The user selects a settings JSON; the worker restores the saved PSF-0
models, reuses the active cutout, loads explicitly selected other bands
at the same width, regenerates their catalogue masks with the same
draft/SGA/preview policy, and prepares independent sky and halo candidates.

The bridge verifies original local quartet hashes, catalogue/draft/PSF
identity, hard validity, same grid, and exact source/manual/veto masks.
Sky-only protection and ambiguous overlaps are not photometric exclusions.
The existing contamination builder currently supports DR11 only.
The existing 2 million native work-pixel limit applies; a large cutout
can fail and must not be silently shrunk. Saved PSF-0 kernels are finite
experimental models, not validated extended/spatially varying PSFs.

The dialog shows the exact configuration and source evidence, plus
per-band native display rasters with existing and proposed exclusions.
The researcher explicitly confirms masks and the supplied nested
geometry/fit settings before running GLS. The run uses the pre-existing
native_workflow API in a worker. Geometry is a supplied hypothesis,
not automatically optimized in this dialog. Compact source corrections
are not applied by this first launch path. A successful result is held
in memory. A separate explicit save dialog writes a new ZIP, with
optional six-figure products. The fit JSON retains launch settings,
original full FITS hashes at Scene load, PSF lineage and mask digests.
No project passport, original data, or adopted science is edited.

The modal launch checks the current Scene identity and project binding
before and after workers; a stale result is not attached to the active
workspace. Closing during prepare/GLS cancels queued work or discards
the result of a running worker (no forced termination). Closing during
export is blocked until the operation returns. This does not lock
external file editors or rehash original FITS again at export.
The archive describes the frozen loaded inputs. No automatic persistence
of a partially completed run is implemented.

#### Settings JSON schema

Top-level keys are exactly:
schema, bands, halo, geometry, annular, covariance, fit, asymptotic.
schema must be "desidera.joint-launch/1". bands is the explicit ordered
list, including the currently loaded Scene band. halo maps each band to
star_icrs, core_arcsec, cutoff_arcsec, power, pivot_arcsec,
galaxy_guard_arcsec, far_star_guard_arcsec, rays, block_size,
minimum_block_fraction, holdout_pa_deg, holdout_width_deg, buffer_deg,
sky_degree. Each rays entry is {pa_deg, knots}, where knots are pairs
of distance and full width in arcsec. The galaxy anchor is taken from
the validated project, not from the settings file.

geometry contains inner and outer (each east_arcsec, north_arcsec, q,
pa_deg), transition_start, transition_end. annular contains ring_edges
and radial_nodes (explicit arrays in arcsec beginning at zero),
n_sectors, ring_min, cumulative_min, sector_min. The radial nodes must
span the native radius map. covariance contains length_arcsec, mix,
minimum_control_tiles, clip_sigma. fit contains train_rings, test_rings
(Boolean arrays per ring, at least four training and one held-out),
initial, lower, upper (one physical parameter triple per ordered band:
central nMgy/pixel, radial scale arcsec, Sérsic index). The adapter
converts these triples into log parameters. asymptotic is null or an
object containing aperture_count and optionally all of
plateau_inner_count, fractional_tolerance, normal_multiplier.
There are no universal NGC2146sat-derived numerical defaults.
A synthetic example is available in tests/test_joint_native_launch.py;
it is NOT a configuration for a real galaxy.

Tests added for original hash/PSF/grid/draft/veto checks, sky-only
mask semantics, explicit configuration and empty dialog. The existing
synthetic native workflow now exercises the launch wrapper and
separate export, including the no-write-before-export gate.
The offline capture script adds the empty launch state. Populated
launch visual review, interactive stale-state/worker tests, high-DPI
review and full real-FITS replay remain outstanding. At this increment
new exact-head CI has not yet been observed. Do not mark the GUI or
scientific methods accepted based on source or test presence.


## Structured research settings editor (follow-up)

Photometry → Apertures → Run joint photometry → Configure and prepare
now opens JointSettingsDialog. The editor has four pages:
Star / sky (separate per-band parameters and optional ray knots),
Geometry (inner/outer nodes and transition), Annuli / covariance
(ring and model grids, coverage and conditional noise hypotheses),
and Fit / asymptote (explicit ring roles, per-band physical Sérsic
triples and optional plateau settings). Enter the ordered native bands
including the current Scene band. North excludes i. Numerical fields
are initially empty, not NGC2146sat-derived defaults.

Grids accept space-separated radii or max:count (uniform from zero,
count including both endpoints). Ray lines are PA ; distance width ;
distance width ; ... with full widths in arcsec. Ring roles are T
(training), H (held out), X (unused), one per ring. Import preserves
band order, physical profile ordering and exact stored radial nodes;
multiline fields avoid QLineEdit truncation. A validated settings
configuration can be saved explicitly as a new JSON file (no overwrite)
or passed directly in memory to preparation. Cancel does not discard
the prior completed launch. Editing invalidates the validation status.
No FITS or project science is opened or written by the editor itself.

The shared preflight additionally checks numerical halo guards, ICRS
range, block size consistency, coverage fractions, covariance ranges,
and optional asymptotic/plateau bounds before native preparation. This
is syntax/domain validation, not a determination that the requested
radii, control blocks, geometry, PSF or uncertainty model are adequate.
Existing native science gates remain unchanged.

Tests cover save/read roundtrip, no overwrite, rejected configuration,
6001-node import and uniform grid entry, per-band order, ray knots,
empty/invalid editor and no writes on Use. Four offline editor-page
captures include narrow annular and profile pages; actual screenshots
and visual inspection are pending. Prior launch commit 55807f0 had
package-wheel success; other science jobs and UI capture were canceled
by subsequent pushes (46156454707 and 46156454399). This increment
has not yet passed exact-head CI.

The GUI still takes an explicit nested geometry hypothesis; the
fixed/constant/variable PSF-forward optimizer exists but its candidate
evaluation and selection are not yet wired to this dialog. No full
checkpoint of partially computed sessions, scientific acceptance,
real NGC2146sat replay, or calibrated empirical recovery is claimed.


## Geometry comparison UI: acceptance plan

Use the existing PSF-forward geometry solver without modifying its
objective, bounds, numerical tolerances or masks. After mask review,
the researcher may explicitly specify a circular native sky region
and held-out angular sector, complete native block size, exclusion
buffer, scales, bounds and regularization. Freeze the geometric split
before seeing intensities. Retain exact native identities and support
hashes. The fixed reference is the supplied inner ellipse (not the
entire supplied variable hypothesis); use the existing supplied
transition and profile triples. No automatic selection by score.
Display all candidates, their training/holdout scores, regularization,
convergence and rank. Only an interior full-rank candidate may be
selected for further diagnostics. A selection change clears the GLS
result and confirmation; stale sessions cannot accept a worker result.
Archive the explicit selected geometry and comparison evidence, not
just the original seed. The final annular holdout is not independently
validated after geometry selection from the same images. Report this
limitation. A failed comparison leaves the explicit supplied geometry
available only through a fresh confirmation. No adoption, FITS writes,
network, or change to the existing photometry.


### Implemented geometry comparison increment

The launch dialog now has a Geometry comparison page. Once masks are
explicitly reviewed, Configure and compare geometry opens a separate
settings dialog. All numeric fields are initially empty. It requires
inner/outer circular sky-region radii about the project anchor, held-out
sector PA/full width, native block side, buffer in tiles, minimum usable
fraction, per-band block intensity scales, lower/upper midpoint vectors,
maximum endpoint differences, regularization scales and a function
evaluation budget. Geometry vectors are east, north (arcsec), q, PA
(degrees). The fixed seed is the supplied inner ellipse. The transition
and profile initial/bound triples come from the previously reviewed
launch settings. The entire parameter box must pass the existing
conservative nesting certificate.

The adapter constructs a native region and complete tile split from WCS
and the predeclared sector, not from image intensities. Held-out tiles
lie entirely in the angular sector, training tiles entirely outside it;
the requested chessboard buffer is excluded. The existing solver then
applies common valid support and minimum block fraction. Its PSF,
finite-footprint, rank and convergence behavior is unchanged. The
500000-pixel comparison limit is retained and the adapter never crops
automatically. Evaluation runs in the existing worker.

The comparison page shows the three conditional training and held-out
scores, regularization penalty, per-band holdout MAE, convergence,
boundary status, penalized Jacobian rank and fitted ellipse endpoints.
Only successful interior candidates of full penalized Jacobian rank
can be selected; this rank does not establish unregularized
identifiability. No winner is automatically selected. The supplied
geometry remains an alternative requiring explicit confirmation.
Switching candidates invalidates the prior GLS result and clears the
confirmation. Repreparation clears the comparison. The actual selected
geometry appears in the fit summary and archive review.

For an optimized candidate, fit.json stores its selected geometry, all
three candidate summaries, explicit comparison settings, solver
configuration, input identities, common mask, region/split and
observed-block-mean digests, and eligible block counts. It does not
serialize the full comparison prediction arrays or resume an optimizer.
If the supplied hypothesis is chosen instead, only that geometry and
the original launch settings are archived. The annular holdout is not
independent of geometry selection on the same image. Geometry uncertainty
is not propagated through the conditional covariance. Do not interpret
the weighted block scores as calibrated chi-square or select a physical
model merely by their ordering.

Tests extend the actual synthetic native workflow to evaluate three
hypotheses, select the fixed candidate and export the joint GLS result,
and check stale settings rejection. Separate Qt presentation fixtures
exercise blocked/boundary/rank-deficient candidates, explicit confirmation,
selection changes and narrow windows. Two offline screenshot scenarios
are added for comparison results using synthetic presentation values,
not observations. Current-head tests and visual evidence are not yet
confirmed. No actual NGC2146sat run, science acceptance, FITS writes,
compact-source refit, checkpoint/resume, or calibration of geometry
and noise has been performed in this increment.


## Archived real-ring replay and original-file preflight

The historical NGC2146sat core26 compact-refit L15_A50 case was
independently recalculated from the archived 20 signed g/r ring fluxes,
20x20 conditional covariance and two 10x3001 PSF operators in
NGC2146sat_outer_control_template.npz. The actual template member
SHA-256 is 8ce18207e5c9adc9ffc4e31070c07e946708767d88c556feae4eb502d4caa355.
The 50 arcsec covariance exactly matches both core-mask-gls.zip and
outer-source-gls.zip; the 45 arcsec covariance in the latter is exactly
the appropriate submatrix. CSV conversion differences are at most
3.56e-15 nMgy, not physically meaningful. No raw FITS was accessible
for this independent calculation. The independent SciPy calculation
used the current equations and all-log parameter convention, but
did not import the full installed repository.

Results (historical versus independent):
- fit 45 arcsec: chi2 46.73788875264811 vs 46.737888752415685, dof 10;
- fit 50 arcsec: chi2 65.35565472990302 vs 65.35565472979012, dof 12;
- conditional 45->50 holdout: chi2 18.76479051, residual
  g=3.63703817, r=1.46130443 nMgy, sigma=0.84137343,1.37147973 nMgy;
- max model ring discrepancy 5.887e-6 nMgy (45 arcsec), 2.264e-6
  nMgy (50 arcsec). The fit remains inadequate under this assumed C.

scripts/replay_ngc2146sat_annular.py now additionally verifies the
independent outer-source archive, reports the training fit, and can
verify original byte SHA-256 for IMAGE/INVVAR/NEXP in g/r, common
MASKBITS and Tractor from the historical single brick. Missing or
changed originals are reported separately with nonzero exit status.
Example: run the script with --template-archive full_brick_controls_script.zip
--reference-archive core-mask-gls.zip --holdout-archive core-publication-qa.zip
--source-check-archive outer-source-gls.zip --data-root <project-data-root>
--output <new JSON path>. All files must be explicitly local. No downloads,
original edits or automatic adoption. The repository script calls the
installed fit_conditional_gls and conditional_holdout functions and has
not yet been run in the user's local checkout.

This is a necessary numerical parity gate, NOT full real-FITS
validation. The newly implemented additive coherent-block/IVAR
covariance, independent sky/halo model, source mask policy, geometry
candidate and common support must each be compared at the input
level in a subsequent native replay. Do not force new results to
match the historical conditional fit by silently adjusting thresholds,
fixing covariance or replacing actual observations. No science value
was adopted and no new directories or branches were created.


## Real-FITS pixel replay (next gate)

User-provided local PowerShell output for 2581caf confirms the installed
package archived-ring replay and all eight original file hashes:
full chi2=65.35565472976897 (12 dof), training chi2=46.73788875242486
(10 dof), holdout chi2=18.76479062766031, maximum predicted-ring
difference=1.8174003990623078e-6 nMgy. This is not a raw FITS replay.

A separate frozen pixel reference was reconstructed by executing the
historical compact-halo preparation prefix and using the archived
core26 calibration amplitude, exact native PSF kernels, sky plane,
compact-source raster, and the old ring labels. Its footprint agrees
pixel-for-pixel with the archived outer-control template at full-brick
offset (2914,1221), counts [643,1913,3099,4448,5925,7533,9287,11143,12358,13578].
Reconstructed signed ring sums agree to 1.07e-13 (g), 1.50e-13 (r)
nMgy. Independent adjoint reconstruction using the current linear
interpolation equation agrees to 9.88e-12 and 8.97e-12 in the operator
entries. No original FITS were available in the reconstruction environment.

External reference: NGC2146sat_pixel_reference_v2.zip,
SHA-256 e144206185160f66955836ba8995df9dcb24014a521258f6fa3e56d1e9f33226.
This is a diagnostic evidence bundle, not a committed binary or adopted
science. The archive contains the historical window [2408,463,3600,1848],
WCS header, raw image/IVAR arrays, exact support, old radius map and
frozen correction rasters, PSF and old C. CRC and array counts verified.

scripts/replay_ngc2146sat_pixels.py reads local original files only,
checks the original full-byte hashes, reconstructs the native window
and compares image/IVAR arrays and WCS. It recomputes frozen-support
fluxes and operators before using the historical C for GLS. Then it
measures the current spherical-offset geometry on frozen corrections
and reports changed ring assignments. Historical covariance is never
applied to changed support. The new independent sky/halo attempt uses
the frozen compact-source model, historical pre-core support and
common historical sky-only veto, no nominal galaxy subtraction,
circular 90 arcsec galaxy guard (different from historical elliptical
guard), core 26, cutoffs g70/r100, pivot30, far star guard130 arcsec,
16-pixel blocks, min usable fraction .7, southern PA180 full width60
and buffer10 degrees. These are declared diagnostic hypotheses, not
calibrated or universally recommended parameters. The new C is
attempted with 15 arcsec correlation length, mix .5, at least 12
matched controls, clip sigma3. A failed gate is recorded in a new JSON
with all completed earlier stages; no automatic fallback or threshold
relaxation. It does not regenerate catalogue masks or refit compact
sources/geometry and does not calibrate noise. No local astropy or
original FITS was available for executing the new complete script;
local user execution is required. The previous intermittent Windows
GUI abort remains unresolved; the pixel script does not launch Qt.

Run with --reference <pixel reference ZIP> --data-root <local project>
--output <new JSON path>. Preserve the external reference unchanged.
Do not rerun the archival ring script. No new branch or directory.


### Completed local native pixel replay, 67edf94

User's actual local report pixel-replay-v2.json (SHA-256
3893236d66ddc16822b4863dd7235efb27563cba19ae6399c66382445b89cc2a)
reports complete=true. The previous MASKBITS loading failure was fixed
by using the existing optical science-HDU selection (HDU1, not WISE).
All eight original file hashes match. IMAGE/IVAR arrays exactly match
the archived cutout; WCS maximum sampled separation 1.536e-10 arcsec.
Hard validity differs at zero pixels per band, with 69927 historical
ring pixels (NEXP=1 in both bands).

Frozen historical pixel closure: max absolute ring differences
1.066e-13 g and 1.492e-13 r nMgy; operator entry differences
9.877e-12 and 8.967e-12; GLS chi2=65.35565472977484 (12 dof).
Current WCS geometry with the same frozen corrections removes 2,
adds 3 and reassigns 14 pixels; maximum absolute ring changes
0.012833 g and 0.018371 r nMgy. Current and newly corrected records
have identical ring support digests and formal variances. Coverage
at 50 arcsec: cumulative .947547, last ring .890601, minimum last
ring sector .516700 (in-frame only).

Independent sky/halo fit succeeds, with far training blocks 915 in
both bands, near training 26 g and 205 r, near holdout 63 g and 145 r,
and 196 matched far controls. New halo amplitudes at 30 arcsec:
.004325118209137865 and .0016816199950027656 nMgy/pixel.
Historical frozen halo amplitudes independently recovered by
projection of archived correction rasters on the historical p=0
compact template: .0041523373358510135 and .003165055612309307,
respectively. Changes +4.161% and -46.869%; these are not statistical
significances. Sky and halo fitting settings differ, and the
experiment does not isolate individual causes of the amplitude change.

Signed observed-support sums (g,r) to 50 arcsec:
historical (204.248564,321.529310) nMgy;
current WCS, frozen corrections (204.240335,321.526551);
current WCS, new corrections (196.629208,345.528817).
At identical current support, corrections change cumulative flux
by -3.727% and +7.465%; last ring -9.265% and +17.700%.
No change to compact sources. No missing-pixel reconstruction.

New C is exactly symmetric in the saved report, positive definite
(min eigenvalue .0189405 nMgy^2, condition number 2852.3);
196 matched control blocks, robust intensity scales
(.000418235,.000602926) nMgy/pixel, interband correlation .219376.
Coherent scales (.000363008,.000477196), correlation .319346.
These are conditional model statistics, not empirical calibration.
The 45--50 arcsec marginal ring sigmas increase from (1.7204,2.8794)
to (2.2750,3.4093) nMgy; conditional holdout sigmas are different
quantities.

New GLS at 45 and 50 arcsec: chi2/dof 43.32428155/10 and
59.27065323/12, successful interior solutions. Conditional holdout
chi2=16.15346953, residuals (3.47355062,1.78848222), predictive
sigmas (.87724503,1.32950668) nMgy. The excess persists in g;
the changed C and corrections prevent a likelihood comparison
against the historical chi2 alone. No confirmed second component.

New 50 arcsec untruncated model totals (224.340841,392.586312)
nMgy, half-light semimajor radii (27.741888,28.118783) arcsec,
indices (.566595,.532902). Using the same historical extinction
corrections (Ag=.30534089167416095, Ar=.20568233679980039) gives
g0=16.317388, r0=15.809480, color=.507908, compared with historical
core26 compact refit (16.232309,15.918316,.313993).
These model magnitudes are diagnostic only, not an uncertainty
budget, direct complete-aperture photometry or adopted science.

Priority is now isolation of sky/halo sensitivity at fixed support
and covariance assessment, not further geometry tuning. The
historical elliptical guard/nominal galaxy handling and new circular
guard/sector holdout are confounded; compare predeclared changes
one at a time and use held-out controls. No need to repeat the
successful pixel closure. Native mask/PSF reconstruction from
scratch, independent injection recovery, empirical covariance and
geometry uncertainty calibration, and the unresolved Windows GUI
failure remain separate gates. No numerical algorithm modified in
this record.


## Archived pixel halo attribution: right brick edge

Executed an object-specific offline comparison on the frozen pixel
reference and original historical preparation scripts. All historical
amplitudes and observed-support flux sums were reproduced (g .00415233733585,
r .00316505561231 nMgy/pixel at 30 arcsec). The following bridge uses
the historical tangent-plane radii/linear plane basis, not another
full spherical WCS run. Photometric support, compact-source rasters,
PSFs and halo family are held fixed. No new covariance is inferred.
The approximate new endpoint recovers the actual local 915 far and
26/205 near training counts, and amplitudes .00432516694/.00168164258
versus actual .00432511821/.00168162000 (relative differences 1.13e-5
and 1.34e-5). The original local report remains authoritative.

Sequential bridge amplitudes in 1e-3 nMgy/pixel (g,r):
historical (4.152337,3.165056); no nominal galaxy subtraction
(4.154796,3.165452); current Huber IRLS (4.154796,3.165452);
strict near cutoff (4.158897,3.165561); southern held sector
(3.947012,3.372177); circular guard (4.566946,3.382696);
tapered ray policy (4.609674,3.536359); remove historical 25 arcsec
right-edge guard (4.406963,1.928800); apply sky-safe pixel veto
with whole-block far safe gate (4.348998,1.600481); remove whole-block
safe gate (4.325167,1.681643). Order-dependent attribution, not an
additive variance decomposition. At historical support, nominal
galaxy subtraction changes r amplitude by only .013%, estimator
change is negligible.

Direct one-factor comparison using current approximate policy:
restore only historical x < width - 25 arcsec / pixel_scale exclusion
in the background fit (right native brick edge, not cutout borders
generally). Far training counts 915 -> 726, near counts remain
26/205. Halo amplitudes g .004325167 -> .004481, r .001681643 ->
.003329. Flux on fixed historical observed support to 50 arcsec:
g 196.637357 -> 197.933527, r 345.530982 -> 321.136401 nMgy.
Historical r =321.529310 (difference -.122%). Extinction-corrected
observed-support color .512394 -> .425767; historical .392995.
Not total/extrapolated magnitudes.

Matched six angular folds (PA 0,60,...300, width60, buffer10), no
shared training/held-out tiles within a fold. Evaluate same block
means, not fitted values from differing masks. On current common
far interior blocks (996 held-out block occurrences), RMSE
g .000439 -> .000437, r .000847 -> .000814 nMgy/pixel with
25 arcsec exclusion. Near current controls (101 g/385 r occurrences)
g .000410 -> .000409, r .000819 -> .000807. In 193 held-out far
edge blocks (two folds), unguarded RMSE g .019230, r .025686,
about 44 and 30 times far interior RMSE. The edge-guarded fit
does not model the excluded edge: RMSE there .019236/.025735.
For the shared historical/current strict evaluation support
(809 far, 65 g /296 r near), r far RMSE .000845 -> .000806
and near .000855 -> .000838; historical .000806/.000842.
No physical cause of edge structure established; RMSE is sensitive
to outliers; not independent exposures or calibrated probabilities.

Evidence bundle NGC2146sat_halo_edge_attribution.zip SHA-256
6db51a98954e1658d7a8c0c9f1c890a846595ada53f17969d3913f4543e06c55
contains executable comparison script (requires prior historical
dependencies), bridge and per-fold CSVs, summary and manifest.
No need for another historical replay. Next native change should
support an explicit source-grid-bound sky/halo exclusion layer
for verified native-brick edge regions, not a universal 25 arcsec
default or a photometric mask. Verify the current native guarded
fit and newly rebuilt covariance, with independent held-out
control/recovery evidence. The previous native C cannot be used
as the corrected fit covariance. No geometry retuning, original
FITS modification, science adoption or new numerical implementation
in this attribution increment.


## Native background exclusion implementation

SceneState now supports BACKGROUND_EXCLUDE, separate from hard and
photometric contamination masks. Explicit SKY_FIT and SKY_HOLDOUT
operations exclude these pixels; PHOTOMETRY and GEOMETRY do not.
The independent native sky/halo block estimator rejects an entire
complete tile when any pixel intersects a BACKGROUND_EXCLUDE layer,
regardless of usable-pixel fraction. This applies to both training
roles and both holdout/control roles. Existing TARGET_PROTECT semantics
are unchanged. The resulting fit retains mask digests, source/reason,
pixel counts, whole-block policy and number of intersecting complete
tiles (including tiles that might already fail other gates).
Correction provenance and the native workflow report retain these
facts; the covariance uses the refitted corrections and exact accepted
block list. No old covariance may be transplanted to new records.

native_background_edge_layer takes a validated NativeBandFrame, explicit
full raster shape, verified integer window and four pixel margins.
It constructs the mask in full native pixel coordinates, not distance
to a cutout border. Right/top convention is the historical nx/ny
coordinate boundary. Caller is responsible for verifying full-shape
and window WCS identity; no default margin or implicit edge inference.
A generic background exclusion may also be constructed explicitly
as a same-grid MaskLayer. No new interactive editor for these layers
has been implemented in this increment.

For NGC2146sat run the existing pixel replay with the explicit
--background-right-edge-arcsec 25 and a new output filename. It
verifies the original FITS and reference once again, uses the actual
right brick edge at full x=3600, converts width using the verified
historical .262 arcsec pixel scale, and keeps every other hypothesis
unchanged. It asserts exact common validity before/after adding
the layer, and exact ring indices and formal variance against the
frozen-correction current-WCS measurements. A new conditional C and
GLS are calculated, never reused from the unguarded report.
Historical closure stages are retained as regression gates in the
same script; no separate replay is needed. The unguarded report is
the comparison baseline, not an input to the covariance.

The synthetic native workflow test now checks actual edge versus
arbitrary cutout border, layer serialization, SKY_FIT/HOLDOUT and
photometry semantics, rejection of whole crossing blocks, same ring
support/IVAR and new covariance; the old C is rejected on new records.
Exact-head CI and the guarded actual-FITS report are not yet confirmed.
The chosen 25 arcsec exclusion is object-specific and is not a
universal policy or statistically calibrated optimum. Empirical
covariance calibration, matched guarded/unguarded cross-validation
on original FITS, pixel recovery and final uncertainties remain
separate gates.


### Completed guarded native replay at 03cb606

Actual user report pixel-replay-edge25.json SHA-256
b13e4e9e3f4f3710abe8aa23a083a9025546d53f7d96917f675001c86df2136b
has complete=true. Original byte identities and frozen pixel closure
are unchanged. Explicit right-edge width 25 arcsec corresponds to
95.419847 native pixels; the layer contains 131575 pixels and
intersects 516 complete tiles (not all otherwise eligible).
Far training 915 -> 726; near training 26/205, near holdout 63/145,
and matched far controls 196 unchanged. Common ring support and
formal variances are exactly unchanged (69928 current pixels).
Halo amplitudes g=.004481279848153232 and r=.003328684811270945,
near holdout RMSE .000421721110471758 and .000790321389751353
nMgy/pixel. Guarded r RMSE drops 6.59% relative to unguarded.
The edge attribution is confirmed at fixed settings on the original
FITS, but no universal width or physical origin of edge structure
is established.

Observed-support sums at 50 arcsec g=197.92530947586005,
r=321.13389465817306 nMgy; differences relative to unguarded
+0.65916% and -7.06017%, relative to frozen current-WCS corrections
-3.09196% and -.12212%. Extinction-corrected observed-support
magnitudes (using historical Ag/Ar) 16.45340578,16.02760230,
color .42580348. By linear delta method with the new conditional
20x20 covariance and summing all ten rings per band, aperture
flux covariance [[184.22152973,67.79485089],[67.79485089,489.44691440]]
nMgy^2. Conditional magnitude sigmas .07445488/.07479817 and
color sigma .09286326 mag (unguarded .08243968).
These are observed-support conditional errors only, not calibrated
total magnitudes or complete uncertainty budgets. No extinction or
zero-point uncertainty is included in these sigmas.

New C symmetric, positive definite; min eigenvalue .0208553156,
condition number 3203.42334. Robust control scales .000455142,
.000633581, correlation .252643247; coherent scales .000404979,
.000515385, correlation .349053711. Conditional holdout 45->50:
residuals (3.660777384,1.900163266) nMgy, sigmas
(.94332391,1.36800440), chi2=15.479461045, marginal standardized
residuals 3.88072/1.38900. Full fits 45/50: chi2=38.747432715/10
and 54.043098886/12; both interior. Lower chi2 across changed
covariances is not a likelihood comparison. The g excess persists
under the guarded model; no calibrated significance or second
component is established.

50 arcsec model extrapolations: total (223.341007586,344.402611669)
nMgy, half-light semimajor radii (27.62421277,26.50418338) arcsec,
indices (.565335570,.507844452), extinction-corrected magnitudes
(16.32223793,15.95165157), color .37058636. Fits limited to 45
arcsec give model color .40980586. Uncertainty in extrapolated
totals not available from the replay JSON alone; do not use the
observed-aperture errors as their uncertainties. Guarded model is
a preferred diagnostic working hypothesis only, not adopted science.

Exact 03cb606 CI: Survey Explorer tests run 46165890974 succeeded
in all six jobs (science core on Windows/Linux Python 3.10/3.12,
wheel and GUI import). UI run 46165891000 failed in Offline GUI
smoke tests with Windows heap-corruption exception 0xc0000374
while the worker was in ellipse_seed._outer_boundary/add_edge.
This does not identify the cause of memory corruption. The native
CLI replay succeeded separately. No numerical change in this record.
Next gate: assess spatial noise model with matched held-out controls
and differential pixel recovery on a fixed guarded support; do not
repeat historical closure as a standalone task or infer empirical
coverage from the existing conditional matrix.


## Guarded archived-pixel noise stress and differential recovery

Executed two separate object-specific scripts on the verified frozen
pixel reference (same hash as above), with historical tangent-plane
coordinates, fixed historical masks and 25 arcsec right-edge block
exclusion. These are approximate archive-domain experiments, not a
second local native FITS run. No numerical package code changed.

Far-sky three-way validation: 1028 eligible matched far tiles, six
evaluation sectors at PA=0,60,...300 with full width 60 degrees and
opposite calibration sectors; both excluded from robust sky training
with 10 degree buffers. Within each fold train/calibration/evaluation
are disjoint. Across folds training sets overlap; 996 evaluated tile
locations are unique, spatially correlated, not independent exposures.
Noise amplitudes and clipped cross-band correlation estimated only from
calibration residuals; median formal mean variance subtracted as in
the current additive noise hypothesis. The fixed kernel length=15
arcsec and mix=.5 are never optimized on evaluation residuals. The
conditional evaluation covariance includes linearized Huber plane
influence and training/evaluation correlations. It does not propagate
uncertainty of estimated noise parameters. Evaluate equal-weight
means of complete nonoverlapping 1x1,2x2,4x4 tile groups within folds,
not galaxy aperture transfers.

At 16x16 pixels (996 groups), standardized RMS g=1.00338,r=1.38198;
empirical fraction within +/-1.96 sigma g=.951807,r=.869478; joint
two-dimensional nominal 95% ellipse coverage .879518. At 32x32
(135 groups), RMS .889258,1.568017, marginal coverage .977778,.837037,
joint .888889. Only six 64x64 groups, inadequate to infer large-scale
coverage. r RMS by sector ranges .77575--1.90038, worst PA60; clipped
at +/-3 standardized RMS r=1.28308, robust MAD scale=1.21650.
Spatial differences: ratios observed/predicted summed squared
differences for lag bins (0,5],(5,10],(10,20],(20,40],(40,80] arcsec
g=(1.01937,1.04658,.95788,1.00464,1.07962);
r=(1.35174,1.37355,1.41924,1.47693,1.51141). The pairs share pixels;
these ratios are descriptive, not independent likelihood samples.
The current stationary covariance hypothesis underpredicts r
fluctuations on these controls. Do not multiply target C by an
ad hoc factor from held-out results or claim calibrated intervals.

Separate deterministic differential pixel injections on the guarded
archived data: 3 profile shapes, 2 bands, 2 amplitudes (15/30% of
baseline observed support flux), 12 band-level trials. PSF-convolved
positive profiles were added to the raw-minus-frozen-compact image,
then both robust sky and halo were refitted. Same radius map and
observed ring support, same sky/halo roles and source model, no new
noise. Recovered flux is difference from the uninjected fit.
Approximate baseline matches 726 far and 26/205 near counts, amplitudes
.00448132626/.00332871102. Main-body scales 26.193915/25.243280 and
indices .565336/.507844: fractional observed-support loss to 50
arcsec g=.000105,r=.000035. Extended scale35,n=.8: losses
.009537--.009588 g,.015369--.016094 r. Extended scale50,n=1:
.052219--.053341 g,.084453--.084507 r. Maximum outer 45--50
arcsec ring losses for broadest profile .087526 g,.126299 r.
These are conditional contamination-response biases, not full GLS
parameter recovery, calibrated coverage or proof of an outer
component. Noise realization, mask, compact sources, PSF and
geometry held fixed; no injection covariance refit or total
extrapolation. All twelve trials completed.

Evidence archive NGC2146sat_guarded_noise_recovery.zip SHA-256
bd1b02b7bcc2aaf4ae963f8b022e66cacbc16f15ca7aa413e5774dc402af9071:
two executable scripts, five CSV tables, README and hash manifest.
No new user-side computation necessary for these conclusions.
Next assess spatially varying r covariance using calibration-only
training with separate evaluation, not tuning the existing held-out
sectors. The present controls are not enough for calibrated target
aperture coverage. A subsequent native injection/GLS recovery should
refit covariance and preserve evidence of blocked cases. Retain
guarded reference only as diagnostic; no science adopted.


## Nested spatial covariance comparison on guarded archived pixels

Same verified frozen reference and tangent-plane approximation, same
1028 eligible matched far tiles, same 25 arcsec right edge guard and
fixed spatial kernel length=15 arcsec, mix=.5. Compare three fixed
models: stationary, spatially varying coherent r scale with Gaussian
kernel bandwidth 40 arcsec, or bandwidth 80 arcsec. Local scale uses
calibration-only weighted MAD about the calibration global median,
subtracts weighted-median formal variance, and shrinks the coherent
variance halfway toward the stationary estimate (further shrinkage
for Kish weight ESS below 30). The global coherent interband
correlation is retained; scaling the coherent kernel by positive
per-position factors preserves PSD. Nonpositive local variances block.

Outer PA=0,60,...300, width60, buffer10. Outside each held-out sector
and buffer, two complementary checkerboard allocations of 8x8 tile
macroblocks separate sky fitting and calibration. Each split has
331--487 training and calibration tiles, 54--250 test tiles. Inner
selection uses three macroblock colours within calibration, removing
calibration tiles within two tile spacings of inner validation tiles.
Sky plane fitted on separate training blocks. All 108 inner model
scores (12 splits x 3 inner groups x 3 models) and 36 outer model
comparisons completed. Selection criterion is marginal Gaussian
negative log score in r (lower better), not joint likelihood.
Prediction covariance includes frozen Huber sky influence and
training-evaluation correlations, but not uncertainty in noise
hyperparameters. No target galaxy fit used for selection.

At 16x16 px, 1992 test occurrences (996 unique locations):
stationary RMS g/r=.968458/1.148553, r coverage=.911145,
r negative log score=-5.662515, joint95=.925201.
Local40 r RMS=1.122048, coverage=.918675, score=-5.654022,
joint95=.927209. Local80 r RMS=1.130413, coverage=.916667,
score=-5.665883, joint95=.928715. Inner-selected model chosen
stationary 7/12, local80 4/12, local40 1/12; outer selected
r RMS=1.130000, coverage=.916667, score=-5.655329,
joint95=.928715. At 32x32 px (270 occurrences,135 unique):
stationary r RMS=1.162661, coverage=.925926; local40
1.131795/.918519; local80 1.136910/.925926; nested
1.151847/.925926. Only six unique 64x64 groups.
Local40 beats stationary marginal log score in 4/12 outer
splits, local80 in 6/12. No convincing gain from nonstationarity;
distributed stationary allocation improves markedly relative to
the earlier opposite-sector scheme but changes both sky training
and calibration, so the comparison is not a single-factor
attribution. Nominal r coverage still not achieved. The outer
sectors were inspected in earlier exploratory work and repeated
in complementary splits: no new independent dataset or
independent trials. Do not interpret the small score differences
as significant or claim calibrated target aperture errors.

Evidence NGC2146sat_spatial_noise_nested.zip SHA256
a5e659395523acabc23b83791472c93608325613a03d011c4ecd37ac57f86b08
contains executed script, five CSV tables, README and manifest.
Keep stationary kernel as reference diagnostic, do not introduce
a local scale field by default. Next native protocol should separate
explicitly distributed calibration from sky/halo training and held
out evaluation, propagate the fitted-plane dependence, and assess
transfer to galaxy-sized control apertures. No new native C or GLS
was computed here; no numerical package change or scientific adoption.


## Opt-in native distributed covariance calibration

The stationary additive coherent-tile + independent-IVAR model is
retained. fit_native_independent_sky_halo now accepts an explicit
calibration_macroblock_tiles (integer >=2) and calibration_parity
(0 or 1). With no macroblock setting the legacy sector-control
allocation remains the default. With an explicit setting, complete
far tiles outside the validation sector and its angular buffer are
split by checkerboard parity of native tile macroblocks anchored
to the verified cutout grid. Near halo training and holdout roles
remain unchanged. Calibration uses the selected parity, sky training
the other. Far tiles in the held-out sector are reserved for external
validation, not used to estimate the noise parameters. Roles do not
depend on pixel intensity. Adjacent training and calibration macroblocks
are allowed and may be spatially correlated.

native_scene_block_covariance estimates the same robust stationary
scales/correlation from matched calibration tile footprints. It checks
role consistency and rejects cross-band training/calibration/validation
leakage in distributed mode. validate_far_background projects the
same fitted-plane influence onto matched far validation block means
(selection - X_eval B), propagating both coherent kernel correlations
and independent formal training/validation IVAR. It reports per-band
standardized RMS, mean, fraction within +/-1.96 sigma, per-tile
joint nominal 95% ellipse coverage, and marginal checks of disjoint
complete 2x2 tile means. Calibration residual scatter includes fitted
plane uncertainty, and uncertainty of estimated kernel parameters is
not propagated. No independence, calibrated coverage or target-sized
aperture transfer is claimed. Fit workflow evidence retains the role
policy, matched calibration tile IDs and external validation.

The existing original-FITS replay supports
--background-right-edge-arcsec 25 --calibration-macroblock-tiles 8
--calibration-parity 0. This predeclared diagnostic split uses the
previous PA180/width60/buffer10 validation sector, 16-pixel tiles,
90 arcsec circular galaxy guard, far guard130, core26, cutoffs70/100,
length15 and mix.5; no changes to source corrections, geometry, PSF
or annular support. Macroblock size8 corresponds to 128 pixels,
33.536 arcsec. The report includes calibration/validation counts,
conditional predictive diagnostics and GLS log-parameter covariance
for later propagation. Legacy reports can still be reproduced without
the new flag. No alternative parity is silently substituted if
a gate fails, and no fit is selected by target chi2.

The synthetic native covariance pipeline test now covers both legacy
and distributed modes and deliberately overlapping roles. New exact-head
CI and original-FITS distributed replay have not yet been confirmed.
The original-FITS comparison is a required next gate, not an already
measured improvement. No new GUI editor or galaxy-scale recovery
calibration in this increment, no automatic science adoption.


### Completed native distributed replay at 053169a

User report pixel-replay-distributed.json SHA-256
a27c94ab76f98d0409adb7c17f3c41a77ae22570e5db574f31bf611c0f21e68f
complete=true. All eight original byte identities match, same 69928
current ring pixels, exact common ring indices and formal variance.
Macroblock parity0, size8 tiles, PA180 width60 buffer10, fixed
edge25. Far sky training 335, calibration391, validation196 matched
tiles; near train 26/205 and near holdout63/145 g/r. Halo amplitudes
.004227596339833753/.003653858710900693; holdout RMSE
.0004193905439953714/.000800383350901415 nMgy/pixel.
Control robust scales .0004177064974873191/.00067864903811444,
correlation .17221656062893054; coherent scales
.00036035810181453/.00056828328236626, correlation .2383922922.
Native ring covariance is positive definite (min eig .01906000873
nMgy^2, condition number 5219.4872).

Single external sector standardized RMS g/r 1.0184399/1.0086185,
mean .1638913/.4191530, marginal 95% nominal coverage .9336735
in both bands, joint .9285714. Centered standardized scatter
1.0051664/.9173996. Positive mean residuals .00008113854/
.00033067572 nMgy/pixel; r residual mean is non-negligible.
25 complete 2x2 groups: RMS .9178459/.8370468; marginal coverage
.92/.96. One previously explored sector, not independent exposures
or aperture-scale calibration; no claim of uniform improvement
across sectors. No noise-parameter uncertainty propagated.

Observed-support fluxes 197.58851424/316.82392594 nMgy, conditional
summed C [[152.95396125,49.60842373],[49.60842373,747.50944258]]
nMgy^2. Using historical Ag=.30534089167416095 and
Ar=.20568233679980039, observed magnitudes 16.45525487/16.04227274,
color .41298213; conditional sigmas .06795838/.09369463/.10737174.
Full GLS chi2=40.6446008336/10 (45 arcsec), 57.0665503755/12
(50 arcsec), both interior. Conditional holdout chi2=16.6799159983,
residuals 3.5718427202/1.7635863919 nMgy, marginal standardized
residuals 4.02219658/1.21655703. Persistent g excess does not
establish a calibrated detection of a second component.

Independently propagated the saved 6x6 log-parameter covariance by
central finite differences (step 1e-5), fixed nested-ellipse geometry
and pixel area .262^2, integrating d(pi*q*a^2)/da with analytic outer
tail and root solving the true model half-light radius. Independently
integrated totals and half-light radii agree with the report to
floating-point precision. For 50 arcsec fit, total fluxes
224.9666943741/328.1523659931 nMgy; magnitude/color values
16.31436354/16.00412881/.31023473; conditional sigmas
.10136236/.12154524/.14772545 mag; mag covariance
[[.01027433,.00161238],[.00161238,.01477325]] mag^2.
Half-light semimajor radii 27.80159416/25.91282149 arcsec,
sigmas 1.46257498/1.34785259; indices .56683642/.49646353,
sigmas .03513845/.03272178. Fit to 45 arcsec gives
g/r/color 16.38033931/16.02017396/.36016536 and conditional
sigmas .09752303/.12135073/.14432753; radii
26.52732848/25.66147809 with sigmas 1.32014078/1.31529495.
Assuming the historical provisional independent ZP .02 mag per band
and shared sigma_EBV=.009500338882207872 with coefficients
3.214/2.165, the 50 arcsec model conditional-plus-assumed-calibration
sigmas are .10773421/.12488514/.15073861 mag. These are not a
complete error budget: no calibrated covariance, mask/geometry/PSF
uncertainty, alternative profiles or sky/halo-family uncertainty
included. Do not average the two sky allocations as independent
measurements or select by galaxy chi2.

Exact 053169a CI: Survey Explorer tests 46166967138 all six jobs
success; Windows offline Qt baseline 46166967159 success.
Earlier intermittent Windows heap corruption is not proven fixed
by one successful run; screenshots not independently inspected.
Next use the fixed distributed and guarded diagnostic configuration
for native differential injection with full sky/halo, covariance and
GLS refits, and separately assess aperture-scale control transfer.
Do not repeat historical closure alone. No numerical code changes
or adopted science in this record.


### Native differential injection suite completed at f4b3f8a

User report pixel-injection-distributed.json SHA256
c442967211a56ca76637bc42190389b290ee0cc5e03a660f1a1cf934cc906a14
complete=true; baseline_complete=true; baseline report SHA256
a27c94ab76f98d0409adb7c17f3c41a77ae22570e5db574f31bf611c0f21e68f.
Eight original file identities match, all 12 trials and 24 GLS fits
completed. Independently checked signed ring response arithmetic,
model total differences, positive definiteness of all flux and
parameter covariance matrices, and exactly zero measured ring
response in the non-injected band. The smallest eigenvalue of C
ranges .01899943--.01947401 nMgy^2. Relative Frobenius norm changes
in C are at most 3.203%. These are conditional matrices, not
a demonstrated statistical calibration.

Signed bias percentages (support flux, 45 arcsec model total,
50 arcsec model total); amplitude relative to baseline measured
support, denominator for model total is intrinsic injected total:

| band | profile | amplitude | support bias % | model45 bias % | model50 bias % |
|---|---|---:|---:|---:|---:|
| g | main | .15 | -.014850 | -.622345 | -.026389 |
| g | main | .30 | -.014850 | -.557175 | -.025049 |
| g | extended | .15 | -.993043 | -16.3248 | -1.59758 |
| g | extended | .30 | -1.00830 | -15.4682 | -2.42898 |
| g | very extended | .15 | -5.48551 | -42.4064 | -26.3847 |
| g | very extended | .30 | -5.43154 | -41.1580 | -26.3522 |
| r | main | .15 | -.001402 | .970993 | -.015402 |
| r | main | .30 | -.001402 | .798656 | -.018422 |
| r | extended | .15 | -1.65253 | -5.01029 | 1.46025 |
| r | extended | .30 | -1.49029 | -5.53803 | .402263 |
| r | very extended | .15 | -8.25653 | -34.0984 | -27.5787 |
| r | very extended | .30 | -8.53488 | -34.1939 | -27.7033 |

At 30% very-extended injection the 45--50 arcsec ring loses
8.864%/12.633% g/r of the injected ring flux and the fitted
stellar halo amplitude increases 4.469%/7.978%. The 50 arcsec
fit misses 34.287/57.814 nMgy of the injected intrinsic total.
Relative to baseline model total plus injected truth, these
correspond to +.1103/+.1237 mag in the hypothetical combined
galaxy, not a measured correction to the original galaxy.
The non-injected band total can change through joint GLS despite
identical measured ring flux; maximum absolute 50 arcsec change
5.896 nMgy (r after g injection). Conditional g outer-ring
standardized residuals remain approximately 3.99--4.32 across
the 12 trials. Main-body recovery therefore does not establish
adequacy of the single-Sersic family for the real galaxy.
The very-extended finite convolved raster contains about 98.58%
of intrinsic model total; in-support truth is exact on raster.
Do not infer a real extended component or convert the injection
bias range to a calibrated error bar. Fixed geometry, compact
sources, PSF, masks, no new photon noise, same underlying coadd;
upstream loss of light is untested.

Exact f4b3f8a CI: Survey Explorer tests 46200178397 success;
UI baseline offline Qt 46200178393 success. Screenshots not
independently inspected.

### Next gate: aperture-scale background transfer

From the 196 saved matched far-validation tile positions at
16 px, the bounding box spans 656 x 224 pixels (171.872 x
58.688 arcsec). The total geometric area 50,176 px is smaller
than the 69,928 pixel target support. Only 11 overlapping complete
4x4 tile squares exist (16.768 arcsec side); no complete 5x5
square. These are geometric upper bounds, not independent samples.
The present validation sector cannot support a translated full
target footprint. Further aggregation of the same saved residuals
alone cannot establish 100 arcsec aperture-scale coverage. The
report also lacks the full predictive validation covariance, so
summing its marginal variances as independent is invalid.

Next predeclare a spatially distributed set of translated
target-shaped control apertures, initially on the same original
brick, widening the window only with a verified WCS, per-band
native validity and reviewed source masks for the new area.
Select placements using coverage and geometry, not measured
residuals. For each fold exclude evaluation footprints (plus
a declared buffer) from both sky/halo training and noise
calibration, maintain the edge guard, and fit the same conditional
noise hypothesis. Compute signed control fluxes on matched
native support and the projected full cross-band covariance
including the fitted-plane influence. Compare nested scales
(e.g. 10,20,30,40,50 arcsec) and report eligible placements,
unique spatial support, overlap, standardized mean/RMS and
predictive covariance. Keep geometry/coverage mismatches explicit.
Overlapping placements and folds are dependent. If full-scale
placements are insufficient, return a blocked large-scale gate
rather than assuming coverage. No adoption or error inflation
based solely on the galaxy's chi2. This protocol is a proposed
next experiment, not implemented or executed in this documentation
increment.


### Reviewed-window aperture transfer completed with a blocked full-scale gate

User report pixel-aperture-transfer.json SHA256
92843d8234a399bfefb7f1f017a7bfa961e59fb9d7787347148308c163713738.
All original file identities match; stages A/B PASS, C/D/E
MEASURED, F/G CONDITIONAL; distributed baseline verified.
Stage I completed its enumeration, with full_scale_gate
INSUFFICIENT_FULL_SCALE_CONTROLS and complete=false. This is
a scientific eligibility blocker, not an exception.
Exact ebdbd90 CI: Survey Explorer tests 46202019970 success,
UI baseline 46202019973 success (screenshots not reviewed here).

| radius arcsec | target pixels | grid candidates | successful folds |
|---|---:|---:|---:|
| 10 | 2556 | 60 | 3 |
| 20 | 10104 | 1 | 1 |
| 30 | 23560 | 0 | 0 |
| 40 | 43989 | 0 | 0 |
| 50 | 69928 | 0 | 0 |

Independent report-level recomputation: signed cumulative sums
and A C A^T agree to floating-point precision; all four ring
covariances strictly positive definite (minimum eigenvalues
.0162820--.0177380 nMgy^2). No claim of new FITS execution here.
Full-radius cumulative standardized residual pairs:
10 arcsec (-.148635,-.091265), (.186496,.492067),
(-.905752,.463657); 20 arcsec (.448394,.176759).
The 10 arcsec folds retain identical sky training and noise
calibration counts (335/391), reducing only external validation.
20 arcsec fold leaves 300/354; conditional C recalculated.
Within-scale measured support 7321 and 9711 pixels respectively.
All final cumulative residuals are inside one conditional sigma,
but these four folds are not independent and cannot establish
coverage, infer an error inflation/deflation factor, or validate
the halo-region target transfer.

Reopened historical full-brick-controls.zip nested in
Desidera_Continuation_20261129.zip (archive SHA256
2153ed9c0b5b3a2255e8e05d356d5080ee518f43d92a8e6472b765d6aa879e84).
Its manifest original FITS/Tractor hashes match the current
report. Recomputed candidate counts directly from candidates.csv:
900 grid positions per policy, source_clean retains >=80/90/95/100%
of every ring at 5/0/0/0 positions, bright_only 198/145/134/89.
Best source_clean minimum ring retention .886308464 at native
center (1630,1918), then .840103577 at (2398,3070).
Historical source_clean 80% selection has two disjoint controls;
bright_only controls exhibit extreme residual/model deviations.
Different historical geometry/support, sky modes and sampling
(step 96 vs 32 pixels), so not a replacement for current test.
No proof that all finer-grid placements are infeasible.

Next: retrieve original historical full_brick_controls_script.zip
(SHA256 8df0e70408fd00412bab32f6812b8cfdf89d8499116a9a8e19810adea9beb7e8;
distinct from output full-brick-controls.zip), inspect its full
brick source mask and exact NEXP/IVAR policy. Reuse reviewed mask
construction, verify original hashes/WCS and inventory candidate
positions on denser fixed grid with current translated support,
without selecting on residuals. Do not weaken source masks to
force eligibility. If insufficient, record the limitation and
consider separately justified additional coverage or explicitly
different support diagnostics. Keep all results conditional;
no science adoption. This documentation increment implements
no new numerical experiment.


### Full-brick catalogue inventory (32-pixel grid)

Verified report pixel-full-brick-inventory.json SHA256
7af9b969678456331c303ccdb7c6a946a161d6d4dd58c35b78628f37148b5d06.
Original file identities match, baseline closure succeeds, stage J
MEASURED, complete=true means screening completed, not calibration.
10404 grid positions, 8161 pass geometric guards, 54/4/1/1/0
meet every-ring retention >=80/85/88/89/90%. All 54 >=80% pass
normalized IVAR ratios 0.5--2. Best origin (1456,1776) retains
64749/69928 pixels, minimum 6743/7533=.895128103 in 25--30 arcsec
ring (37 more needed to reach 90%). Other nine rings meet 90%.
Source-clean mask 5430784 pixels, matched native NEXP/quality mask
7627799, combined eligible sky 3047309. Tractor 4103 rows,
maximum WCS discrepancy .090811 pixel.
Recomputed all counts/ratios from saved rows; no FITS reexecution.
CI on 5d39d70 both workflows success.
The historical source radius formula was checked against the original
archive; screening is not a visual source-mask review.
Do not lower the 90% criterion. Since the grid is discrete, perform
a separate exhaustive integer-translation screen with identical
masks, template, edge/guard and IVAR policy, and verify coarse counts.
FFT integer closure and direct checks of all eligible candidates
are required. No independent controls or flux are implied by counts.
No new scientific adoption, and no adjacent brick download.


### Exhaustive integer translations: one spatial control region

Report pixel-full-brick-exhaustive.json SHA256
627f43f83c027c38c6d38ae0c10916ba5c563aca0f4c627f459d330dae5ab093.
Compared with the saved 32-pixel report: all top-level fields and
stages A--G identical, and stage J identical after removing only
integer_translation_inventory. All eight original inputs MATCH.
Integer-grid positions 10555857, geometry-eligible 8359092.
Every-ring coverage >=80/85/88/89/90/95/100%:
56308/4796/604/312/89/0/0. All 89 pass IVAR gate.
FFT maximum integer error 5.820766091346741e-11, coarse count closure true.
Report-level independent recalculation of all 89 retention and IVAR
ratios agrees exactly. No new FITS execution by the reviewer.
Best origin (1463,1766) retains 65100/69928 pixels (.9309575563);
minimum 6838/7533=.9077392805 in the 25--30 arcsec ring.
All 89 origins lie in x=1457..1476, y=1747..1774, hence every
buffered bounding box overlaps and the fixed shortlist contains
only one control. These placements are not independent replicates.
Gate MASK_REVIEW_REQUIRED, not calibration. Even a successful
single aperture measurement cannot close the >=3-fold
exploratory gate or establish galaxy-scale coverage.
CI caa8341 both workflows success (46204888097,46204888105).

Next review: reconstruct original masks and coarse inventory and
compare to verified exhaustive report, verify best support and
formal variance directly, render actual raw g/r FITS at fixed
wide/deep display stretches with catalogue/quality mask and
translated ring support. Review margin 192 native pixels.
No flux or covariance fit in this review-only increment; no
automatic mask approval. If contamination is visible, document
and strengthen masks rather than tuning the position by flux.
If visually acceptable, a single control can be measured as an
explicitly limited transfer test; further independent sky
coverage is needed for larger-sample calibration. Target sky/halo
uncertainty remains separate. No adjacent bricks downloaded.


### Native control mask review: clean aperture not approved

Review JSON SHA256 4d5e4d83483c19db0d01559ac3c0c5d5d1b5e205cda2ce0545f6703824faca49.
All original inputs MATCH; A--G identical to the exhaustive
reference, and J without mask_review equals J of the exhaustive
report without integer_translation_inventory. Counts, IVAR and
normalized ratios exactly match best_position; independent ratio
recalculation agrees. Retained 65100/69928; minimum .907739280499.
Only 58 further lost pixels allowed in 25--30 arcsec ring.
Crop [1271,1574,1987,2266], bbox midpoint ICRS
(96.5730427666055,78.00873275067839).
Support SHA256 9391954fc64dfbf0f2c2d3f2261c87de02b63c634168031610537b992e6d1045.
Original PNG hash recorded as 8d4baefe215ea8ff4bf366e13b9712516a8dbd1500b243d4a133310561953d0b.
Uploaded display PNG 2048x1280 hash 98b7c0f9beb2bfc98bc83b46605deb74ca8301c84e04c591a52e73ae4c8a4745,
not byte-identical; likely upload conversion, not proven.
Visual review of supplied display shows faint horizontal structures
especially in deep g, and nearby bright sources / possible wings.
Nature and amplitude of these structures not quantified. Not
approved as a clean control, not a claim that every one of 89
overlapping translations fails a new quantitative mask.
No control flux measured; no automatic extra masking or
position tuning. Full-brick catalogue inventory complete,
galaxy-scale empirical calibration remains blocked.
CI 9877ae7 both workflows success (46206677067,46206676985).
Stop same-brick search for now; no adjacent data download.
Proceed with conditional structural comparison on verified target
support and unchanged C: free Sersic, fixed n=.5, fixed n=1, and
free Sersic plus nonnegative exponential templates with fixed
Sersic scale radii 35/50/70 arcsec (not e-folding lengths).
Fit separately per band within the joint g/r covariance, 5--45
and 5--50 arcsec training. Same PSF operator, no area fill.
Outer template shape grid is exploratory, not a calibrated
likelihood-ratio test; zero amplitude boundary, weak
identifiability and model extrapolation must be reported.
No science adoption. No model selection from uncalibrated p-values.


### Native structural comparison: profile curvature and decomposition ambiguity

Verified pixel-structural-comparison.json, 166100 bytes, SHA256
ce8d0781166c30dfea3a385cc49989b15ba98cc71d4319790f040e302551013d.
All A--G objects, original preflight, and reference manifest exactly
equal the supplied distributed baseline; baseline file digest
a27c94ab76f98d0409adb7c17f3c41a77ae22570e5db574f31bf611c0f21e68f.
All twelve fits report success, full numerical Jacobian rank and
identical record and covariance identities. Recomputed covariance
digest fa02f8faff2fbb83488539bb2e2937d1fa1b0301c3e2457ca5e96d2b06e95726,
minimum eigenvalue .01906000872920815. Recomputed residual quadratic
forms using the training submatrices agree within 1e-13. This is
a report-level check, not an independent FITS re-fit or proof of
global optimizer convergence. CI 5e92fb7 both workflows success
(46249643543,46249643631).

Model | chi2/dof (5--45) | chi2/dof (5--50)
---|---:|---:
Sersic | 40.64460/10 | 57.06655/12
Gaussian | 41.44288/12 | 60.01703/14
Exponential | 186.63601/12 | 194.28576/14
Sersic + exp 35 | 37.04493/8 | 47.35948/10
Sersic + exp 50 | 33.43578/8 | 40.93799/10
Sersic + exp 70 | 32.67295/8 | 43.44838/10

Five of six two-component fits are boundary solutions, including
both-band n=.35 for +35 at both limits and +50 at 50 arcsec.
The +70 at 45 arcsec has effectively zero g outer amplitude.
Only +70 at 50 arcsec is interior; its positive definite local
parameter covariance is conditional, not a calibrated uncertainty.
No formal predictive holdout for any two-component 45-arcsec fit.
Raw 45--50 residuals g/r (nMgy) for Sersic, Gaussian,
exponential, +35, +50, +70 respectively:
(4.709,6.190), (5.861,4.701), (-8.026,-23.305),
(4.890,8.717), (4.460,.818), (4.559,-2.671).
Thus an improvement in training chi2 does not resolve the g
outer-ring discrepancy. For the three interior single-component
45-arcsec fits conditional predictive chi2=16.6799,18.6219,7.4466.
The last value does not rescue the exponential's poor training
fit; it conditions on the correlated training residuals.
For descriptive comparison only, with fitted parameters frozen,
the conditional noise-only Schur quadratic forms are
17.9309,19.2059,8.1222,12.0290,19.9097,25.3326.
These omit parameter uncertainty and are NOT predictive chi2
or significance estimates for boundary fits.

Outer light fractions g/r (%) at 45 and 50 arcsec, respectively:
+35 (57.934,46.489) -> (60.836,46.913);
+50 (11.934,67.357) -> (74.519,65.660);
+70 (~0,74.847) -> (70.150,65.212).
These are untruncated MODEL fractions, not measured component
fluxes, upper limits or detected stellar envelopes.
At 50 arcsec, untruncated totals g/r nMgy:
Sersic 224.967/328.152; Gaussian 192.869/331.996;
exponential 413.811/751.256 (poor fit);
+35 230.931/330.630; +50 335.670/483.677;
+70 391.503/582.805. The observed-support model sums for
Sersic/+50/+70 are 192.195/294.922, 196.474/304.647,
195.186/309.724 respectively. Similar in-support sums can
imply very different untruncated totals. The +70 observed-support
prediction is only 49.9/53.1 percent of its intrinsic total;
this ratio also includes mask and PSF effects, not solely outer tail.

Actual signed 0--50 arcsec observed-support sums remain
197.58851423597648/316.82392594064214 nMgy.
Using previously frozen extinction Ag=.30534089167416095,
Ar=.20568233679980039, first-order conditional propagation gives
g0=16.45525487 +/- .06795838, r0=16.04227274 +/- .09369463,
(g-r)0=.41298213 +/- .10737174. These are incomplete observed
support, not full aperture totals or adopted photometry.
Free-Sersic 50-arcsec fit yields n=.566836/.496464 and
model half-light radii 27.80159/25.91282 arcsec.
Extrapolated g0/r0/color=16.31436/16.00413/.31023.
Two-component +50, +70 totals yield g0/r0
15.8799/15.5829 and 15.7128/15.3805, respectively.
Do not take the model range as a statistical error or infer
a hidden component from extrapolated model fractions.

Interpretation: on this frozen correction and covariance
hypothesis the profile curvature is near Gaussian rather than
a pure exponential. The extended component is not robustly
identified, despite lower chi2. Core shape, outer template,
and background remain degenerate. No model significance,
upper limit, science adoption or galaxy-scale covariance
calibration established. Stop adding model families on the
same data by default; retain the one-component Sersic as a
working descriptive reference, not an adequate calibrated fit.
Prioritize measured-support photometry and explicit
model-dependent extrapolation, and independently constrain
background/halo before a physical decomposition. No new
numerical experiment or raw data modification in this increment.


## Consolidated photometric audit — 2026-11-29

Decision proposal, not science adoption. The reference is the distributed
native replay with edge25, macroblock8 and parity0. All seven supplied
current reports (baseline, injection, aperture transfer, coarse inventory,
exhaustive inventory, mask review and structural comparison) were reopened.
Stages A--G, original preflight and reference manifest are exactly equal
in every file. Original eight input hashes are reported as matched.
This audit recalculates saved numerical products; it does not rerun FITS.

### Tier 1: observed common-support photometry

Use signed ring fluxes after the explicitly frozen compact-source and
fitted sky/stellar-halo corrections. No filling missing area, no profile
extrapolation. Ring order 0--5,...,45--50 arcsec, band order g then r.
69928 observed pixels out of 73799 rasterized in-frame pixels;
94.75467147% in-frame cumulative coverage, not verified full containment.
Extinction values remain historical comparison calibration
Ag=.30534089167416095, Ar=.20568233679980039.

At a=50 arcsec the sums are 197.58851424/316.82392594 nMgy.
Summed covariance [[152.95396125,49.60842373],[49.60842373,747.50944258]]
nMgy^2, sigma 12.36745573/27.34061891, correlation .14671237.
Magnitude covariance approximately
[[.00461834,.00093417],[.00093417,.00877868]] mag^2.
All magnitude errors are first-order conditional propagation with
the cross-band terms retained. No calibration or model-family
uncertainty is included in this covariance.

a (arcsec) | g0 +/- conditional | r0 +/- conditional | (g-r)0 +/- conditional | in-frame coverage
---|---|---|---|---:
30 | 16.974903 +/- .038285 | 16.535135 +/- .055522 | .439768 +/- .062603 | .969428
35 | 16.785848 +/- .044767 | 16.351697 +/- .064358 | .434152 +/- .072737 | .971059
40 | 16.632182 +/- .052877 | 16.211249 +/- .074808 | .420933 +/- .084944 | .972648
45 | 16.537662 +/- .061243 | 16.111635 +/- .084498 | .426027 +/- .096743 | .962375
50 | 16.455255 +/- .067958 | 16.042273 +/- .093695 | .412982 +/- .107372 | .947547

Ring-mean surface brightness, using nominal native pixel area
(.262 arcsec)^2, observed pixel counts, no area fill, no deprojection:

ring arcsec | pixels | g flux nMgy | r flux nMgy | mu_g,0 | mu_r,0 | ring color
---|---:|---:|---:|---:|---:|---:
0--5 | 643 | 5.27017 | 9.22078 | 24.5021 | 23.9944 | .5077
5--10 | 1913 | 14.94328 | 23.56015 | 24.5543 | 24.1597 | .3947
10--15 | 3099 | 20.94024 | 34.70517 | 24.7118 | 24.2629 | .4489
15--20 | 4449 | 25.44065 | 42.36787 | 24.8930 | 24.4389 | .4541
20--25 | 5923 | 28.74661 | 46.33488 | 25.0711 | 24.6524 | .4186
25--30 | 7533 | 27.09315 | 45.03206 | 25.3964 | 24.9444 | .4520
30--35 | 9289 | 23.28762 | 37.03760 | 25.7883 | 25.3841 | .4041
35--40 | 11140 | 22.15513 | 32.90272 | 26.0397 | 25.7100 | .3297
40--45 | 12360 | 15.26981 | 26.05536 | 26.5566 | 26.0761 | .4805
45--50 | 13579 | 14.44185 | 19.60734 | 26.7193 | 26.4869 | .2323

Last ring conditional flux sigma 2.28730/4.51651 nMgy;
ring color .23233 +/- .28171 mag. It contributes 7.309/6.189
percent of the measured 50-arcsec cumulative flux. Growth curve
has not reached a demonstrated plateau. Cumulative color change
50 minus 30 arcsec = -.026786 +/- .052172 mag conditional,
using the FULL cross-aperture covariance. No established gradient
from this statistic; not a test of every possible radial color trend.

### Tier 2: explicitly model-dependent reference

Free Sersic 5--50 arcsec fit, common support and PSF operator,
first ring excluded from training: g0/r0=16.31436/16.00413,
color .31023, conditional sigma .10136/.12155/.14773.
Model half-light semi-major axes 27.80159 +/- 1.46257,
25.91282 +/- 1.34785 arcsec; n=.56684 +/- .03514,
.49646 +/- .03272. All uncertainties condition on geometry,
PSF, sky/halo hypothesis and C. chi2/dof=57.06655/12;
working descriptive reference, not a calibrated adequate model.
The 5--45 fit gives different totals, and its g holdout residual
is +3.57184 nMgy with conditional sigma .88803.
Pure exponential is disfavored on this conditional metric.
The tested extended templates do not identify a physical component.
Five of six two-component solutions hit bounds; no empirical total
light bound. Do not adopt the full-model magnitude as measured flux.

### Tier 3: systematic limitations and prior experiments

Same ring-index hash in the earlier unguarded and edge25 native
replays. Their g0/r0/color are 16.460539/15.948107/.512432 and
16.453406/16.027602/.425803. The distributed reference is
16.455255/16.042273/.412982. Differences are sensitivity to
the background protocol, not independent estimates or 1-sigma
systematics. In particular the unguarded solution has a documented
edge defect and is not an equally plausible alternative.
The guarded vs distributed difference is small in g and ~.01467
mag in r, but does not establish an upper bound on background error.

The historical publication-candidate and error-budget archives
use different support, corrections and covariance, with a 60-arcsec
aperture. Their historical scenario maxima (compact membership,
geometry, PSF width, halo, estimator and C) are not directly
transferable to this 50-arcsec reference. Do not quadrature-add
them as independent calibrated errors. No matched-estimator
DR9/DR11 comparison has been completed. The old ccd_audit.csv is
empty and calibration manifest records CCD_TABLE_NOT_LOCAL.
NEXP=1 is not proof of a common exposure identity across positions
or bands. Historical E(B-V)=.09500338882, coefficients 3.214/2.165;
assumed (not measured) independent ZP .02 mag and shared 10%
E(B-V) error would give .07714/.09799/.11148 mag for the
50-arcsec measured g/r/color, still not a complete error budget.
Keep this illustrative calibration scenario separate from the
primary conditional covariance.

Differential injection: twelve completed trials on one real
noise realization. Main-body signal loss <.015% on observed
support; very extended scale50 n1 loss 5.43--5.49% g and
8.26--8.54% r; differential 50-arcsec model total bias about
-26--28%. Neither is a correction to the real galaxy or an
upper limit; upstream coadd sky loss not tested.
Small-scale empirical validation: 196 held matched tiles,
25 complete 2x2 groups; 3 successful 10-arcsec folds and 1
20-arcsec fold. No full-scale measured control. The only
full-brick candidate region was not visually approved.
No calibrated galaxy-scale coverage or physical halo detection.
No claim of complete systematic uncertainty, total luminosity,
global half-light radius independent of model, or robust
stellar mass from a secure total color.

### Manuscript decision

Primary table: observed common-support flux, dereddened aperture
magnitudes and color, conditional errors and in-frame coverage.
Secondary table: descriptive single-Sersic model with explicit
extrapolation, training interval and fit statistic. Outer model
tests are sensitivity analysis, not adopted components. Retain
the distinction between nominal pixel area, coverage and full
geometrical containment. Photometric methodology/results can
be drafted now. Do not mix old 60-arcsec figures or DR9 values
with new 50-arcsec tables; regenerate final figures from the
current native reference. For a secure total or physical outer
component, obtain independent wider/deeper constraints on sky,
stellar halo and exposure calibration. No more same-brick grid
or profile-family searches by default. Keep DIAGNOSTIC_NOT_ADOPTED,
covariance_calibrated=false and science_adopted=false.
Documentation-only increment, no new FITS experiment.


## External verification and population/SBF feasibility (2026-11-29)

External evidence collection is not yet complete. SIMBAD discovery name
[KKK2015] NGC2146sat; PGC 5479042 is a candidate requiring primary
confirmation. Do not assign host distance to satellite. The original
LV catalogue J/MNRAS/479/4136, original LV SAO records and NED/EDD
photometry/distances need row-level verification. SIMBAD literature
coordinate and current photometric center differ by about 17 arcsec.
Check morphology and identity, not nearest-neighbour automatic adoption.
DR11 North is a reprocessing of DR9 North imaging (official DR11
description), not independent photons. PS1 has independent images but
potential shared calibration lineage. Compare matched support, PSF and
natural passbands, not catalogue 7-arcsec optical apertures versus total
galaxy light. Recover original release-specific CCD tables; NEXP=1 is
not an exposure identifier. Check z coverage and PS1 grizy, SDSS,
GALEX, WISE, 2MASS, Gaia, MAST HST/JWST coverage; do not convert
non-detection or failed query into zero flux. SGA/UDG catalogues using
Legacy images are external reductions, not independent imaging.
Official DR11 documentation: https://www.legacysurvey.org/dr11/
and https://www.legacysurvey.org/dr11/catalogs/
PS1 discovery: https://ps1images.stsci.edu/cgi-bin/ps1filenames.py
Collector scripts/collect_ngc2146sat_external.py records tables, raw
CCD metadata and per-query errors in one ZIP, no match adoption or
pixel changes. Real network responses and CI remain unverified at
implementation time. No PS1 imaging retrieval yet.

Historical DR9 g0/r0/color 16.33/15.89/.44 are not matched to the
current observed 50-arcsec support (16.45525/16.04227/.41298).
Historical D=16.1 Mpc is a scenario only; its method and applicability
to the satellite need independent evidence. Historical extinction
coefficients agree with published Legacy convention, not independent
dust-map verification.

Padova CMD: https://stev.oapd.inaf.it/cgi-bin/cmd
Plan PARSEC+COLIBRI SSP/mixtures, log age 8--10.13 and [M/H] -2.2--0
as initial exploration, one declared IMF, actual filter response
curves, extinction and initial vs surviving mass conventions.
Use integrated luminosities and luminosity function weights; not
unweighted isochrone rows. First and second luminosity moments
must be internally consistent. Only one measured color currently,
so no unique age, metallicity, SFH, stellar mass or population-based
distance. Synthetic CMD is not a resolved observed CMD. A resolved
TRGB at D=16.1 Mpc would be around I=27 before extinction and
requires suitable depth, completeness and membership tests.

SBF feasibility forecast only: Carlsten et al. 2021 ApJ 908,109
equation 5, Mbar_r=4.21*(g-r)-3, gives -1.26135 mag if our
observed color .412982 is assumed in the calibration system.
Color-only conditional sigma=.45204 mag, excluding intrinsic
calibration scatter, filter transformation, other systematics.
At D=16.1 Mpc, DM=31.03413, mbar_r0=29.77278 and extincted
mbar_r=29.97847, fluctuation flux .00102003 nMgy. This is NOT
a measurement of SBF amplitude or distance. Do not treat BASS
color as a validated transformation to the empirical passbands.
Actual SBF needs normalized residual images, local PSF and
mask-convolved transfer function, independent noise PSD,
unresolved-source and foreground-star treatment, stochastic
population injection/recovery and external distance calibrators.
Annular covariance is not a pixel power spectrum. DR9 and DR11
are not independent exposure halves. No SBF detection, upper
limit, distance or scientific adoption established by this step.


### External evidence archive 1: reviewed

external-evidence.zip 88260 bytes SHA256
51b1bdbcd92f49dad5833e9efb8e53253e33ed2d1ef1903633f3933b2cc9c5be.
ZIP CRC and all listed file SHA256/size verified. 36 requests:
10 returned rows, 2 no returned rows, 24 errors. No claim of
catalogue absence. All SIMBAD and VizieR requests failed 404;
CDS reports degraded service and identifies Harvard mirrors.
NED distances was an unsupported astroquery 0.4.11 table type
(collector defect); removed, use separate NED-D resource.

NED cone has 150 rows, identifies NGC 2146:[KKM2018a] sat
(96.05500,77.96472), 0.287 arcmin, galaxy, 2 references,
0 photometry/velocity/diameter points. Exact-name followup needed.
WISEA J062415.56+775807.1 (96.06486,77.96864) is 0.033 arcmin
from current center, UvS, 16 photometry points. Candidate association
only; inspect source morphology, origin, aperture and flags.
Host NGC 2146 (94.65713,78.35702) NED velocity 899 km/s;
angular separation 29.05 arcmin. No host distance assigned.

CCD tables both 18 rows, joined exactly by camera,expnum,ccdname,filter.
All image_filename,image_hdu,mjd_obs,exptime,fwhm,ccdzpt,ccdphrms,
sig1,psfver identical. Skyver DR9.5.9 -> DR10.9.1, co_sky differs
for all rows. Only one brick_y0 differs by 1 pixel. No independent
DR9/11 photons. Original FITS table decoded using standard FITS
BINTABLE field layouts (Astropy unavailable in reviewer environment).
Nominal TAN center x~3076.1,y~1375.0 (not actual FITS WCS):
g 90prime 85140066 CCD3 181s, fwhm ~1.410 arcsec,
r 90prime 77870035 CCD3 250.4s, fwhm ~2.017 arcsec,
z mosaic 111937 CCD1 250.103s and 69968 CCD1 80.103s,
fwhm ~1.399/.885 arcsec. Bounding boxes only, verify actual
z NEXP/IVAR/mask and coverage; CCD x1=3188/3224, near target.

PS1 filenames confirm skycell 2604.058 grizy, badflag=0.
MAST exposure metadata g/r/i/z/y 731/920/1890/630/850s;
not local effective depth. Also returns skycell 2604.048,
possibly shared warp exposures, not independent stacks.
MAST 113 rows: PS1 10, GALEX 14, TESS 13, HLSP TESS 76;
no HST/JWST rows in this query. GALEX NGA_NGC2146 image
FUV/NUV 1568.8s, off-axis 29.31 arcmin, MAST obsid 1200.
AIS_93_1_59 218/328s, off-axis 24.07 arcmin;
AIS_93_1_66 216/325s, 37.06 arcmin (near nominal edge).
Grism and nearby spectra not additional imaging. Check actual
response, local exposure and flags; no detection/UV flux inferred.
Followup collector uses mirror configuration and exact NED names,
queries MAST product metadata and optionally saves PS1 skycell
cutouts for all five filters: stack, stack.wt (variance, NOT
inverse variance), stack.mask, stack.exp. Native 1800px nominal
450 arcsec field. Separate local image ZIP and metadata ZIP.
No new science inference, no PS1 photometric calibration or
SBF yet. Runtime responses not tested by reviewer.


### External evidence archive 2: primary names and nearby UV/IR entries

external-evidence-v2.zip 53806 bytes SHA256
44be30af7b665d2d50d4be4c66365b48e97fd92efeed44a6463afda3ca48d57b.
ZIP CRC and all listed SHA256/size verified. 35 requests, 15
returned rows, 7 no returned rows, 13 errors.
Harvard SIMBAD returns [KKK2015] NGC2146sat, RA 96.055,
Dec 77.9647222222, position reference 2018MNRAS.479.4136K.
NED exact name NGC 2146:[KKM2018a] sat agrees, references
2018MNRAS.479.4136K and 2024AJ....167...31O (Ohlson et al.,
50 Mpc Galaxy Catalog, VizieR J/AJ/167/31). Coordinates in both
NED references identical and position origin marked uncertain.
Not independent centroid measurements. PGC 5479042 remains
unconfirmed. NED reports no photometry/redshift for satellite record.
WISEA J062415.56+775807.1 has WISE position 96.0648602,
77.9686439 and linked GALEXMSCJ062417.27+775805.1 at
96.071995468203,77.968103722161. Association to galaxy not adopted.
NUV Kron 21.911 +/- .324170 AB, 6.25 +/- 1.86 microJy;
FUV 3sigma upper limit 6.43 microJy inside NUV Kron aperture.
NUV fixed diameter 7.5 arcsec 24.0156 +/- .36917 AB.
AllWISE W1 Vega profile-fit 17.052 +/- .089 (46.8 +/- 3.83 microJy),
8.25 arcsec 15.852 +/- .060 (141 +/- 7.8 microJy),
22 arcsec 14.253 +/- .040 (616 +/- 22.7 microJy).
W2 8.25 arcsec 16.252 +/- .212 (54.2 +/- 10.6 microJy),
22 arcsec 15.400 +/- .196 (119 +/- 21.5 microJy),
profile-fit upper limit 24.6 microJy at 95%.
W3/W4 22 arcsec upper limits 340/3620 microJy at 95%.
WISE detections explicitly uncorrected for known sources in beam.
W1 22arcsec/PSF flux ratio 13.16; W1-W2 at 22 arcsec
=-1.147 Vega, not a reliable stellar-population color.
Possible contamination, background or aperture effects; no flux
or mass adoption. Do not fit these heterogeneous catalogue values
with optical 50 arcsec measurements as one SED.
MAST obsid 1200 product list 372 rows. Combined NGA_NGC2146
direct imaging FUV/NUV int, rrhr, skybg, flags available;
flags have different native pixel scale (12 arcsec versus 1.5
arcsec science), require WCS-aware conservative mask transfer.
GALEX technical docs https://www.galex.caltech.edu/researcher/techdoc-ch4.html
int is counts/sec/pixel, rrhr effective exposure seconds.
No UV FITS downloaded, local response and contamination untested.
All seven VizieR queries failed at collector serialization:
astroquery 0.4.11 TableList lacks items(). Not catalogue absence.
Fix via keys() and indexing; add targeted --catalogues-only and
50MGC. Real mirror retry remains untested. PS1 deferred at user
request. Next local inventory for existing Legacy z image, invvar,
nexp and maskbits before deciding new downloads. No new science adoption.


### External catalogues retry and z availability

external-catalogues.zip, 77331 bytes, SHA256
134b47ce4e2563f6bf50502d1b4bf4143925bb7d9ee36705f3ea1a28677fe904.
ZIP CRC and each of five returned ECSV file hashes verified.
Eight queries, no errors, five returned rows (LV 1, 50MGC 1,
Gaia 77, AllWISE 138, 2MASS PSC 36); SGA, UDG, 2MASS XSC
no returned rows, not proof of absence.
2018MNRAS.479.4136K tablea1 row N2146sat: D=4.5 Mpc,
T=-1, logMstar=7.42, logSFR_FUV=-4.37, logSFR_Halpha<-4.73,
SB_B=25.7, theta1=-.48, thetaj=-1.96, no HI mass.
2024AJ....167...31O tablea1 N2146sat: no PGC or NSA ID;
FlLVG=1, FlLEDA=0, FlSGA=0, FlNSA=0, T=-1, early,
Diam25=.754 arcmin, Ab=.353, E(B-V)=.0812, MB=-11.119,
BLum=4.2e6, HRV/Vcmb=0.0 (not usable as verified measured
velocity), no mass/color. zindD=4.5, error=.27, indicator=txt;
bestDist=4.5, error=.265, method=Karachentsev. Same distance
lineage, not independent confirmation. Texture distance
is not a calibrated SBF measurement or a reliable 6% prior.
Preserve both 4.5 and 16.1 Mpc scenarios, no adopted D.
Current reported own spectroscopy Vh=929+/-30 km/s versus
host NED 899 km/s motivates revisiting the historical distance;
not a distance measurement by itself.
Distance ratio squared 12.8005, DM difference 2.76795 mag.
Forecast mbar_r ~27.21 versus 29.98 for current color.
Both distances must be in SBF injection-recovery design.
E(B-V) difference .0138034 from frozen .0950034; check
SFD vs recalibrated reddening convention before changing
coefficients. 50MGC Ab/EBV is not a direct independent dust
measurement. No replacement of baseline extinction.
Gaia DR3 1140666558459542272 (96.059514,77.952745), G=10.871017,
parallax .4758+/-.0103 mas, PM=2.173 mas/yr, RUWE=.948,
BP-RP=1.680020, aligns with the frozen bright-star anchor
within a fraction of an arcsecond. Supports foreground nature;
not a PSF or halo calibration. Nearest Gaia source
1140666588522310400 at 12.846 arcsec, G=20.617239,
parallax .2171+/-.7851 mas, no reliable foreground classification
by parallax alone. 2MASS PSC nearest 54.63 arcsec, no XSC
row. AllWISE J062415.56+775807.1 qph=AUUU, ccf=hh00,
SNR W1/W2=12.3/1.8, ex=0. Direct halo contamination flags
in both W1/W2; do not adopt point-source or aperture WISE flux
as stellar SED. Official AllWISE documentation
https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html.
User local inventory confirms z image/IVAR/NEXP and MASKBITS
exist, no local CCD table shown (available in earlier archive).
New opt-in L stage --z-feasibility preserves and verifies A--G;
local z hashes and native WCS, per-ring retention/NEXP/flags
and formal variances, preliminary far coverage only. No z
flux, PSF, sky/halo fit or color. Threshold .9 is an exploratory
coverage screen, not science acceptance. No downloads or
modification of FITS. Real z execution/CI not yet confirmed.


### z feasibility: central matched-support photometry only

pixel-z-feasibility.json 105307 bytes SHA256
3faefd855ba113bcbe0e192bd89afca4a92d880e9042116915375da9a3d2a423.
All A--G, original preflight and reference manifest exactly equal
the saved distributed baseline. All eight historic originals MATCH.
Local new z image/IVAR/NEXP WCS offsets zero against verified g/r;
BUNIT nanomaggy and 1/nanomaggy^2 as expected. Local hashes frozen,
not compared to upstream checksum.
Target 69928 g/r pixels, z retains 56522 (80.8288525%).
NEXP0/1/2 = 13406/13964/42558; zero-exposure and bad-IVAR
counts match all missing counts ring by ring. No NPRIMARY,
SATUR_Z, ALLMASK_Z, nonfinite image, BRIGHT or BAILOUT counts
on g/r support; MEDIUM=12674 (not automatically rejected).
Ring retention 1,1,1,1,1,.959246,.814404,.748205,.689968,.651079.
Cumulative counts 16027/16027 at 25, 23253/23560 at 30,
30818/32849 at 35, 56522/69928 at 50 arcsec.
Proposed primary grz aperture 25 arcsec; sensitivity 30
(remeasure g/r on actual triple-band intersection).
These fractions are relative to existing g/r support, not
unmasked full ellipses. At 25 NEXP1/2=4487/11540.
Formal z sum sigma 2.71442/3.33349/4.96318 nMgy at 25/30/50;
pixel RMS equivalents .01706--.02276 vs g .00355--.00366
and r .00617--.00627. Formal only; no z covariance.
Far sky candidates 226062, NEXP1/2=12037/214025.
No z flux or color. Full-scale gate insufficient.
CI d749fef survey tests success 46260187523, offline UI
capture failure 46260187454 at Offline GUI smoke tests;
cause not established. No visual approval inferred.
Next diagnostic replays verified L stage, exports raw g/r/z,
NEXP, IVAR and matched support with actual native pixels,
and attempts existing conservative Gaia/Tractor PSF0 core
reconstruction separately for NEXP=1 and 2. Sky-source veto
not applied to stellar training (would exclude the stars);
geometry guards and exact stratum exclusions enforced.
4.5 px initial seeing guess, standard PSF0Config, not a
measurement. NEXP classes do not prove common exposure
identity. Core-only, no spatial or wing validation, no compact
model or background subtraction yet. Real execution not tested.
No new data download or raw file changes.


### z native review: empirical PSF blocked in both strata

pixel-z-review.json 641001 bytes SHA256
4192d4ef878b52f989f83e9f8782cdf2dcb98f504890e279011e49dc81b46f2a.
All A--G and original L except new z_review exactly equal saved
feasibility JSON; no photometric change. Uploaded PNG 2048x1536,
SHA256 1220e29a66e7e79a8ddd39adfad27492aeaffc774b2eaee3f55c7572cd9c8124
differs from recorded e850d64eec79278ddeeb0629e2fe9b53db2c5c2122603eb4d2d5352918c1b420
(original intended 2560x1920); likely upload resizing, cannot establish
exact PNG byte provenance. Visually consistent NEXP edge through
outer target; narrow NEXP1 strip, horizontal star/CCD artifacts.
NEXP1 catalog seeds 4, accepted 3, zero uniform clean cutouts;
insufficient DAO detections for holdout. NEXP2 seeds 35, catalogue
accepted 20, strict uniform 10; DAO 62, 13 accepted for split,
10 training/3 holdout (different centroid/quality rules). Reject
31 not Gaia, 6 isolation, 6 no match, 3 nonstellar, 2 quality,
1 ambiguous. Photutils 2.0.2, convergence not reported. Signed
31x31 kernel sum .992901537754832, negative absolute fraction
.03429026920612865 vs .025 screen, independently reproduced;
99.7955% of negative absolute mass outside 2 guessed FWHM.
Holdout median absolute residual/peak .01296387/.01007094/.00921708
core/intermediate/outer, all 3 scored; core-normalized growth
median residual at 2 guessed FWHM -.00673547. Nearest train/holdout
to target ~99/118 arcsec (native planar approximation). No spatial
transfer or wing validation. No clipping of negatives or gate relaxation.
New opt-in rescue tests existing Moffat M1 using same NEXP2 frame,
same recipe apart from reconstruction, checks train/holdout IDs,
and counts strict catalogue-centred uniform-cutout candidates across
original full brick, no global fit. M1 is post-review exploratory
model comparison, old holdouts no longer untouched selection evidence.
Full-brick candidates need exposure-identity verification; no new
downloads, no flux measurements. Real run not yet validated.


### z rescue: M1 conditional core; NEXP1 transfer blocked

pixel-z-psf-rescue.json (805108 bytes), SHA256
636ea5bedff36b9267432aebf03c1fc038ad01033b7df2d7bf6e7c877a65a95e.
A--G, original preflight and prior L payload excluding experiment
exactly match previous reports. M1 same 10 training/3 holdout
Gaia IDs/roles; converged, no active bounds. Finite 31x31 kernel
sum 1, min 1.3509067e-6, negative mass zero by construction.
Native geometric FWHM 4.3330017 px = 1.1354464 arcsec;
continuous major/minor FWHM 4.2228704/4.1779008 px,
beta 3.1319096, q .98935094. Model finite stamp integral
fraction .9976817 is not observed wide-angle encircled energy.
Median absolute residual/peak ePSF vs M1 core
.01296387/.01840703, intermediate .01007094/.00882037,
outer .00921708/.00915503. Core-normalized absolute growth
discrepancy at 2 guessed FWHM .00673547/.00293002,
at 3 .00672846/.01529091. No independent new holdout.
Full brick strict uniform candidates NEXP1 2/25, both new;
NEXP2 47/137, 38 outside old window. NEXP1 objids 155 and 65
at native xy 3314.009,1984.563 and 3407.694,1960.869;
target separations 171.450/176.390 arcsec.
Archived external-evidence-v2.zip dr11_north_ccds.fits SHA256
461f78b3f1251689e0131ed508379dc14243d1816b6986955634eee35dd10345,
18 rows, 12 z. Target centre within metadata bounding rectangles
of 111937/CCD1 and 69968/CCD1 only (z), CCD fwhm metadata
5.39/3.41 px, exptime 250.103/80.103 s, sig1 .01971195/.02874137.
Both NEXP1 candidate centres outside both target CCD rectangles;
objid 65 in 160622/CCD3 rectangle, 155 in 111936/CCD3 and
160622/CCD3 rectangles. Rectangle membership is not coadd
exposure identity or weights. No basis for transferring their
PSF to target NEXP1. Need actual CCD footprint and calibrated
single-epoch evidence. No threshold relaxation or further
optimization on three known holdouts. Prioritize r SBF feasibility
and gr population constraints while z remains unadopted.
From E flux and F conditional ring covariance, 25 arcsec gr
observed support 16027 pixels: Fg=95.34095833,
Fr=156.18883715 nMgy, g0=17.24646033, r0=16.81019268,
(g-r)0=.43626764 +/- .05613236 conditional only (frozen
Ag=.30534089, Ar=.20568234). At 15/20/30 arcsec gr colors
.43735511/.44378737/.43976816, conditional sigmas
.05028319/.05231902/.06260286. Nested apertures not independent;
30 arcsec gr support differs from grz. No extinction systematic
or full covariance calibration; no resolved CMD.
CI 01670fb Survey Explorer 46261333800 and offline Qt
46261333746 both successful.


### r-band SBF pilot protocol (pre-execution)

Preserve A--G and verified distributed baseline. New opt-in M stage,
no raw FITS changes, no new survey download or GUI change. Construct
finite PSF-convolved smooth model from the existing 50-arcsec GLS
r profile and current native geometry, linearly interpolate the
operator nodes. Verify ring prediction against exact adjoint and
corrected flux against stage E. Fixed subtraction and normalization
by sqrt(convolved model), binary mask, mean projection, power
|FFT|^2/Nvalid in nMgy. Frequencies in cycles/native pixel.
5--25 arcsec primary with frozen compact-model veto >0.1 formal
pixel sigma and 2-pixel dilation; same aperture without extra veto,
and 5--30 with veto as sensitivity. Not a fully reviewed SBF mask.
Fixed radial bins 0.02 cycles/pixel to Nyquist; projection .04--.20,
not optimized on observed power. Analytic white-noise expectation
for heteroscedastic masked mean-projected field, not actual coadd PSD.
32 Gaussian second-moment unit-transfer realizations, then 64
different draws with paired +/- perturbations on original residual.
Intrinsic variance P0 * intrinsic model, convolved with finite
frozen PSF then normalized by convolved smooth light. Same draw for
both amplitudes and apertures; pair cancels cross term exactly,
single-sign retains cross term. No refitting, no added photon noise,
no population LF sampling or independent real noise. No inference
from paired recovery alone. Color .43626764, Ar .2056823368,
Mbar=4.21*color-3 empirical scenario without passband conversion,
D=4.5/16.1 Mpc. Held sky uses intersection of both baseline far
validation block footprints and original pixel-safe mask; no roles
overlap. Fixed 32/64 px tiles, >=50% target support, exact translated
mask; at most two disjoint buffered control boxes per target tile,
IVAR ratio per pixel .5--2 and median .8--1.25, match diagonal
noise by sqrt(IVARsky/IVARtarget). No flux-based selection, no
full-aperture PSD subtraction from these tiles; record coverage
and unmatched tiles. Different sizes reuse area. No absolute
amplitude, calibrated significance, distance or science adoption.
Synthetic tests cover Parseval, mask and mean, exact white expectation,
paired response scaling, and control support/disjointness.
Real execution and tests not yet observed at implementation time.
Method references: https://doi.org/10.1051/0004-6361/202347559
and https://academic.oup.com/mnras/article/527/2/1656/7326767.


### r-band SBF pilot: measured spectrum and incomplete noise controls

pixel-r-sbf-pilot.json, 278019 bytes, SHA256
cf1841b180bb3930134d2b03315b01eff63d5543d280b4e53637cf2717245b1f.
Compared with the actual distributed baseline file (digest as above):
all A--G stages, original preflight and reference manifest exactly equal.
All original bytes MATCH in preflight. Independent report-level
recalculation of measured ring closure max abs 1.63425e-13 nMgy.
No independent FITS rerun by reviewer. CI 7e2e660 both successful:
Survey Explorer 46262806829, offline Qt 46262806845.

Forecast P0=.0119296398291/.000931967156126 nMgy for 4.5/16.1 Mpc
respectively; apparent mbar=27.30843167/30.07649848. Conditional
population/color assumption, not a measurement. Aperture pixels
14293 (5--25 compact veto), 15384 (5--25 original), 21704 (5--30
compact veto). Primary extra veto removes 1091 pixels (7.09%).
Primary observed power/white IVAR expectation across fixed .04--.20
cycles/pixel bins = 2.1311--2.8885. At k=.49 observed/white=.01033.
At k=.05 observed power .0126208576, white .0043693988,
forecast near .001710902 and far .0001336591 nMgy, 13.556% and
1.059% of observed power. White noise model not defensible on
coadd without further validation. Excess not attributed to stars.

All 384 aperture/amplitude/draw combinations have 64 draws per
cell, same realization between scenarios, apertures and signs.
Independent checks: max pair minus arithmetic mean of signs
1.74e-17 nMgy; near/far pair ratio agrees with (16.1/4.5)^2
within 2.8e-12. Paired recovery biases -2.2253/-2.7878/-2.3419%
for primary/original/30 arcsec, same at both amplitudes by
construction. Primary paired mean+/-sample SD near
.0116641746+/-.0013347100 and far .0009112285+/-.0001042702.
Primary single-plus near .0109371505+/-.0047881808 and
far .0007080230+/-.0012944871. Empirical 2.5/50/97.5 percentiles
near .00085814/.01126056/.02020370, far
-.00197094/.00069277/.00306317; negative 1/64 vs 20/64.
Both signs pooled negative 1/128 vs 33/128, paired dependent.
For 5--30 veto single-plus SD near .0039287322, far .0011162414;
negative 0/64 vs 13/64. These quantify conditional incremental
response on ONE fixed residual, not detection probabilities or
confidence intervals for true P0. No new independent noise draws.

Held sky 48228 usable pixels. 32px: 13 target tiles, 6 matched,
11 buffered control boxes, 4581/14293 (32.05%) target pixels.
64px: 3 target tiles, 1 matched, 2 buffered boxes, 2801/14293
(19.60%). Minimum pairwise L-infinity origin separation 64/128
px respectively, meets buffer policy. Different sizes reuse sky.
At 32px, arithmetic mean over eight fixed frequency bins then
pixel-weighted across matched target tiles gives target/control
.00890224/.00941769 nMgy (ratio .94527). Control spectra averaged
per target before weighting. Per-tile ratios .7804,1.0028,.8925,
.8697,1.1131,.9855. 64px single matched target .00866548 vs
.01034526 nMgy (ratio .83763). Descriptive only: tile windows,
normalization and coverage differ from full aperture; no calibrated
P0 subtraction or exclusion of either distance. Some matched sky
power exceeds target, demonstrating need to characterize noise.
No absolute amplitude, calibrated uncertainty, distance, upper
limit or scientific adoption. Next recommended experiment: obtain
exposure-bound clean noise controls, ideally original r CCD
85140066/CCD3 (with mask, calibration, PSF and resampling operator)
or verified same-exposure full-brick patches; validate held-out
2D PSD including directional structure, apply same target mask/
normalizer/operator to independent or spatially disjoint noise
realizations, run null and both injected amplitudes with actual
estimator. Account for unresolved contaminants and refit sensitivity.
Avoid tuning frequency range based on this outcome. Do not claim
a calibrated limit from this conditional pilot. Documentation only.


### Original r CCD acquisition gate and population-grid preparation

Reopened actual external-evidence-v2.zip CCD table (SHA256
461f78b3f1251689e0131ed508379dc14243d1816b6986955634eee35dd10345).
Unique target r row: 90prime 77870035 CCD3, image_hdu=3,
90prime/CP/V2.3/CP20170202/ksb_170203_024901_ooi_r_ls9.fits.fz,
4032x4096 detector, exptime 250.399994 s, MJD 57787.1173839048,
airmass 1.51, fwhm 4.45 CCD px, ccdzpt 25.484066, ccdphrms
.014280739 mag, sig1 .018713018, plprocid 9572048, procdate
2019-08-29T06:06:22, skyver DR10.9.1, psfver dr9c2-35-gd97c723b.
CCD determinant scale .45318 arcsec/px. Three r rows in brick;
other two 85000158 CCD3/4 have brick_x1 1272/1189, outside
original window x>=2408. Metadata rectangles only, not exact
mask or exposure identity. DR11 coadd Lanczos-3 per official files
documentation. CP calibrated images are not raw detector data,
nor the complete legacypipe sky/PSF calibrated state.
New opt-in script queries NOIRLab by archive and original filename,
retains all metadata, refuses ambiguous exact-name MD5 selection,
optional download into existing data root, verifies MD5, FITS shape,
HDU EXTNAME and nominal WCS containment. No silent substitution.
Exact oow/ood filenames are candidates derived from ooi convention,
not confirmed archive holdings. No actual archive responses or
downloads yet. DR11 sky/PSF calibration products still unresolved;
official root lists calib/psfex and calib/sky, exact paths not verified.
No CCD flux conversion, DQ remapping, native noise estimate or
coadd reconstruction before review. Source:
https://www.legacysurvey.org/dr11/files/
https://d.legacysurvey.org/rawdata/
https://docs.astropy.org/projects/astroquery/en/latest/noirlab/noirlab.html

Parallel CMD pilot: acquire PARSEC 1.2S + COLIBRI luminosity
functions, Kroupa IMF, Av=0, logage 7.0--10.1 step .1,
[M/H] -2.2--0 step .2 (initial exploratory grid), LF bins
.05 mag from -15 to +20; repeat finer bins and check faint-end
and bright-end convergence. Preserve exact output and settings.
BASS is natural 90Prime AB (DR11 description); no verified
native BASS option in CMD. SDSS AB is only an explicitly
labelled proxy, not a direct calibration; require synthetic
passband correction before inference. CMD LF counts per bin
per solar mass initially formed, not per magnitude unless
actual output documentation indicates otherwise. Mbar=-2.5 log10
(sum N L^2 / sum N L), integrated color from first moments.
Mixtures combine moments with initial-mass weights before ratios.
Compare to observed 25-arcsec gr conditional color .43626764
+/- .05613236, preserve extinction and model uncertainties.
No age estimate, mass estimate, theoretical SBF prediction or
distance inferred until actual LF grid is obtained and reviewed.
No new branch, GUI, or changes to frozen replay.


### NOIRLab client compatibility fix

User ran exact-name unit test successfully (1 passed), then acquisition
aborted before archive requests: ModuleNotFoundError astroquery.noirlab.
Do not upgrade the existing environment solely for the wrapper. Use
requests directly, current POST /api/adv_search/find/ with rectype=file
and limit=100; fallback to documented legacy /api/adv_search/fasearch/
only for 404/405/410. Preserve HTTP status and raw JSON. Parse HEADER
and file-qualified (or legacy unqualified) field names; reject malformed
responses. Both searches must return without hitting the limit before
automatic acquisition. Existing exact-name and MD5 gates unchanged.
Current client source:
https://docs.astropy.org/projects/astroquery/en/latest/_modules/astroquery/noirlab/core.html
Legacy example:
https://datalab.noirlab.edu/help/index.php?qa=762
No actual archive query or downloaded CCD yet. Offline response parser
tests added; new tests and live execution not yet observed.


### NOIRLab real response: exact ls9 products confirmed in metadata

ccd-r-acquisition.json, 11267 bytes, SHA256
90e401dd510b20be665b0e6a0c7bca824b76504587a15bc036c17faf919e9764.
Both current REST calls HTTP 200. archive_filename contains STEM:
7 rows (raw, three ls9 and three v1 instcal products); original_filename
contains STEM: 0 rows (original basename d7787.0035.fits).
All 35 pairs of requested plain/file-qualified values in the 7 rows
equal. Both headers declare both aliases with equal types. Prior parser
incorrectly rejects this documented response shape. New parser accepts
dual aliases only if header declarations and row values agree, fails
closed on missing or conflicting values. Exact ls9 archive names and
MD5s: ooi 645532de30170099d17fad8c7afffd3b;
oow bedc9639e8661dcb843daa24d8278db2;
ood 97541fcc676104ac14d3aac7c1b4cd15.
No download yet. No evidence of FITS content or CP/DR11 calibration
closure. Retain prior JSON and use a distinct new output path.
Two offline regression tests added using real response structure.
No change to numerical photometry or acquisition integrity gates.


### Native r CCD acquisition completed; detector-level preflight

ccd-r-acquisition-v2.json 37587 bytes SHA256
21793b4678a3418aff5cd166c340b8650b6d98e234342d8d0bd767cd4ede1948.
Both searches HTTP200 returned 7/0 rows, no limit. All three exact
ls9 files FITS_RECEIVED_NOT_SCIENCE_VALIDATED after archive MD5
check on user's machine. ooi 42140160 bytes SHA256
dde13b20163e5f359f7ecba2217ca7311d437f3977c4f781e45773009ee801ea;
oow 111386880 bytes SHA256
7c5fccd33f2b1e3fe7bc01065c429dac05a74675579e7a171ded2f51a0e7c011;
ood 1105920 bytes SHA256
7ad440d4b9d919b03c2918a9cbd6dfaf5c5144eabc49c31ae0b9c92e383e0bda.
Total 154632960 bytes. Reviewer read JSON, not local FITS bytes.
All 4096x4032 CCD3, exact serialized WCS equality, target raw CP
zero-based xy 2325.030787184003,3211.838587812935; primary PLVER
V2.3 and PLPROCID 9572048 match archived CCD row, EXPTIME 250.4,
FILTER bokr, date 2017-02-03T02:49:01.973000. All finite; positive
oow fraction 1, ood fraction .0345349993, ooi .9998456561.
Primary BUNIT counts/s vs CCD ADU for all three; official DR11
documentation explicitly says 90prime ooi ADU/s and ccdzpt
for one count per second, oow units 1/skyrms^2. Candidate scaling
10**(.4*(ccdzpt-22.5)), do not divide by exposure time again.
Compare candidate IVAR sigma to sig1; CP weights not equivalent
to final legacypipe remapped IVAR. Source
https://www.legacysurvey.org/dr11/files/ and
https://d.legacysurvey.org/rawdata/.
CI e68cf0e both succeeded (46266091245,46266091185).
New review script verifies local bytes against frozen report,
records complete FITS headers, DQ code census, candidate IVAR
sigma quantiles, circular raw CP WCS coverage (not science
elliptical support), fixed disjoint 128 px tile inventory on
DQ=0, finite positive IVAR away from target and bright star,
plane subtraction, IVAR-standardized MAD/std/lag and PSD bands.
No source catalogue mask, tiles NOT clean-sky controls.
Nominal TPV WCS, no legacypipe astrometric offset applied yet.
Calibration root and psfex/90prime category confirmed from NERSC
directory listing; deeper listing not accessible to web reviewer.
Explicit candidate file paths derived from published merged file
convention, not verified existence. Opt-in fetch bounded to two
candidates per kind, checks unique matching expnum/ccdname table
row, retains metadata/response status and hash, no overwrite.
Version match and evaluation not yet established; no science
adoption. If paths fail, need actual directory listing from user.
No modification to input CCD or frozen gr baseline.
Real execution and new tests not yet observed.


### Native r CCD preflight result

ccd-r-review.json 317919 bytes SHA256
a70ee6bf9e4fe067625f3d9a1a75101f83713f7792c0ad6293406410f69e8e7c.
Actual report read and numerical summaries recomputed; original CCD
bytes remain on user's machine. Report generated after input SHA256
and MD5 checks. Candidate scale 15.618035433741218; median CP weight
sigma .01871354691684246 nMgy versus table sig1 .01871301792562008,
relative +2.826862e-5. Near-exact agreement supports weight units;
not an independent flux calibration or noise covariance test.
Median image 18.4343948364 ADU/s (1.1803273795 nMgy); sky remains
despite inherited SKYMODE header. No sky model subtracted here.
DQ codes 0/1/2/3/4/5/8 counts 15944724/272126/23491/129953/
109913/2230/32635, sum 16515072, all nonzero DQ have positive
weights. All circular apertures through 50 arcsec have zero DQ
and valid weights, 38451 pixels at 50, 9623 at 25; local median
sigma .0191968120635 at 25, +2.5853% from table sig1.
Not a science source mask. Nominal CP WCS only.
525 disjoint 128x128 tiles, 8601600 pixels (52.0833% CCD);
16/50/84 percentile standardized MAD .94942752/.98881431/1.29513651,
std 1.04101346/1.97664593/8.51300260, low band
1.87396372/16.2687124/398.750633, high band
.85261846/.89291079/1.03262072. No catalogue source mask.
10 tiles have no positive >5 deviations under existing statistic:
median std .95184049, low/high .94500056/.88986851, lag1 x/y
.00575250/.01161456. Only one of those lies within 450 arcsec
of target. This is a post-hoc residual-selected illustrative subset,
not independent noise validation; no use as subtraction template.
20 tiles low power <=1.1, 3 within 450 arcsec; 93 <=2, 11 within
450 arcsec. Nearest low-power <=1.1 tile origin [2240,3520],
center separation 168.71 arcsec using nominal linear scale.
Need independent source masks and spatial holdout before noise
transfer. Native CCD and coadd frequencies are not directly
comparable: .04--.20 cycles/coadd pixel corresponds approximately
.0692--.3460 cycles/CCD pixel for the same angular scales.
Four attempted calibration URLs HTTP404. No calibration download.
Published generic legacypipe path conventions not equal to verified
public DR11 archive layout. Public calib root lists psfex/sky/
sky_pattern; deeper 90prime index unavailable to reviewer.
Next obtain actual index listing from user rather than guess
additional FITS URLs. Native CCD SBF route can bypass exact coadd
resampling if independently calibrated PSF, sky, source mask,
noise and signal-transfer model are validated. Same photons as
coadd; no independent observation. No distance or limit adopted.
Documentation only.


### Confirmed calibration directory entries

User's NERSC directory listing confirmed both exact filenames under
calib/{psfex,sky}/90prime/CP/V2.3/CP20170202/:
ksb_170203_024901_ooi_r_ls9-psfex.fits and
ksb_170203_024901_ooi_r_ls9-splinesky.fits, respectively.
Previous exposure-number candidates replaced with these observed paths.
New --calibrations-only option requires --fetch-calibrations; checks
original CCD SHA256 and MD5 against frozen acquisition report without
rerunning tile inventory. Existing unique CCD-row and no-overwrite
gates retained. Report scalar columns and array shape, dtype and finite
range of selected row to guide later model evaluation. No assumption
that filename or row identity establishes calibration version closure.
No local calibration bytes received or evaluated yet.
New tests not yet run. No changes to frozen numerical photometry.


### CCD calibration acquisition confirmed; evaluation preflight

ccd-r-calibrations.json 10337 bytes SHA256
0f9189bb2e42485d91aa5020b14cfa698569615553a00a997817ee0def168138.
Original CCD hashes verified by user's script. Both HTTP200,
unique CCD3 row in four-row tables. PSFEx 103680 bytes SHA256
88e9a64cdef548e22bac315f81e2d9356ecc638e4b5f0f34b4863dbf373ddefc;
SplineSky 20160 bytes SHA256
de5fce1d7e34ad4f706db9ce1b62f61e27975a1fb5f295fe81f0a7400e1ce683.
Both PLVER V2.3, PLPROCID 9572048, procdate 2019-08-29T06:06:22,
imgdsum 3732815993 agree with CCD table and saved image HDU DATASUM.
legpipev PSF dr9c2-35-gd97c723b and sky DR10.9.1 agree with frozen
CCD metadata. PSFEx 538/556 accepted, 31x31 six finite polynomial
bases, sampling 1, degree 2, header FWHM 6.11455345 px vs CCD
4.45 px; not local evaluated widths. SplineSky grid 18x17, cubic,
offsets 0, all 306 nodes finite 18.3522186--18.4626503 ADU/s.
sky sig1 .292153149843 ADU/s / 15.6180354337 = .01870613952 nMgy,
about -.03676% relative to CCD table sig1. blob_masked true,
sky_fmasked .3173119, templ_ver/run -1, templ_scale 0.
No pixel arrays reviewed independently. New evaluation mode verifies
all five files and provenance, evaluates PSFEx with Tractor polynomial
ordering [1,x,x^2,y,xy,y^2] in scaled coordinates, preserves signed
kernel and records finite stamp normalization, axial FWHM and
growth, local spatial variation and +1 pixel coordinate sensitivity.
Uses Tractor SplineSky convention RectBivariateSpline(x,y,grid.T)
and stored offsets, checks grid reconstruction, forbids extrapolation.
Evaluates sky on detector; records sky-only residual circular sums
(not photometry) and fixed tile statistics. No source masks, no
halo/compact subtraction, no SBF amplitude, no coadd reproduction,
no empirical PSF or sky preservation validation. Nominal CP WCS.
Reference implementations:
https://github.com/dstndstn/tractor/blob/main/tractor/psfex.py
https://github.com/dstndstn/tractor/blob/main/tractor/splinesky.py
Reviewed current upstream source, not executed historical Tractor.
New synthetic tests and real run not yet observed.


### Evaluated native CCD calibrations and idealized SBF feasibility forecast

ccd-r-calibration-evaluation.json 585937 bytes SHA256
ddc826e8c16179172a4dce8ab90fbfaa194febc91ab3de5e7e083529ad9acd1d.
Actual report read; acquisition digest matches received calibration JSON.
Original CCD hashes and calibration metadata match reported by local
script; reviewer has not rerun FITS processing. All 12 reported
31x31 normalized kernels independently summed (unity to floating
precision), nonnegative. Target raw sum 1.0919286034, axial
FWHM 4.9460151/4.8710804 px, geometric 2.2243990 arcsec using nominal
.4531816599 arcsec/px. Compared with CCD metadata 2.01666 arcsec,
not identical. Target NEA=1/sum(K^2)=87.9398356 px^2; centroid
offset from peak +.1691211/+ .2988930 px. Finite kernel cumulative
growth at r=2/4/6/8/12/15 px .2865082/.6474703/.8447498/
.9292764/.9914878/.9999221, not total astrophysical EEF.
Nine local +/-100px grid positions: FWHM 2.2221382--2.2271316
arcsec, max normalized kernel L1 difference .0017839424 from target.
These are spatial model comparisons, not empirical PSF validation.
Raw sum not an aperture correction. Target +1px coordinate
sensitivity L1 1.75851e-5.
SplineSky full valid pixel min/median/max 18.3520701/18.3915633/
18.4632555 ADU/s. Median sky-only residual .04231136 ADU/s
(.00270913 nMgy/pix) across entire valid detector, not a clean-sky
offset estimate. Within circular 25 arcsec sky range .0003041673
nMgy/pix. Raw residual sums at 25/50 arcsec 263.7303/673.0039
nMgy, not comparable galaxy photometry; source/halo not subtracted.
Same 525 tile origins before/after, all matched. Median low PSD
16.26871243 ->16.26866986, high .89291079 ->.89290471,
MAD .98881431 ->.98854217. Each already has local plane
removed, so similarity expected and does not validate preservation
of diffuse galaxy light. No clean-sky selection.

Additional report-level conditional Fisher forecast (not a measurement
or rigorous bound): use baseline 5--25 arcsec gr common ring flux/count
to estimate mean r model per CCD pixel by nominal area ratio
(.45318166/.262)^2: .02858220638 nMgy. Use primary coadd compact
veto support 14293 scaled by inverse area ratio => effective
4777.2869 CCD pixels (NOT a measured CCD mask). Sigma=.01919681206
nMgy from CCD 25arcsec median weight, constant white noise;
P1=sigma^2/M=.01289325213 nMgy. Periodic homogeneous Gaussian
approximation, known fixed PSF/mean, no source residuals, no mask
mode mixing or fitted-model attenuation. E=abs(FFT(K,512x512))^2;
average over full FFT grid with radial angular frequency cut,
F=N/2 * mean(1_band E^2/(P1+P0 E)^2), factor 1/2 for real field.
P0 near/far .011929639829/.000931967156 nMgy conditional prior.
Pixel SBF rms .0019691/.00055037 nMgy, variance ratio
.01052154/.000821963 to formal noise. For frozen coadd-equivalent
.04--.20 cycles/pix (CCD .06919--.34594), approximate P0 sqrt(F)
.80414/.07049 if white amplitude known, .76527/.06681 if jointly
estimated constant noise via Schur complement. For exploratory
lower cuts .02 and 0 (DC excluded), known-noise ratios
1.61319/.16559 and 2.05850/.23469; unknown-noise
1.55755/.15893 and 1.99851/.22639. Low k exploration NOT a
proposal to tune fit on data. No calibrated detection probability
or exclusion, conditional forecast not strict upper bound. Bare
PSF radial power annulus width .01 centered at k=.0692/.10/.15/.20
approximately .23288/.07978/.01140/.001342.
Recommend pause expensive CCD modeling until population LF grid
and ideal sensitivity refined; if proceeding, use fixed source-mask
catalog and empirical PSF validation then end-to-end null/injection
tests, not just differential response. No science adoption, distance,
limit or photometric changes. Documentation only.


### PARSEC/COLIBRI population feasibility pipeline (before real grid)

CMD 3.9 access from reviewer failed (HTTP502 and container DNS failure);
no actual models retrieved yet. Request unmodified isochrone tables and
separate official LFs, PARSEC1.2S + combined COLIBRI S37/S35/PR16,
Kroupa, Av=0, SDSS AB proxy only, logAge 7--10.1 by .1,
MH -2.2--0 by .2, 384 expected grid points. Official CMD help 3.8
documents int_IMF differences as counts per initial solar mass and
LF counts per bin per initial solar mass.
https://stev.oapd.inaf.it/cmd_3.8/help.html
https://stev.oapd.inaf.it/cmd_3.8/photsys.html
No confirmed BASS filter option, no passband correction yet.
New headless script reads original CMD isochrones, preserves input hash,
rejects changed headers, noncontiguous SSPs, nonmonotonic IMF, invalid
magnitudes and off-grid groups. Header token check not full parameter
provenance; user should preserve submission settings. Counts from
adjacent int_IMF differences, no invented endpoint mass contributions.
Integrate L and L^2 analytically with magnitude linear in int_IMF;
compare trapezoid and derived binned LF (.05/.025 mag, -15..20).
Record omitted counts, errors, phase contribution and cross-phase
intervals separately. Write derived .05 mag g/r LF NPZ plus JSON.
No independent official LF comparison until original LF received.
Compare to verified 25 arcsec gr color using full annular covariance,
2sigma screen only (not calibrated inference). Quantitative SCORPIO-2
age/MH/SFH constraints not available; no spectral prior or hard age cut.
Explore young (<1 Gyr) + old (>=1 Gyr) mixtures with fixed initial mass
fractions .001/.003/.01/.03/.1/.3/.5, combine moments before ratios.
Recompute homogeneous Gaussian Fisher forecast with fitted constant
white noise, frozen reports and actual CCD PSF, fixed and two labeled
exploratory low-frequency ranges. Not a detection limit.
Previous report-derived forecast: in fixed band P0 sqrt(F)=3
requires Mbar_r <= -3.08453/-5.85259 for 4.5/16.1 Mpc;
exploratory .02 coadd-equivalent lower cut -2.21426/-4.98232;
all low frequencies except DC -1.86304/-4.63110, optimistic.
No model results or distance adopted. Synthetic tests added, not yet
run in user's environment. No changes to frozen photometry.


### First real CMD 3.9 population grid: completeness and sensitivity audit

padova-isochrones.dat 32825932 bytes SHA256
c71d58e9ee82f8e3860079bc267d0417f33289fa5817965edd6fe75b9379ae4a;
padova-population-sbf.json 1195624 bytes SHA256
431c61fb647f6b440858319d1d9049bcc117a9b920b69c0b69376128b4ba304f.
117499 rows; 341 groups (31 ages 7.0--10.00001, 11 metallicities
-2.19174-- -0.2), upper age 10.1 and MH=0 not returned; 43 missing
from server. Actual header PARSEC1.2S + COLIBRI S37/S35/PR16, thermal
pulses included, Reimers .2, SDSS ugriz, YBC, O-rich dpmod60alox40,
C-rich AMCSIC15, Kroupa canonical binary-corrected. AB confirmed
from CMD photometric-system documentation, not substring "ab" in
header (could match "tables"). Av and thermal pulse resolution not
independently recorded. All four frozen report digests verified.
297 successful groups; 35 rejected for small reversals, 9 for extreme
magnitudes. All 35 have one TP-AGB internal reversal; max negative
Mini -4.769e-7 Msun, int_IMF -4.4e-9. 180 faint (>50mag) rows
in 14 groups all label8, range max g136.544 r105; no automatic
physical interpretation. Independent re-integration with cumulative
maximum int_IMF (max correction 4.4e-9), original order, no row
deletion, accepts all 341 conditionally. Prior 297 colors and r Mbar
agree to <9e-16 mag; moments relative differences <5e-16.
51 compatible SSP unchanged; logAge9.1--10.00001, Mbar_r
min/p16/median/p84/max -1.790258/-1.227909/-1.098217/-.933202/
-.076634. Brightest logAge9.2 MH-1.4 gr.347411, TP-AGB L2
fraction .533742; fixed SNR 1.255862/.118082 near/far; exploratory
all low 2.885801/.390654. No 3-sigma forecast SSP in any range.
Not a measured lower age limit. Corrected 220 young/121 older SSP,
186340 pairs across seven fractions, 45693 color compatible,
4916 near/61 far fixed forecast SNR>=3. Counts are grid occupancy
not probability. At f=.001/.003/.01/.03/.1/.3/.5 compatible
11487/11565/10374/7351/3388/1103/425; near counts
262/1084/1932/965/633/35/5, far 0/14/13/34/0/0/0.
Brightest mixture Mbar -6.728582 (10 Myr MH-.2 and logAge9.80001
MH-1, f=.03, gr .340321, young r light .530349), near/far
fixed SNR 10.668999/4.689206. All far SNR>=3 require young
component <100 Myr. With young >=100 Myr near 34 and far 0;
add equal metallicity no near or far. Equal metallicity alone near
499/far6. These are exploratory conditional restrictions, not
spectroscopic constraints. For 297 prior SSPs max .025mag LF
vs linear-magnitude direct Mbar difference .006364 mag, but
endpoint trapezoid vs direct max 1.51658 mag (r compatible max
.99819). 232 label9 logL=-9.999 markers in original file;
CMD FAQ confirms intentional dark points at TP-AGB ends and gaps.
Independent omission of all label9-adjacent intervals (sensitivity
only) yields 57 compatible SSP, Mbar range -1.790069 to -.076634,
51393 compatible mixtures, near/far 5068/31, maximum individual
Mbar change 1.4179 mag. Endpoint trapezoid variant gives 50 SSP,
43292 mixtures, near/far 4814/59. No adoption until official LF
cross-check, age/MH/SFH constraints, filter transform and stochastic
sampling. No full CMD LF supplied. New script restricts small
reversals to observed TP-AGB tolerance, retains faint points only
in observed phase/range, records audit and marker-omission sensitivity,
adds conditional mixture subset counts. No changes to prior data.
New tests not yet observed. Source:
https://stev.oapd.inaf.it/cmd_3.9/help.html
https://stev.oapd.inaf.it/cmd_3.9/faq.html
https://stev.oapd.inaf.it/cmd/photsys.html


### Expanded population grid v2: report-level independent verification

padova-population-sbf-v2.json 1795653 bytes SHA256
cd4674eb2f654a2b71ae0db877cdf8db10b2d20c6ff0ce303b6a09e4771515fb.
New source recorded as 37070449 bytes SHA256
d1d9c55afd6ab40bc2fcc6661cd47e54e5e9f04be7755cec624d5d51cdf04817.
Reviewer has only older original isochrone file (32825932 bytes,
digest c71d58e9...); new source not supplied. Thus no independent
integration of new raw grid or verification of its IMF reversal.
All four prior report bytes independently hash-match. 383 successful
SSP, missing logAge7.9 MH0, rejected for monotonicity tolerance;
do not relax before inspecting actual row. 41 reported backwards
intervals and 185 extreme faint rows among accepted SSPs. 297 common
SSPs with v1 report differ max .000263075 mag gr and .00233739 mag
r Mbar, consistent with regenerated rather than identical grid.
Recompute all colors/Mbar from saved moments max abs residual
1.39e-17/5.56e-17 mag. Independently recompute 9 Fisher thresholds
using frozen CCD PSF and report inputs: SNR error <1.2e-11.
57 color-compatible SSP, ages log9--10.10001, Mbar r min/median/max
-1.7906743/-1.0806503/+0.4536860. Max SNR fixed near/far
1.2562583/.11812696, exploratory all low 2.88644835/.39079295.
No compatible SSP reaches 3 in any frequency band. 
239 young x 144 older x7 =240912 mixes, independent recomputation
58436 compatible, 7035/121 fixed SNR>=3 near/far, 2651/0 >=5.
Counts by fraction .001/.003/.01/.03/.1/.3/.5:
compatible 13882/14246/13223/9795/4854/1758/678;
near 414/1581/2626/1386/976/47/5; far 0/34/21/66/0/0/0.
All 121 far models require logAge=7 exactly (lower grid boundary),
MHyoung -.6--0, logAgeold 9.2--10.10001, f=.003--.03,
young r light fraction .2402823--.5693515, median .3928559.
Brightest Mbar -6.80293286, young 10Myr MH-.2, old log10.10001
MH-.4, f=.03, gr=.3350531, r light fraction .5693515,
fixed SNR 10.82338/4.84484. Not inferred physical parameters.
Conditional subsets: young>=100Myr 34588 compatible, 45/0
fixed >=3; same metallicity 4892 compatible 628/12; both 2870
compatible 0/0; young light <=10% 36626 compatible 963/0.
45 near models with young>=100Myr: logAge8--8.3, young MH
-2.19174-- -1.8, old MH -1.4--0, young light .20555--.53239.
Independent label9-adjacent omission sensitivity: 63 compatible
SSP, Mbar range -1.790485--+.453686; 65667 compatible mixes,
7339/78 fixed >=3. All 78 far still logAge7 and young light
.240339--.446391. Max individual r Mbar shift 1.838631 mag,
endpoint trapezoid 1.516583 mag. Counts are not probabilities.
Next require new raw expanded isochrone file, official CMD LF,
verify actual young end of grid and passband, constrain 10Myr light
fraction from matched aperture spectroscopy and GALEX image-level
photometry. Do not use NED catalog UV as matched aperture limit.
No inference of age, distance, SBF detection, calibrated exclusion,
or numerical photometry change. Documentation only.
