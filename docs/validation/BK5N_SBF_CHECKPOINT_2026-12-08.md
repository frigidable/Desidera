# BK5N SBF research checkpoint — 2026-12-08

**DIAGNOSTIC_NOT_ADOPTED / SCIENCE HOLD.** No new image measurements, empirical gain correction, distance, or production calibration are adopted. This record supersedes observational interpretations based on rounded SBF-09A/B/C summaries, not their underlying archival evidence. The repository numerical core and GUI are unchanged.

## Evidence and reproduction

The research scripts are in [`scripts/bk5n_sbf`](../../scripts/bk5n_sbf/README.md). `evidence_manifest.json` gives exact SHA256 digests and byte counts for the external evidence. Store the evidence outside the Git checkout (for example, in the existing BK5N galaxy project). Do not commit original FITS, downloaded population grids, C3K spectra, or generated audit results. Preserve source bytes and the original local project, including `bk5n-sbf01-native-inputs-20261207T113216610453Z.zip` and `bk5n-sbf04d-source-inputs-20261207T123536599526Z.zip`; these two are not included here. Historical scripts and the original ZIPs remain available unchanged in the evidence bundle. SBF06E v3 is the canonical `benchmark_bk5n_sbf06e.py`; earlier versions are historical.

## Stage ledger

| Stage | Evidence | Status / limits |
| --- | --- | --- |
| 01–04 | Local native inputs and source archives | Not replayed in this checkpoint; preserve externally |
| 05A | `BK5N_SBF05A_joint.json` | Joint conditional PSD GLS; 16 configurations, 128 draws per brick, 96 templates; no adopted measurement |
| 05B2 | `BK5N_SBF05B2_nonlinear.json` | 32 target-only nonlinear fixed-geometry injections; not production shared-free solver replay |
| 06A | `BK5N_SBF06A_distance_closure.json` | 64 proxy distance rows, 16 unique r estimates; CFHT proxy not native BASS |
| 06C/D | Pilot / moment audit JSON, pinned source scripts | Old-SSP native BASS; endpoint IMF and atmosphere limitations |
| 06E/F/G | CMD and native archives, audits | 270 physical SSP, 810 system-specific tables; strict 111 native SSP (105 old/intermediate), incomplete AGB coverage; no adopted calibration |
| 07A | Phase audit JSON | RGB dominates optical second moments in strict PARSEC grid; counterfactual phase perturbations not physical calibrations |
| 07B | Diagnostic archive and control audit | Archived controls reproduced; PR16 rejected, S35/S07 missing parseable header in live v3; alternative grid BLOCKED, no physical conclusion |
| 08 | MIST return archive and audit | 77 sampled SSP, 66 with complete selected evolutionary coverage, 42 old/intermediate; hybrid BASS/DECam, not pure native BASS |
| 09A/C | Archived model closure and r audit | Historical rounded observation ranges superseded by exact 05A rows |
| 09D | Exact joined audit and script | 16/16 exact r amplitude and SD matches; central moment closure fails for tested bounds; joint likelihood BLOCKED |

## Current scientific results

The full SBF05A JSON confirms that 12/16 unconstrained solutions are non-PSD and their constrained estimates are on the PSD boundary (rho=1 to numerical precision); four interior rho values lie between 0.83049 and 0.95482. The increase in the conditional objective chi-square is at most 1.43213. Near-unit correlations are not evidence for intrinsic stellar correlation. The recovered joint table extends and replaces earlier rounded ranges. For the 16 correlated configurations:

| Quantity | Minimum | Median | Maximum |
| --- | --- | --- | --- |
| Pgg (nMgy) | 0.00099850 | 0.00158582 | 0.00214042 |
| Prr (nMgy) | 0.01253075 | 0.01542100 | 0.01718505 |
| Pgr (nMgy) | 0.00386392 | 0.00473874 | 0.00543648 |
| Pgg/Prr | 0.063888 | 0.101444 | 0.125824 |
| Pgr/Prr | 0.252761 | 0.315772 | 0.353167 |
| intrinsic fluctuation g-r (mag) | 2.184392 | 2.418259 | 2.920246 |
| Pgg / conditional validation SD | 0.712 | 1.041 | 1.460 |
| Prr / conditional validation SD | 3.526 | 4.387 | 5.754 |
| Pgr / conditional validation SD | 2.404 | 2.920 | 3.359 |

These ratios are not calibrated detection significance. All scenarios are correlated. For every one of the 13 model groups in the archived SBF09A calculation, all 16 exact central auto- and cross-ratios separately fall outside the conservative group bounds. The theoretical bounds assume common stellar selection and compatible normalization. This is **not statistical rejection**: no full spectral or parameter covariance or per-draw results are present in the returned JSON. Do not reconstruct a covariance from marginal SD or a condition number. The injection fiducial matrix is [0.003, 0.012, 0.0045] nMgy (rho=0.75); the conditional Monte Carlo is not calibrated across the full signal space.

For the illustrative 12 Gyr, [M/H]=-1.6 native BASS pilot, the exact central conditional distances are 5.896–8.632 Mpc (gg), 3.817–4.470 Mpc (rr), 4.951–5.872 Mpc (gr). These are not independent distances or confidence intervals. The model scale at 3.72 Mpc is a units convention, not an adopted TRGB fit. The diagnostic relative field gain if r is held fixed is 0.464–0.651; this cannot identify which channel is biased. In SBF05B2, incremental power recovery is 1.00008–1.00230 across three channels and two denominator policies. The fixed-geometry, fixed-mask, target-only test does not support strong suppression by that particular refit, but does not rule out production selection, scene, sky, or transfer biases.

Population closure: strict PARSEC native BASS and diagnostic MIST hybrid bounds are below the observed central fluctuation color even after exact row recovery. MIST fills missing TP-AGB space and allows some models to meet HSC integrated color; it does not close the central multi-band moments. The hybrid uses DECam fallback for some atmospheres; evolutionary tracks, IMF and bolometric corrections differ. SSP mixtures are linear in first and second moments, not magnitudes. Model bounds and envelope comparisons are not likelihoods. TRGB is external validation only; do not select SSPs to match it. The historical pilot used 3.72 Mpc as an illustrative reference; the later literature reconciliation uses 3.71 ± 0.10 Mpc for BK5N. Do not silently rewrite historic reference normalizations.

## Next gates before production integration

1. Recover original SBF05A/SBF05B2 fit scripts, spectral covariance, templates, validation samples and input hashes. Map local pipeline revision and exact input provenance. Preserve PSD and unconstrained solutions separately.
2. Build an independent covariance-aware likelihood and calibrate constrained estimator coverage over signal strength, rho, cross-channel covariance, and relevant contamination/noise cases. No diagonal-covariance substitution or boundary-based detection claim. Account for overlap of bricks and alternate configurations.
3. Audit production end-to-end transfer including geometry/sky/source selection and frequency dependence (separate authorized science task); compare with fixed-geometry injection evidence. No arbitrary gain correction.
4. Validate native atmosphere coverage, IMF conventions, matched apertures and empirical calibration on independent galaxies. Adopt a distance only after calibrated uncertainty and explicit review. Keep GUI, CLI and database science-adoption gates unchanged until then.

Repository integration is a local reviewable evidence/code addition. Existing production tests and full CI must be executed on the actual checkout before claiming integration acceptance. No branch or remote commit is created by this bundle.
