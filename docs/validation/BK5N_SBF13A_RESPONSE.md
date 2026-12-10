# SBF13A — contaminant closure and response-identifiability preflight

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for SBF12K
aea154e succeeded. Actual SBF12I receipt and population libraries
reopened, all four frozen SHA256 inputs checked. Executed separate
closure calculation for 16 central observed fits (cosine L32), same
16695 PARSEC and 2625 MIST rays and nested 809/143 subsets.
For Qtotal=Qstar+Qcont with both PSD, identical spatial responses
and Rmin=min(Qstar_gg/Qstar_rr), positivity of Qcont_gg implies
fcont_rr >= max(0,1-Robs/Rmin). These are necessary central-value
inequalities, not a measured contaminant fraction or a confidence bound.

| Library | Rmin | Necessary r contaminant fraction min/median/max |
|---|---:|---|
| PARSEC | .2879353360 | .704100/.725252/.842966 |
| MIST | .2224336290 | .616964/.644345/.796723 |
| MIST colors | .2260768161 | .623137/.650077/.799999 |
| MIST colors+V | .2338818932 | .635713/.661754/.806673 |

All 16 central Qtotal are rank one numerically (rho within 8e-16
of 1; relative smallest eigenvalue -5.14e-17 to 8.60e-17).
For exact rank-one Qtotal, any PSD summand has image contained in
image(Qtotal). All finite library stellar matrices are positive
definite: minimum 1-rho .0141218 PARSEC and .0290206 MIST.
Consequently the exact central rank-one matrix cannot contain any
nonzero such stellar summand. This is a mathematical central-value
closure, not an exclusion of contamination or stellar populations:
the fitted boundary can be induced by noise, and different spatial
templates invalidate the identical-response decomposition.

Executed external closure JSON BK5N_SBF13A_closure.json SHA256
744f9057f965634fb1becaec5babb6203a5c6052d54a18a073eb3c5ef235239f.
Source benchmark_bk5n_sbf13a_closure.py delivered with JSON; imports
prior standalone SBF12C audit. Input hashes inside receipt. No TRGB
used, no correction or population adoption.

## Prepared image-level response audit (actual driver not run)

Compute exact masked mean-projected expectations using existing
SBF05A expected_pair, same frozen target pixels, masks and kernels.
For uniform independent unclustered point sources before the PSF,
use stationary spectral response |Kg|^2, |Kr|^2, real(Kg*Kr^*),
weighted by 1/sqrt(convolved galaxy model). Kernels must be real
centrosymmetric and aligned; verify no circular covariance alias
for target mask extent and finite kernel support. Source parameters
are pre-PSF raw flux covariance (nMgy^2 per pixel), not calibrated
contaminant populations. For independent white delivered-coadd
photon variance c_b*galaxy_model_b, normalized variance is c_b.
This is a limiting response proxy (coadd gain, exposure transfer
and correlation unknown); no claim actual photon noise is white
or that it should be added to IVAR without double-counting.

Two masks, five nuisance columns (three source moments and two
white photon autos). Eight free-noise SBF12K reference statistics
with same old covariance and cosine L32 mean. Whiten and compute
normalized singular values, principal angles after removing shared
noise, fraction of each nuisance response orthogonal to baseline,
remaining stellar directions after removing all nuisances, and
signed omitted-variable GLS transfer. These are linear diagnostics,
not a physical PSD-constrained fit. No observed amplitude used to
choose templates. No new masks, imaging, or independent noise banks.

Driver and regression tests prepared, not yet executed on actual
pixel input. Next audit returned response geometry; separately
investigate source counts/completeness and effective photon noise
from exposure metadata. No nuisance amplitude bounds or distance
coverage yet. Do not introduce arbitrary contaminant corrections.

Run:
python scripts/benchmark_bk5n_sbf13a_response.py --sbf-inputs ORIGINAL.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --output-dir EXISTING

Return BK5N_SBF13A_RETURN.zip. Original data and main branch unchanged.
