# SBF closure programme — 15A discrete library, 15B physical profile

Status: science HOLD; no adopted distance. SBF14G CI both passed.
Stop iterative minor audits unless they change the adoption decision.
BK5N may finish with a scientifically valid NO_DISTANCE if the
profile or validation cannot identify a bounded stellar distance.

## 15A executed offline

Reconstructed 105 strict old PARSEC SSPs x three endpoint prescriptions
and 42 complete old MIST SSPs, using pinned original CMD, C3K, MIST
and historical audited helper sources. Total 357 weighted measures,
129758 flux/weight nodes including alternative endpoint repeats.
All first and second moments reproduce prior native/hybrid receipts,
maximum relative difference 1.9984014443252818e-15.
All joint monomials g^(k-j) r^j, k=1..4, j=0..k saved.
Flux at 10 pc in AB zero-point relative units; observed nMgy
F_b = .1 D_Mpc^-2 10^(-.4 A_b) f_b.
MIST is BASS/DECam hybrid, not pure BASS; earlier flags/cuts preserved.
Trapezoidal IMF mark representation, higher-order quadrature and
stellar-evolution systematics not independently validated.
At illustrative D=4 Mpc (not an estimate or a TRGB constraint),
effective single-flux magnitudes for third/second r luminosity moment:
PARSEC 25.35970–25.59374, MIST 25.50744–26.11200;
sqrt(fourth/second) PARSEC 25.19304–25.44655, MIST
25.32217–25.94779. These are moment-weighted equivalents, not
individual magnitude bounds or actual image-level skewness.
External evidence archive BK5N_SBF15A_STELLAR_LIBRARY.zip SHA256
9af6154690add05e313e2e88a237950c7ac32451dbe51f4efebaaaf0c4829adf.
Reconstruction source benchmark_bk5n_sbf15a_stellar_library.py SHA256
e0cfdf898670b76060c533816fb83953fd01aea1323c11e183378f05b9287070.
Run --root EVIDENCE --output NEW.zip with frozen inputs and checkpoint
archive. Historical checkpoint SHA recorded in receipt, helper hashes
recorded; exact source moment parity independently checked.

## 15B prepared and locally unit-tested (actual pixels pending)

External executor benchmark_bk5n_sbf15b_physical_profile.py SHA256
79574391b679a41744189f8cae53c6a1cb202814da3a580f44e0f8036eabb973.
Use ONE common stellar density traced by frozen intrinsic r galaxy
model. No independent multiplication of stellar rates by g and r
smooth profiles. For each measure with intrinsic first moment S_r
and covariance Q, per unit D^-2 and unit intrinsic observed r flux
the raw pre-PSF moment coefficients are
.1 * (Qgg*a_g^2/a_r, Qrr*a_r, Qgr*a_g)/S_r.
Predict g model light from same measure and report g/model ratio;
do not add undocumented color uncertainty or use as likelihood.
Exact finite linear-convolution covariance by lag summation and
masked mean-projection correction, not a Monte Carlo template.
Independent brute-force 16x16 test max error 4.9960e-16; native
31x31 PSFs, 128-square synthetic rate map with 64 nonzero rate
nodes and two masks, max error 1.734723475976807e-18.
Two-column NNLS analytic solution versus scipy NNLS max
coefficient error 8.88178e-16. Population census exactly
16695/2625/809/143 (PARSEC/MIST/MIST color/MIST color+V).
All four libraries and 34 distance grid points tested in profile
plumbing on previous band-normalized design, NOT physical result.
Mixed chi2 no larger than pure in test. New exact uniform transfer
must reproduce frozen 13A response on real masks before use.
Eight reference covariance configurations, L32 cosine noise
per brick, free nonnegative common normalization; distance grid
2–10 Mpc step .25 plus D=infinity; uniform rank-one source color
0,.5,1,1.5,1.75,2,2.5,3 mag. Fixed stellar distance plus
profiled source and sky amplitudes. Keep population IDs and predicted
g/model ratio. No actual source amplitude bound, no additional
photon noise term, no joint physical light allocation of uniform
extra sources, no confidence intervals. Entire frozen intrinsic
r light assigned to stellar population; external excess uniform
source mean removed in expectation. Associated sources would
require explicit positive light allocation and spatial profile.
Full original SBF01 pixel archive only on local machine.
No source images, photometry, masks or production changes.

Run (standalone executor delivered externally pending validation):
python benchmark_bk5n_sbf15b_physical_profile.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --response BK5N_SBF13A_RETURN.zip --library BK5N_SBF15A_STELLAR_LIBRARY.zip --output-dir EXISTING
Return BK5N_SBF15B_RETURN.zip.

## Adoption gates

1. Physical spectral profile: exact response and parity, shared stellar
density, finite distance and competing contaminant fits; report
infinite-distance limit and both raw and color-selected libraries.
2. Joint forward inference: discrete stellar mark process, mixed
contamination including associated light, image-level peak/moment
statistics. Calibrate on independent banks with parameter fitting
and a predeclared joint test. Include photon noise/IVAR and
sky-transfer uncertainty, avoid double counting. Require bounded
distance interval robust to admitted nuisance models; if not, HOLD
or NO_DISTANCE rather than further tuning BK5N.
3. Independent galaxies with external distances, with distance
references withheld from fitting; calibrate coverage and biases,
not a forced BK5N agreement. Validate domain of applicability.
4. Production integration only with explicit abstention, uncertainty,
diagnostic report and reproducible configuration. No automatic
distance based solely on a PSF-like spectral excess.

No TRGB distance used in fitting. Acceptance tolerances for external
sample coverage and systematic bias to be set before validation,
not after inspecting outcomes. No merge to main.
