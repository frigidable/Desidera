# SBF-10A — joint GLS evidence export (experimental)

The historical SBF05A driver now accepts an explicit `--evidence-output PATH.npz`.
Without this option the numerical path, random stream, JSON schema and estimator
are unchanged. With it, the original fit additionally exports all per-brick
null and mixed spectra (both masks), the independent template draws, observed
spectra, noise expectations, training/holdout split, the 16 design matrices,
raw and shrunk covariance matrices, physical and unconstrained held-out fits,
and conditional linear parameter covariance. The sidecar contains numeric
and Unicode arrays only; load with `np.load(path, allow_pickle=False)`.
The JSON links its SHA256. Existing files are not overwritten. A failed
write may leave an incomplete new output; do not adopt such a receipt.

The independent `sbf_joint_statistics` module uses whitened, column-scaled SVD
to replay the signed GLS and distinguish conditional linear covariance from
empirical holdout covariance. It checks the fit census, template mean, sample
split, shrinkage, design, constraints, objective, and summary statistics.
It does not independently re-optimize the constrained fit or calibrate its
coverage. No p-value, distance, or correction is produced. Validation spectra
are conditional Gaussian surrogates, not independent astronomical data.
Missing cross-brick covariance and uncertainty in the noise/scene/templates
remain unresolved.

For a replay of the original 128-draw/96-template run, use the exact original
input ZIPs verified by the historical driver:
```powershell
python scripts/benchmark_bk5n_sbf05a_joint.py --sbf-inputs <original-input.zip> --psf-audit <original-psf-audit.zip> --draws 128 --templates 96 --output <new-report.json> --evidence-output <new-evidence.npz>
```
The legacy archive is not modified. The exported matrices must be compared
against the archived result before claiming replay. If the original input
hashes cannot be recovered, keep the stage blocked. Export is explicitly
opt-in and does not download data.

Next gate: signal-dependent calibration of bias, coverage and PSD-boundary
frequency, including null/weak-g cases and model-specific ratios; preserve
separate training and test draws. No diagonal substitute or inference from
condition numbers. No science adoption until independent data and calibration
gates are met. This change has no GUI or production integration.
