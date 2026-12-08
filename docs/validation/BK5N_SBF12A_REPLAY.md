# SBF12A — frozen observational replay preflight

BLOCKED_MISSING_FROZEN_INPUTS / science HOLD. Both CI workflows for
SBF11B commit 44e08e3 succeeded. Actual SBF05A historical JSON verified
by SHA256, 128 draws per brick, 96 templates, seed 70501, 16 rows.
Inspection of seven available ZIP files and the original JSON found
neither arrays.npz nor kernels.npz at ZIP root. No real covariance
is accessible from the historical summary. Do not substitute SBF10E
synthetic metric or infer covariance from condition numbers.

The opt-in replay wrapper scans standalone ZIP files and JSON filenames
containing SBF05A under explicitly selected roots. Hashes are streamed,
matching is by exact SHA256 (not by ZIP name), and expected root members
are checked. It does not recursively unpack nested ZIPs. Scan errors
are recorded; absence in selected roots is not proof of global absence.
Two scanner fixture tests passed locally; the real preflight returned
exit code 2, no real replay executed. Preflight receipt SHA256
c118f65ffa74fdce712ed94ce0a4fbc94cbd9a3f9a17d2b700ef1356abfddff8.
The real preflight was executed before adding the optional retry tag.
New full CI pending.

Expected source SHA256:
- arrays.npz ZIP: aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8
- kernels.npz ZIP: 59166b2ecb6628f8782a090e89f86148f8e19f6600a36dd60885b7c40390662a
- archived SBF05A JSON: 5c8fe7f9d0af85c87e05c19f5274782ab06c3810c59d0c9454db2d125c341dd9

From the installed repository on the data-owning machine:

```powershell
python scripts/benchmark_bk5n_sbf12a_replay.py --search-root <BK5N-data-root> --search-root <Downloads> --output-dir <existing-output-dir> --execute
```

Use the current installed project Python. Without --execute only preflight
runs. With --execute and all frozen inputs available, run the unmodified
legacy calculation (128 draws, 96 templates) with SBF10A export, then
verify the receipt and compare every archived JSON field within the
existing verifier's tolerance. Return ZIP only after successful checks.
If execution or exact-reference comparison fails, preserve intermediate
files and logs; never declare success or silently switch estimators.
For another attempt choose a new --tag, not a new directory. No downloads,
branch creation, overwrite, new FITS photometry or TRGB fit.

Next gate: independent inspection of real returned covariance and
spectral design, compare legacy and convex solver, use independent
held-out null draws only for explicitly conditional diagnostics.
The historical null bank has only 64 independent holdout draws per
brick at each configuration (minimum finite rank 1/65); no calibrated
significance or joint nuisance/selection correction yet. No adopted
distance or continuous confidence set. Real image-level signal-dependent
calibration remains required.

## Local Windows preflight, 2026-12-08

Both exact-commit CI workflows for 9999075 completed successfully.
The user-provided terminal record confirms a fast-forward from f0d074a
to 9999075 (19 commits), with no merge conflict. The subsequent local
preflight scanned 2321 files with zero scan errors. Two frozen inputs
matched exactly: bk5n-sbf01-native-inputs-20261207T113216610453Z.zip
(arrays.npz) and BK5N_SBF05A_joint.json (historical reference).
The sole missing input is the PSF archive with SHA256
59166b2ecb6628f8782a090e89f86148f8e19f6600a36dd60885b7c40390662a.
No replay was performed. Status remains BLOCKED_MISSING_FROZEN_INPUTS.

Prior chat history identifies two plausible December 7 research archives,
BK5N_SBF04A_diagnostic.zip and BK5N_SBF04BC_diagnostic.zip, as containing
empirical PSF material. Neither archive's actual bytes or required
SHA256 were recovered in this session; these are retrieval leads only.
Retrieve and hash the original archive, not a repacked version. If
neither matches, locate the exact input from the SBF04F/05A conversation.
Earlier November PSF products are not verified substitutes. No need
to repeat the broad local scan until a new candidate is retrieved.
For a successful retry use a new output tag (e.g. BK5N_SBF12A_retry1)
to preserve the previous blocked receipt. No new images, PSF selection,
or science adoption.
