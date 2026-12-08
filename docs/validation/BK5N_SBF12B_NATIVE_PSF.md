# SBF12B — recovery using frozen native scene PSF

DIAGNOSTIC_NOT_ADOPTED / science HOLD. User reports the original SBF04
PSF diagnostic archives are lost. SBF01 exporter
(src/lsbpipe/photometry/sbf_diagnostic.py) explicitly includes
target_g_psf_kernel and target_r_psf_kernel in arrays.npz. They are the
frozen native scene model kernels. The user's verified SBF01 archive
and original SBF05A JSON are available locally. Their actual kernel
arrays have not been inspected remotely. They are not assumed equal
to the lost SBF04 empirical kernels. Original SBF12A remains blocked.

The new opt-in script uses exactly those source arrays, without
renormalization, resizing, star selection, changing original FITS,
refitting scene models, or changing masks. Validate both existing
archive hashes and kernel shape, finiteness and normalization.
Reuse the SBF05A window, seed 70501, 96 response draws, 128 null/mixed
draws per brick and 64/64 split. The historical signed GLS metric
is retained; independent signed replay and convex SBF10C projection
provide complete alternative estimates and covariance evidence.
All 16 configurations compared with historical JSON for signed
amplitude, objective, holdout mean, covariance condition and physical
amplitude. Numerical matches are fingerprints only, not proof of
PSF identity or restoration of the original archive. Different
physical answers can also arise from the optimizer change.

The returned NPZ has explicit recovery schema (not SBF05A V1), native
kernels and hashes, spectra, templates, both covariance matrices,
design matrices, signed/physical fits and objective/gap arrays.
No fabricated original archive or bypass of SBF12A hash checks.
No inference of detection, population rejection, or distance.
No new observations. The two new fixture tests and real local
execution are pending at commit time. No actual recovered covariance
claimed until the user returns the receipt.

Run from installed repo with existing paths:
python scripts/benchmark_bk5n_sbf12b_native_psf.py --sbf-inputs ORIGINAL.zip --reference ORIGINAL.json --output-dir EXISTING

Return BK5N_SBF12B_RETURN.zip. No outputs overwritten. If native
kernels fail validation or historical fingerprints differ, preserve
the result and keep it as a separate PSF sensitivity case.
