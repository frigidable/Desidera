# SBF17E / KDG64-03 mask failure audit

SBF17D return CRC and member SHA256 independently checked. Member
ec52332f8b8e47664390db25bdb7e7facb5f654e6e8b9999e3dd9677b6a7e34b
(298973 bytes), commit 702c7bc480d35d678a083586dc49ca46c30762ae.
241.8744 s, tracked clean according to receipt; original FITS not
available to remote reviewer. PARTIAL_OR_BLOCKED. 988604 common
pixels, 336013 retained (33.9886%); 0 pixels inside 30 arcsec,
1196 inside 50 arcsec. Four fits converged but unphysical conditional
magnitudes: free const g=15.94075 r=11.29339, free plane g=15.94510
r=11.34028. Fixed geometries also hit bounds. Free optimizer
active_mask missed near-bound g n and r I0. Only 43 training/5
holdout blocks. Do not adopt photometry, geometry, SBF or distance.

218 sky blocks across 3 contributing bricks, 953029 safe sky pixels.
Constant sky CV MAE g=7.723864e-5 r=1.695286e-4 nMgy/pix;
plane g=7.919953e-5 r=1.874535e-4; constant preferred as provisional
control only. Empty-aperture statistics not measured.

Next: exact replay of previous support hashes and radial counts on
unchanged original local inputs. Decompose native validity, primary,
bright veto, catalogue unions by primary and reference/type. Report
individual source overlaps (not additive) and counterfactual retained
area by radial ring/quadrant. Counterfactual masks are never adopted.
No relaxed mask is claimed to recover galaxy light. A G reference is
a catalogue category, not a validated membership decision. The near
bound audit uses 0.001 of fitted log parameter span as a diagnostic
threshold, not a universal calibrated quality cut. New scripts/tests
require CI and local pixel execution.

Run with existing cache, no network acquisition:
python scripts/sbf_benchmark_mask_audit.py --input KDG64_DR11_RETRY.zip --psf KDG64_DR11_SCENE_PSF_RETURN.zip --geometry KDG64_GEOMETRY_RETURN.zip --cache EXISTING_CACHE --output KDG64_MASK_AUDIT_RETURN.zip

Return ZIP includes JSON and compressed pixel-aligned diagnostic masks.
No new branch, production changes, or SBF inference.
