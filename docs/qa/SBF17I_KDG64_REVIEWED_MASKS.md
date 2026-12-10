# SBF17I / KDG64 source-reviewed mask sensitivity

SBF17H local metadata return: 493 catalogue records, 482 original
contributors; all requested columns present. 41 inner primary
unreferenced PSF records, 16 with FRACFLUX >1 in both g and r,
versus 8 of 125 outer primary unreferenced PSF records. These are
blending diagnostics, not member classifications. 22 Gaia-linked
rows, 20 with at least one absolute marginal proper-motion significance
>5. No Gaia quality/astrometric covariance calibration.

Offline SBF17I decision archive: exact original mask replay.
Central protection of 41 unreferenced PSF contributors within frozen
seed Re=66.6 arcsec, q=0.65, PA=22.3 deg; 17 compact candidates selected
outside seed Re, primary, unreferenced extended, r<=22, both FRACFLUX
in [0,0.15), core contrast >=12 empirical MAD units, 0<shape_r<3 arcsec,
and usable core fraction >0.5. Radius stress x1.5 for those candidates
and referenced masked sources with r<19 (28 total). These are explicitly
development sensitivity screens, not physical membership or calibrated
wing masks. Enlarged disks from sources outside original contributors
not included.

Geometric guarded area retained: original 32.63%, PSF/reference 72.36%,
central protection 77.16%, compact screen 75.00%, radius stress 71.23%.
Within seed Re: 0.42%, 60.62%, 95.88%, 95.88%, 94.00%.
The latter three recover all pixels within 30 arcsec. Output offline
archive contains masks, decision records, diagnostic figures, script
and hashes; no science adoption.

New --mode reviewed requires --decision, --scene, --metadata in addition
to existing arguments. Verify receipt lineage, source identities,
native coordinates and exact mask replay. Repeat native g/r fixed
and constant ellipse fits with unchanged sky, kernels, split, bounds.
Compare fitted parameters and residuals, not raw fit score across
different supports. Export float32 model arrays for visual inspection
and observed/model/residual PNG when matplotlib available. These are
not SBF-ready residuals. Native FITS remain unchanged. No new download,
production mask, flux adoption, distance, or main branch changes.
Tests and real local execution pending.
