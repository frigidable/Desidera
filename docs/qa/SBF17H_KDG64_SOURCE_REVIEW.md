# SBF17H / KDG64 source-level review

Offline audit from exact SBF17E and SBF17F receipts: 482 contributors,
169 unreferenced PSF detections, 41 within the seed Re=66.6 arcsec,
q=0.65, PA=22.3 deg ellipse. Original mask reproduced on common
guarded target support (336013 pixels); PSF+reference control 745108;
reference-only 962455. Thirty-two retained two-band high-pass maxima
at a provisional contrast threshold of 8 empirical MAD units, not
calibrated S/N or independent contaminants. Offline review ZIP holds
CSV, all 41 central PSF rows, prioritized retained cores and disk-shell
signals, source images, algorithm and hashes. No membership conclusion.

SBF17H joins these audit identities to the original local Tractor FITS
and includes all additional catalogue rows with centers inside 150
arcsec (excludes explicit target counterparts). Verifies input receipt,
originals before/after, contributor identities and review manifest.
Exports raw optional columns, observed and extinction-corrected
catalogue AB magnitudes only for positive flux and IVAR, marginal
astrometric significance only for finite measurements with positive
IVAR, and missing-column inventory. Never uses catalogue astrometry
or type as automatic membership. Color-magnitude and astrometry plots
when matplotlib available. No Gaia query, new acquisition, model
fit, photometry, production mask, or SBF distance. Review ZIP is a
separate diagnostic artifact, not committed to git.
