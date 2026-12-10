# SBF17L / KDG64 compact central source control

SBF17K: 129.03 s, 3 evaluated splits; manifest and four available
parent digests verified. Core-aware Sersic fits remove the broad
10--30 arcsec negative residual (B16C 10--20 arcsec g/r -0.38/-0.50%).
Positive 0--5 arcsec excess remains. Monotone model has no meaningful
holdout MAE improvement in B16C/B8A; B8B MAE ratios 1.65/2.23 and
intrinsic central intensity 32/69 times Sersic. Reject that model family
as presently implemented; rank alone insufficient for core stability.

Offline native visualization arrays: strongest smoothed positive
residual in both g and r at east=-0.436,north=-3.757 arcsec; Tractor
OBJID 3208 position east=-0.393,north=-3.752, SER, Re=1.393 arcsec,
no reference ID. Peak offset ~0.043 arcsec on pixel grid, not astrometric
precision. Source-centered 5 arcsec signed residual flux range
6.298--6.928 g, 23.124--24.496 r nMgy; corresponding AB g=20.40--20.50,
r=19.03--19.09, g-r=1.37--1.41. Not deblended flux or membership.

Next: exact replay of all core Sersic baselines; fixed training-derived
ellipse per fold; preserve all pixels/mask, sky, PSF and accepted tiles.
Fit diffuse Sersic profile plus nonnegative source flux independently
per band with same soft-L1 training objective. Fixed source center;
point and circular Gaussian intrinsic sigma 0.7,1.4 arcsec (diagnostic
choices), convolve with verified native PSF. Compare same heldout
blocks and source-centered residual apertures; report template support,
rank, condition and bound proximity. Flux bound 1000 nMgy is a
numerical guard, not a scientific prior. Source was selected after
looking at residuals; reused folds are not independent validation.
No automatic selection, physical classification, SBF mask or distance.
Visual arrays and PNGs only; new code real run/CI pending.
