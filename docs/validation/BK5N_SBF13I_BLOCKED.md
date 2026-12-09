# SBF13I — targeted blocked-source enclosure

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows of
SBF13H 7491afb passed. Reopened actual SBF13G receipt and B/A
return evidence plus SBF13B source-only fits; frozen input hashes
verified for G and B. No new image downloads or scene changes.

3233: e=.999332..., q=.000333991, n=1, Re=13.073073 arcsec,
distance to mask bounding rectangle 913.167576 pixels. Do not
round ellipticity or render its unresolved minor axis. For any
native pre-PSF pixel contributing to either mask, the finite
31x31 nonnegative PSF and half pixel extent imply distance >=
d_rect-hypot(15.5,15.5); local affine Jacobian min singular value
and q<=1 imply elliptical radius >=17.8615972523 Re.
Analytic infinite Sersic normalization yields per-pixel flux upper
bounds g=3.273314711e-15, r=2.548969334e-10 nMgy, including full
catalogue flux. Convolution with unit positive PSF preserves
the bound. In exact arithmetic, mean projection is contractive:
P_bin(error) <= NFFT^2 sum(error^2)/(Nmask Nmode); also
<=4(sum(abs(error)))^2/Nmask. Apply minimum of these.
Using actual mode counts (1652,2284,2996,3628,4268,4924,5628,6244)
and previous source-only templates, sufficient min G to ensure
each auto <=.001 source-only in every row/bin:
g 4.283e-19, r 3.334e-11 nMgy/pix across masks. Actual min G
not available here and must be checked on local images. Not a
bound on real catalogue artifacts or unmodeled wings.

3675 DEV: last global L1 .000574738 exceeds .0005 criterion;
actual retained-mask relative L1 order8->16 is 2.86–3.25e-14.
Only integrate preimage of retained masks under the actual
finite 31x31 PSF; no integration of irrelevant central cusp
needed if outside preimage. Subcell bounds use triangle
inequality on transformed elliptical radius, monotonic profile;
16x16 and 32x32 nested enclosures, Gauss-Legendre orders4/8.
Positive convolution transfers lower and upper bounds to retained
pixels. Mean-projected spectral error envelope via Parseval and
triangle inequality as above; combine with fixed prior coherent
noncentral spectrum and remote bound by Minkowski. Also report
paired +/- DEV sensitivity, no actual subtraction. Numerical
enclosures are not directed-rounding certified intervals; no
upper bound on true flux/geometry errors or on prior model
rendering errors.

Executed actual-receipt preflight, 1600 synthetic offset pixels
(x=8..47,y=-20..19) using exact DEV catalogue morphology:
nested enclosure pass, width relative to quadrature .00797923,
order4/8 relative L1 3.42268e-13; independent random 512-square
error field seed1310 satisfies spectral bound, maximum actual
over bound .00819578. Python compilation passed. Full actual
driver requires original SBF01 pixel arrays; not executed here.
Local driver SHA256 b1d533c8ea3025abb6fee694afdf29766e3261d18a58c6411777b15034f9fc23.
Preflight receipt BK5N_SBF13I_preflight.json SHA256
cd1404012152e015100f258b133826610ec96b300b0fe9c7674d83806866c6c6.
New regression tests prepared; CI pending.

Run:
python scripts/benchmark_bk5n_sbf13i_blocked.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --extended BK5N_SBF13G_extended.json --output-dir EXISTING
Return BK5N_SBF13I_blocked.json. No new directories or masks.
Next compare completed morphology hypotheses against SBF13B
source-only response, then address missed-source completeness
and photon noise. Central SER remains diffuse counterpart
candidate, no identity or distance adopted.
