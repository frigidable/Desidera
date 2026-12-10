# SBF13G — catalogue extended morphology hypotheses

DIAGNOSTIC_NOT_ADOPTED / science HOLD. No new image downloads,
source fitting, mask changes or adopted photometry. Original
SBF01/04D/12B and SBF13E receipt SHA256 pinned.

Prior source receipt contains 22 objects: nine REX, nine PSF,
two EXP, one DEV, one SER. Prior 3541 point hypothesis differs
from catalogue DEV, central SER 3540 possible galaxy counterpart
(not independently identified). Existing radial_models finite
template normalizes within 12 Re; for n=4 the missing analytic
infinite-profile fraction is .0271670 (24 Re .00551846; 48 Re
.000686611), n=1 only 3.78744e-8 beyond 12 Re. Use a separate
diagnostic infinite-profile analytic normalization; do not
change the production finite-component renderer.

For REX use circular exponential, EXP n=1, DEV n=4, SER
catalogued sersic n in [.2,8]. Axis ratio and orientation as
existing DESIDERA native morphology convention. Local WCS
east/north Jacobian at each catalogue position. This is an
analytic Sersic hypothesis, NOT an exact reproduction of Tractor's
pixel renderer, profile truncation, PSF or deblending. Integrate
pixels in a PSF-padded target window, no renormalization of cropped
flux. Gauss-Legendre quadrature orders 2,4,8,16; central 6x6
vicinity uses four times the order. Convergence between orders:
global L1 <= 5e-4 of crop flux, retained-mask L1 <= .005 of
retained flux plus 1e-12 absolute, padded integral <=1.005.
This is a numerical convergence criterion, not a rigorous bound.
Blocked profile/shape/quadrature rows enumerated, not treated as
absence of physical contamination.

All previous 22 and additional primary sources screened by
distance to bounding rectangle of mask, finite PSF padding and
24 Re at .20 arcsec/pixel diagnostic scale. Not an exhaustive
bound on remote wings; no neighboring brick catalogue merge.
Independent positive finite band fluxes used, missing band set
zero only in diagnostic scenario and flagged. In particular 3617
r retained, g invalid. Reproduce previous observed spectra and
PSF proxy spectra for both valid bands. Both original mask counts
fixed. Save per-source morphology, convergence, retained flux/
energy and actual coherent full-catalogue-flux sums, separated by
known/extra and morphology. Central SER separated, not subtracted.
Replacement sensitivity uses noncentral catalogue hypothesis
minus already subtracted 3541 POINT only when DEV rendered in
both bands. Verify exact paired spectral identity. This is
algebraic diagnostic, not a new fit, physical residual estimate
or upper limit. All model contributions may have different true
flux, membership or morphology; external sky already contains
unresolved source power.

Executed isolated renderer fixture (128x128 delta PSF, Re=.7
arcsec, e1=.2,e2=.1): final L1 relative 5.017e-5 (n=1) and
3.127e-4 (n=4), crop flux .99999708/.99749524. Off-edge 64x64
exponential fixture retains .26259767 total flux without
renormalization. Isolated check did not include actual mask
criterion. Full local driver and new CI pending.

Run:
python scripts/benchmark_bk5n_sbf13g_extended.py --sources ORIGINAL_SBF04D.zip --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --point-audit BK5N_SBF13E_sources.json --output-dir EXISTING

Return BK5N_SBF13G_extended.json. Next compare morphology-specific
coherent spectra and replacement sensitivity to SBF13B required
power, inspect blocked/extra sources and central counterpart.
Completeness, photon noise and target transfer not calibrated.
No SBF distance adoption.
