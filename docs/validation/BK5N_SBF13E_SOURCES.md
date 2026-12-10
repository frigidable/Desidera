# SBF13E — fixed compact-model and individual source geometry

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF13D CI workflows
passed. Reopened SBF13C catalogue receipt: full 36671-pixel annulus
gross target r flux-squared sum 5.22266725098513 nMgy^2, or
1.4241954817117422e-4 per pixel (2.30675 times SBF13B required
source-only median). PSF S/N>=5 gross .25117576950862386,
6.849438780197536e-6 per pixel; red S/N>=5 gross .6340582088802265,
1.729045318862934e-5 per pixel. All gross, not residual bounds.

Inspected build_reviewed_sbf_inputs and _joint_compact_template:
one explicitly chosen compact hypothesis (POINT, ELLIPTICAL_EXP,
ELLIPTICAL_DEV, or GALAXY_ONLY), not all Tractor sources. Frozen
compact template times fitted per-band flux, veto abs(compact)
>0.1 formal pixel sigma dilated 2. Preserve original compact recipe
and flux, image sums, 512 crop and both SBF12B masks (19248/16925).
Compute actual compact self-spectrum and exact paired identity
P(R+C)+P(R-C)=2[P(R)+P(C)] including cross. No changes to scene.
Check observed spectra against frozen B receipt. Verify on retained
pixels |C|/sigma<=0.1, mean-projected variance <=0.01 mean(1/IVAR/G).
This constrains the stored model only, not subtraction error or
unmodeled objects. Undo/double subtraction is sensitivity only.

Use exact SBF04D full primary catalogue, WCS parity, reproduce
SBF13C 36671 pixels and 15 rows. Report individual flux, formal
SNR, morphology, positions, color, radius and point-kernel
geometry for census objects and neighboring primary footprints
touching the fixed masks. Bilinear point deposition as in native
compact template. Fractions relative to footprint in crop,
full positive catalogue flux point proxy spectra (both bands
positive and finite IVAR only). For nonPSF objects this is not a
morphology model or upper bound. No allocation of aggregate compact
model to individual objects based on proximity. No new photometry,
mask generation, source refit or source completeness measurement.

Run:
python scripts/benchmark_bk5n_sbf13e_sources.py --sources ORIGINAL_SBF04D.zip --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --output-dir EXISTING
Return BK5N_SBF13E_sources.json. Real input driver and new CI not
yet run. Next assess identified compact recipe and individual
geometric retention; distinguish known source subtraction error
from missed sources; do not subtract gross moments from SBF.
