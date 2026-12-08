# SBF13C — required excess and matched catalogue census

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Reopened exact SBF13B audit
SHA256 e0b37675c8fa0c15b0a846790112b4f40a5326055aa1cf9ecae00920dffddcbb.
For each source-only solution convert Qrr to equivalent monochromatic
unclustered density n=Qrr/F_r^2, F_r=10^(0.4*(22.5-m)), native scale
.262 arcsec/pixel. No extinction correction, full retention. Median
density per square arcmin at r=22,23,24,24.5,25,25.5,26,27:
1.28905,8.13336,51.3180,128.905,323.795,813.336,2043.01,12890.5.
Illustrative circular annulus area 1.04720 arcmin2, not actual
elliptical radius/support. Required excess, not measured counts.
Receipt BK5N_SBF13C_required_density.json SHA256
aed2d0b8cbbe6e15b1d6d474806989c928753a9c79fc2545b164c6b6c5c59c7b.

SBF04D source-input exporter preserved six native band pieces with
unmasked values and full Tractor tables; exact archive SHA pinned.
Historical LF and sensitivity scripts are not completeness-corrected
and original empirical PSF inputs were lost. Do not claim a replay.
New catalogue census uses valid owned pixels before source masks,
primary catalogue rows, observed flux, r mag bins 18–26 by .5.
Target original reference-radius rings 5–20,20–35,5–35,35–50.
External controls original historical circular 120–200 arcsec rings,
each brick separately. Match NEXP g/r (3 or 4 each) and floor(log10
IVAR/.25) separately per band; control at least 1000 pixels per cell.
Scale expected gross counts and r flux-squared sums by target/control
area in each cell. Preserve matched area coverage, cell counts and
signed excess, no extrapolation to unmatched target cells. Separate
formal r S/N>=5, PSF, nonPSF, positive-flux g-r>=1.5 and unusable g.
Red cut is diagnostic, chosen before local execution; not complete.
No bright/galaxy-specific extra cuts, no source-mask edits. This is
not matched local detectability or catalogue completeness, flux
selection biased, no actual residual flux or unresolved excess
bound, no independent confidence intervals. Use exact WCS/BXBY checks.
No new imaging, photometry or download. No source amplitudes adopted.

Local synthetic kernel and JSON serialization checked, two NEXP
cells 2000 and 400 pixels, only first matches 1000 floor, coverage
5/6, two matched rows, zero self-excess, one red row. Python compile
passed; full FITS driver and new CI not run yet. Script SHA256
3dd135520715c9b91873c25c3a1f6b6680d7291b0f9a2ffc6b8e79f254818d7b.
Run:
python scripts/benchmark_bk5n_sbf13c_catalogue.py --sources ORIGINAL_SBF04D.zip --sbf-inputs ORIGINAL_SBF01.zip --output-dir EXISTING
Return BK5N_SBF13C_catalogue.json. Next check matched support, gross
counts and color/morphology; then calibrate residual retention and
completeness. No SBF distance adopted.
