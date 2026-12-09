# SBF14A — new native-PSF detector injection diagnostic

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Exact SBF04G replay is
blocked by missing historical empirical PSF archive. This is a new
detector, not a replay or Tractor completeness. Original SBF01 and
SBF12B input hashes pinned. Existing SBF masks unchanged.
SBF13J documentation CI: science passed, UI in progress at
preparation.

For a separate positive source population bounded by Fmax,
Qrr<=Fmax I_r. Recomputed from all eight SBF13B source-only
solutions (median Qrr 6.174045391669155e-5 nMgy^2/pixel).
Minimum integrated I_r for r>=23/24/25/26/27:
9.78520e-5,2.45793e-4,6.17405e-4,1.55085e-3,3.89556e-3
nMgy/pixel; corresponding surface brightness 29.6151,28.6151,
27.6151,26.6151,25.6151 mag/arcsec2 at .262 arcsec/pixel.
Not an observed population or a bound for signed target-sky excess.

Detector: fixed PSF weighted score, precision=sum IVAR*PSF^2
on valid support, require center valid and >=80% squared kernel
support. Local 11x11 score patch valid. Train pooled sky score
median/covariance (4 MAD per-band clipping) on checkerboard
128-square tiles, 40-pixel margins, step4, heldout opposite
tiles same margins; original safe pixels and fit group labels.
Both bricks separate for heldout evaluation, not independent of
scene fit. Match each sampled retained target center in 5–20
or 20–35 arcsec to at most one unique center per sky brick
at equal NEXP pair and formal PSF flux errors within factor
1.25 in each band. Report eligible/sampled/matched counts.
24 randomly chosen target centers per ring/NEXP cell (max 192);
pilot 6 (max48). No cherry-picking by detection or color.
Overlapping stamps possible; no IID inference. Target radial
model and dilation2 membership recorded. Use exact original
observed spectra and mask counts before injection.

Single injection per trial via exact additive linear matched
filter response on unchanged residual, fixed IVAR and local
support. Native PSF per field, bilinear subpixel offset shared
within matched site; circular Gaussian pre-PSF sigma 0,.75,1.5
pixels, not extended morphology completeness. r=21..26 step .5;
g-r=0,.75,1.5,2; 132 trials per field/site, thresholds4 and5.
Max joint score over same four color templates with pooled
fixed covariance. Peak within 7x7 box, local maximum over 5x5
neighbors, baseline match retained. No new masks, source
photon noise, adaptive refit, source detection catalogue or
deblending. Recovery fraction is diagnostic detection ability,
not actual Tractor completeness or source excess bound.

New regression fixtures for exact direct-image vs score-space
injection, flux normalization, local recovery and guard.
Full local driver and new CI not yet verified; real SBF01 arrays
only on user's machine. Do not treat failure to detect as
empirical upper bound on unresolved populations.

Run:
python scripts/benchmark_bk5n_sbf14a_completeness.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --output-dir EXISTING
Optional --pilot creates a distinct receipt. Return BK5N_SBF14A_completeness.json.
Next compare paired recovery and chance-match curves, local
background, effective support; explicitly distinguish proxy
completeness from actual catalogue selection and constrain LF
using additional evidence before adopting any correction.
