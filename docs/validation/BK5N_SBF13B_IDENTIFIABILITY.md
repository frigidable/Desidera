# SBF13B — returned response geometry and no-star feasibility

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF13A CI workflows
passed. Actual return ZIP SHA256
f334dec46db55f7ed2622c37516671d6d6f224d7e9559f483d75a388bbd9b7e0;
NPZ SHA256 6747876c0107b42cea1980e0ac80e4b5d5d1d390ccabb10183dd3b0ce04eca5b.
Verified ZIP CRC, embedded digest, source hashes, observed spectra
and mask census, response shape and channel support. All eight
reference rows independently checked against normalized SVD,
QR principal angles, signed omitted-variable map and nuisance
orthogonal residual fraction. Pixel-level analytic response itself
was not replayed because original native SBF01 arrays are local.

Source-star principal angles (shared noise removed) across rows
.270828–.672001 degrees. Orthogonal fraction of whitened source
columns relative to original stellar+noise span: gg .00505078–
.00766004, rr .00846112–.00940332, gr .00822968–.00896360.
White photon fractions .546169–.647711 and .613065–.667499.
Normalized 9-column condition 421.421–689.602. Signed linear
stellar SD inflation with five unrestricted additional nuisance
columns: gg 154.253–238.710, rr 113.155–119.637, gr 105.271–
115.459. No physical uncertainty interpretation.

## No-star feasibility

Same fixed SBF12B covariance, L32 cosine noise mean, free
nonnegative common sky normalization; no new noise calibration.
Using prior certified cone projection, separately fit nonnegative
PSD stellar-only and source-only moments, three parameters each
plus common sky normalization. White photon-only uses exact NNLS
with two independent nonnegative auto responses plus shared noise.
24 fits, plus analytic common-noise-only minima, maximum computed
cone half-objective gap 1.94e-10. No fit failures.

| Model | chi2 min/max |
|---|---|
| Sky only | 47.09755–65.09201 |
| Sky + stellar | 21.77625–33.49699 |
| Sky + uniform sources, no stellar | 21.46449–33.44107 |
| Sky + white photon proxy, no stellar | 28.64393–34.05269 |

Source minus stellar objective -0.375697 to -0.055926, all eight
negative; not a calibrated model comparison or evidence that
contaminants actually dominate. Source-only moment rr required
5.27984e-5–6.61812e-5 nMgy^2 per native pixel, gg 1.50989e-6–
3.24461e-6, gr 9.38532e-6–1.46538e-5. Central rho=1; equivalent
single-color -1.25 log10(Qgg/Qrr) 1.637–1.984 mag (observed flux
moments, not a measured population color). Shared noise scale
.947149–.981038. These are unbounded hypothetical source-only
solutions, not measured source counts. They supply a quantitative
target for an external excess-moment constraint.

For a uniform independent marked Poisson population Qrr =
integral F_r^2 dN/dpixel. The existing external sky PSD may
already include unresolved source power. Any separate source
component must represent an EXCESS relative to that baseline;
adding the total modeled population again risks double counting.
Photon proxy is a limiting white response, not a measured gain
or calibrated delivered-coadd photon spectrum. No real-sky
exchangeability with source/photon alternatives established.
SBF12K conditional detection does not identify stellar origin.

Reproducibility (external):
BK5N_SBF13B_identifiability.json SHA256
e0b37675c8fa0c15b0a846790112b4f40a5326055aa1cf9ecae00920dffddcbb.
benchmark_bk5n_sbf13b_identifiability.py SHA256
686f90531937f1fa39d2dd56a28cbb0d2441f433282af6c074ce03c91c565974.
Uses previously delivered benchmark_bk5n_sbf12e_banks.py; three
return ZIPs B/H/13A suffice. Run --root EVIDENCE --output NEW.json.
No changes to production algorithm, masks or source images.
Next: independent target-versus-sky source excess assessment
from existing catalogue/compact-source evidence and matched
blank-sky windows, account for completeness, residual light
after masking/subtraction and possible galaxy-associated sources.
If the required excess cannot be bounded, no stellar distance
is identifiable from these spectra alone. No adoption.
