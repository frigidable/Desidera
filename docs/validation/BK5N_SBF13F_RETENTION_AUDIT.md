# SBF13F — individual source retention receipt audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF13E CI workflows
completed successfully. Returned BK5N_SBF13E_sources.json SHA256
093446cb46584c999ae0d6c975a91c3020239c691d87696548c145c5b568cb37.
Reopened exact SBF12B and SBF13A/B evidence; hash and ZIP CRC checks
passed. All 22 unique catalogue IDs, 15 annulus sources and seven
neighbors; every center excluded in both masks. All 88 geometric
entries finite in [0,1]; all 42 available 3x8 proxy spectra PSD.
Source 3617 has negative g flux, so no joint point proxy supplied.
Observed spectra match both earlier receipts. Original pixel arrays
not independently replayed.

## Existing compact hypothesis

Source 3541 in 1508p682, Tractor DEV, frozen hypothesis POINT.
RA 151.17238159392537, Dec 68.25630242230564; reference radius
3.69749 arcsec. Compact center differs from catalogue by only
3.30654e-5 pixels. Fitted fluxes 1.3806588/2.8986595 nMgy vs
catalogue 2.0842962/4.6784501, ratios .662410/.619577.
Image sums equal fitted fluxes. On both frozen masks max compact
over formal sigma .00115481/.000235994 in g/r. Mean projected
variance within analytic veto bound. Max self-spectrum gg
8.265e-14/9.400e-14, rr 7.293e-15/8.294e-15 for two masks.
Paired quadratic identity absolute errors 3.3294e-17/7.1878e-17.
Max relative auto-spectrum change undoing subtraction
2.71492e-7/3.51887e-7. The existing POINT component is negligible
in these fixed windows, but true extended wings or an incorrect
diffuse model are not constrained by this experiment.

## Phase-independent bounds for saved point proxies

For each bin and band, triangle inequality in the complex mode
vector norm implies P(sum_j x_j) <= (sum_j sqrt(P(x_j)))^2.
Cross absolute bound by geometric mean of the two auto bounds.
This handles any phase coherence of the specific saved proxy
images, without an assumption of incoherent additive powers.
Not a bound on cross terms with the observed residual, on flux
errors, true extended morphology, missed detections or source 3617.
Compare auto bounds to observed spectra and the source-only mean
templates in four SBF13B rows per mask, with matching response
and spectral units. Max ratio across bins/rows, not global fraction.

| Subset | Available / total | Max bound / source-only gg (m0,m2) | Max bound / source-only rr (m0,m2) |
|---|---:|---|---|
| Annulus | 14/15 | 7.55161e-5,1.89387e-5 | 2.51159e-7,4.18334e-8 |
| Tractor PSF incl neighbors | 8/9 | 1.67151e-5,4.29817e-6 | 6.74271e-8,1.13239e-8 |
| All except central SER 3540 | 20/21 | 3.02421e-4,9.35241e-5 | 7.48092e-7,1.49621e-7 |
| All | 21/22 | 1.69312,1.91272 | .00274185,.00223814 |

Annulus maximum retained point-proxy energy fraction gg/rr:
2.37890e-7/6.98308e-9 (m0),4.80167e-8/1.33733e-9 (m2).
Three previously flagged objects: EXP 3508 r=22.0675, REX 3519
r=23.0212 (g SNR .745, color 3.081 not reliable), PSF 3542
r=23.2500 (g SNR 2.854, color 1.856 uncertain). First two have
zero retained finite point footprint, 3542 rr energy fractions
5.77290e-9/7.36432e-10. This does not exclude extended wings.
Central SER 3540 radius .857 arcsec, r=16.4707, likely diffuse
galaxy counterpart, identity not independently confirmed. It
dominates the unphysical all-source POINT sum. Keep both inclusive
and exclusive scenarios; no subtraction or identity adoption.

External audit source:
benchmark_bk5n_sbf13f_retention_audit.py SHA256
c314a932552884f30787bfbba9f0c198a0303727cb1835397999664f765b5af8.
BK5N_SBF13F_retention_audit.json SHA256
fa2067af127e8edc132c1e6983e445165faf35c45a402e8c233e4cb2a8cb369d.
Run --root EVIDENCE --output NEW.json with four pinned inputs:
SBF13E JSON, SBF12B ZIP, SBF13A ZIP, SBF13B JSON.
Next: use catalogue morphology and shape metadata to compute
finite/converged extended-source templates on the frozen grid,
without re-fitting or changing masks; distinguish central diffuse
counterpart and compact hypothesis. Actual extended residual
amplitudes remain unknown. Then assess missed-source completeness
and target photon noise. No adopted correction or distance.
