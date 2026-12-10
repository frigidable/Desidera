# SBF14D — frozen peak census receipt audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF14C CI workflows
passed. Actual SBF14C JSON SHA256
d11ebec5aeddf14747f9d3a35770f2adb9051027d1f6a51fb09d3cefbcdb0765.
Six pinned receipts checked, including B/H ZIP CRC and exact
observed spectrum parity. Calibration matches 14A/B, receipt
reports 486 baseline checks. No independent pixel or simulation
generator replay. Recounted all unique peak memberships, checked
147456 stored integer counts across 18432 configurations, nested
thresholds and dilation mask, inner+outer count identity, exact
means and all marginal upper-tail values. Matched depth cells
and model light arithmetic independently checked.

| Search region | pixels | >4 | >5 |
|---|---:|---:|---:|
| annulus | 19248 | 5 | 2 |
| dilation2 | 16925 | 4 | 2 |
| inner | 5286 | 2 | 0 |
| outer | 13962 | 3 | 2 |
| heldout brick0 | 20645 | 1 | 0 |
| heldout brick1 | 9511 | 0 | 0 |

Annulus matched coverage .963736/.764807; matched observed
[5,2]/[4,2], area-scaled observed control counts [1.653228,0]/
[0,0]. Zero observed control peaks does not establish zero rate.
No Poisson independence or exact exchangeability assertion.

2048 base Gaussian fields, eight shapes, nine variance pairs
(.8,1,1.2)^2. Annulus nominal mean ranges .1484375–.3203125
(>4), 0–.015625 (>5). All nominal annulus exceedance counts zero
at both thresholds; +1 p=1/257. Across full grid mean ranges
.0234375–.97265625 and 0–.0625. Marginal p ranges
.00389105–.02723735 and .00389105–.01167315; all 72 <=.05
for each threshold. Both maxima brick0 model1, scales (1.2,1.2).
Dilation2 p maxima .03891051/.01167315, inner .03501946/1,
outer .07003891/.01167315. Simultaneous annulus count exceedance
0–1 of 256 per hypothesis, descriptive only, not a calibrated
multivariate p-value. No combination with spectral p-values.
Finite conditional simulation banks, not confidence set for
all sky properties; non-Gaussian noise, local transfer, stellar
fluctuations and sources not included in this null.

Five selected peaks, crop y,x, score, formal r magnitude,
formal g-r:
192,201 5.01863 23.84779 .83497
225,170 4.05779 23.91264 1.44756
254,219 4.04631 24.12042 1.00587
291,199 5.08823 24.17207 .49648
301,250 4.48410 24.06248 1.03251
Both >5 are outer and survive dilation2. Scores include scan over
color templates; formal fluxes at selected maxima are biased,
not deblended photometry or true colors. Do not identify peaks
as real compact objects or exclude red populations from these
formal colors. No new masks.

Exact full-mask smooth model mean g/r .002633479529/.004598555792
nMgy/pix; total g/r 50.68921397/88.51300188 nMgy. Replace previous
design-weighted approximate light denominator in conditional
uniform mono-flux budget (not a new measured population).
Qrr median 6.174045391669155e-5. At r=23,23.5,24,24.5,25,25.5,26
expected numbers 2.9851,7.4982,18.8346,47.3103,118.8380,298.5076,
749.8173; light fraction 2.1279,3.3725,5.3450,8.4713,13.4261,
21.2789,33.7247 percent. Conditional on additive positive uniform
population, not signed target-sky excess or observed flux allocation.

External reproducibility:
benchmark_bk5n_sbf14d_peaks_audit.py SHA256
3e82174ddd69e5f4a765e8703ce94cc306a65bcdc86276c555e5748a29b0b8b3
BK5N_SBF14D_peaks_audit.json SHA256
fd32057b81a7a2ed649a398710f7d87eeb45e99778905c10089429bdab9ff9bd
Run without -O --root EVIDENCE --output NEW.json; six inputs
pinned. Next compare joint peak/spectral predictions of compound
Poisson source populations and intrinsic stellar fluctuations,
with matched sky noise, exact fixed support, light budget,
source center distributions and blending. Do not combine observed
peak statistics with single-source recovery as independent
likelihoods. Photon noise and diffuse model error remain open.
No distance adopted.
