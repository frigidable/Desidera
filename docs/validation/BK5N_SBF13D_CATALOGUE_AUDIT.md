# SBF13D — matched gross catalogue receipt audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF13C CI workflows
passed. Actual returned BK5N_SBF13C_catalogue.json SHA256
8008ddbb86c93f387564cd69ba9c56cc53a577e9f0a28326c1f6a331c3946207.
Reopened exact SBF13B receipt. Recomputed all 288 aggregate arrays
from 36 matched cell entries in eight comparisons, checked cell
uniqueness, control minimum, matched pixel and area census. No
independent catalogue/image replay (native archives local).
Annulus 36671 valid owned pixels, .69923448 arcmin2 before source
masking; 36138 and 36671 matched to sky0 and sky1 respectively.

| Annulus sample | Observed | Expected sky0 | Expected sky1 |
|---|---:|---:|---:|
| All r=18–26 | 15 | 10.776 | 14.229 |
| r S/N>=5 | 8 | 7.526 | 9.310 |
| PSF S/N>=5 | 1 | 1.908 | 3.058 |
| red g-r>=1.5 S/N_r>=5 | 2 | 1.854 | .691 |

Conditional independent Poisson equal-rate test: condition on
combined observed counts in each matched depth cell, target count
binomial with probability target_area/(target_area+control_area).
Convolve binomial PMFs and report one-sided upper tail. All sources
18–26 p=.178487/.467608; S/N>=5 p=.495320/.717641.
Fainter 23.5–26 all 9 observed vs 3.936/6.033 expected,
p=.044672/.194944; S/N>=5 only 2 vs .843/1.608,
p=.230480/.567388. Inner red 23–23.5 two vs .163/.058,
p=.078528/.041475. Exploratory magnitude/color cuts, no multiplicity
correction; not calibrated for incompleteness, Eddington bias,
galaxy-background selection, clustering or spatial dependence.
Two controls not asserted independent.

Gross signed r flux-squared excess per matched native pixel:

| Sample | sky0 | sky1 |
|---|---:|---:|
| Annulus all 18–26 | -7.4149e-4 | -2.61879e-3 |
| Annulus all 22–26 | 4.55941e-5 | 9.49546e-6 |
| Annulus S/N>=5 22–26 | 4.28880e-5 | 1.23685e-5 |
| Annulus all 23.5–26 | 8.70713e-6 | 4.25798e-6 |
| Annulus red 23–23.5 | 1.44454e-5 | 1.58219e-5 |
| Inner red 23–23.5 | 5.46432e-5 | 5.39454e-5 |

SBF13B required uniform source-only Qrr median 6.17404539e-5
(range 5.27984444e-5–6.61812447e-5), nMgy^2/native pixel.
Annulus all 22–26 gross excess is .73848/.15380 of that median,
red 23–23.5 .23397/.25626; not an estimate of the SBF contaminant
fraction. Bright 18–22 objects in sky dominate broad gross
moment; target's single 22–22.5 extended-or-other object accounts
for 42.47% of target gross sum. Two red 23–23.5 sources both in
inner region, one PSF one nonPSF. Inner gross comparison not
interchangeable with annulus source-only stationary fit.
Neither source-only hypothesis nor residual contamination bounded:
catalogue moments are before masking/subtraction, do not count
undetected sources, and do not account for flux retention or
position-dependent weighted spectral response. Do not truncate
negative excess or subtract catalogue moments from SBF. Existing
sky PSD may include source power.

External executed audit:
benchmark_bk5n_sbf13d_catalogue_audit.py SHA256
843d6d32e45e7db1e3b81a4bf466aee87c43601937ae36e09479f97018832e9e;
BK5N_SBF13D_catalogue_audit.json SHA256
347e24409699eca17b61af5886ef0dcba9701115db93d39f0f017c66b43e7440.
Run --root EVIDENCE --output NEW.json with the two exact JSONs.
Next: object-level geometric retention and existing compact model
audit on frozen mask, especially the three bright contributors.
Separate catalogued-subtracted flux from missed sources and
extended-source responses; do not treat PSF proxy as an upper bound
for all morphologies. No new images, mask changes, photometric
refits or distance adoption.
