# SBF13H — returned extended-source hypotheses and fixed-metric audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Latest SBF13G fix d14aa4d
both CI workflows succeeded. SBF13F docs-only 40dd44b workflows
were cancelled (not failures or passes).

Returned BK5N_SBF13G_extended.json SHA256
7bd93cc47d407da1a660a8766efa512e83e56e06256381b032f0f54b1bcb1c68.
Six pinned input receipts checked; exact observed spectra agree
with B/H/13A. 48 unique candidates (22 previous, 26 additional),
3705 primary rows screened out; 46 modeled (45 noncentral, one
central), two blocked, one modeled with invalid g band. All 15
annulus objects modeled. Rechecked all 92 individual spectra,
convergence conditions, mask flux census, prior point responses
and seven coherent group spectra in each mask. Triangle inequality
for coherent auto powers checked with floating tolerance (relative
1e-12 plus absolute 1e-20; absolute-only check initially flagged
roundoff in a group). Paired spectral identity maximum absolute
error 6.11e-17. No independent pixel-level rendering replay.

| 45 noncentral full-flux analytic hypotheses | mask 19248 | mask 16925 |
|---|---:|---:|
| Lowest-bin gg | 7.80757e-7 | 2.17346e-7 |
| Lowest-bin rr | 1.77876e-6 | 4.72808e-7 |
| Lowest-bin gr | 1.16921e-6 | 3.15627e-7 |
| Max gg / observed gg | .000171392 | .0000519718 |
| Max rr / observed rr | .0000865374 | .0000219758 |
| Max gg / source-only gg | .0157918 | .0123837 |
| Max rr / source-only rr | .000533240 | .000310711 |
| Arbitrary phase upper gg / source-only gg | .0569189 | .0364988 |
| Arbitrary phase upper rr / source-only rr | .00155907 | .000793192 |

Ratios relative to source-only use SBF13A uniform-source design
and all four SBF13B source-only fits per mask, max across bins
and rows. Deterministic coherent full flux is not residual flux.
The triangle bound applies to the modeled template vectors only,
not true source morphologies, missing candidates or all contamination.
For modeled neighbors largest low-frequency rr is DEV 3541
(1.39685e-6/2.59124e-7), followed by EXP 3508, EXP 3468
and additional DEV 3565. No evidence these modeled templates
explain the PSF-like excess under the tested hypotheses.

Central SER 3540: Re 27.4796 arcsec, q .642085, n .732429,
flux 139.0493/258.0646 nMgy; strong diffuse-counterpart candidate,
identity not adopted. Its full image spectrum is not a residual
or extra source component; lowest-bin gg .002244/.002195,
rr .004360/.004316, gr .003126/.003076. Do not subtract it
from the residual, which already has a diffuse galaxy model.
Diffuse mismatch remains separate uncertainty.

Blocked SER 3233: e close to unity, q .000333991,
Re 13.0731 arcsec, r flux 4942.34375 nMgy, center 913.168
pixels from bounding rectangle. Invalid under original q
gate; no measured bound on its wings. Blocked DEV 3675:
Re 1.55946 arcsec, q .806617, r flux 2.87388 nMgy,
23.667 pixels from bounding rectangle. Global L1 order 8->16
.000574738 > .0005; mask L1 <5.50e-16, retained unit r flux
.01692484/.01552770. Local convergence promising but row not
included in sums. PSF 3617 negative g, r modeled. Need resolve
two blocked hypotheses before closing known-source audit.

24 certified fixed-metric fits: eight free-noise configurations,
baseline, R+delta, R-delta where delta is full noncentral
catalogue hypothesis minus frozen POINT. Baseline parameters
reproduced SBF13B. Max computed half-objective gap 1.827e-10.
For R-delta relative moment changes gg -0.2908% to +0.4640%,
rr -0.06593% to +0.03464%, gr -0.17724% to +0.24542%.
T change -.05521 to +.03025. For R+delta changes gg
-.20287% to +.35132%, rr +.00537% to +.07547%, gr
-.08179% to +.21105%; T -.00132 to +.06292.
No physical correction, adopted subtraction, independent fit
of source amplitudes or new p-values. Same SBF12B covariance,
L32 cosine sky offset. Real photon noise, unresolved sources,
diffuse model error and noise transfer remain uncalibrated.

External audit source SHA256
83b56886682524e279acb5809c430567cceea17153fe9c1d969d26c00ace24ad
benchmark_bk5n_sbf13h_extended_audit.py; result SHA256
1a063a29db45177e0b6dc74a561d7b72649134636b11dbd52c0790dd6dbddac9
BK5N_SBF13H_extended_audit.json. Run --root EVIDENCE --output NEW.json
with prior benchmark_bk5n_sbf12e_banks.py and
benchmark_bk5n_sbf13f_retention_audit.py alongside source; six
pinned input receipts. No source images, new masks, refits or
distance adoption. Next targeted blocked-source recovery, then
unresolved source completeness and photon-noise constraints.
