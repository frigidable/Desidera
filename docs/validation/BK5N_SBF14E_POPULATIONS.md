# SBF14E — paired population and peak/spectral statistic bank

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Pinned SBF01/12B/12H/14C/13B.
Two predeclared reference rows [brick,0,.1,true] of SBF13B;
source Qrr 5.279844444566215e-5 / 6.461611682906944e-5
nMgy^2/pixel, rank-one source colors 1.79798564/1.65515574.
Use both L32 cosine shapes, variance pairs (1,1),(.8,1.2),
(1.2,.8),(1.2,1.2). Not a scan of all nuisance combinations.
11 scenarios: null, fitted Gaussian stellar, previous MIST
Gaussian ray (.004108154873782973,.015,.007616229944968543),
uniform Gaussian same raw Q as compound Poisson, seven uniform
mono-flux Poisson populations r=23..26 step .5. Fitted stars
and MIST multiplied by sqrt(intrinsic band galaxy model) prior
to convolution. Gaussian uniform and Poisson share the same
pre-PSF second moment. Poisson on all native crop pixels,
not just mask, grid-centered, expectation mean removed before
finite linear convolution, no adaptive selection or re-fit.
Source mean light computed separately from uncentered counts
and convolved into each mask; not added to smooth galaxy model.
Full positive light divided by existing model light (not a
measured contamination fraction). Independent signal RNG from
noise; same base noise reused across hypotheses/scales within draw.

Reproduce previous observed spectral and peak counts, score
calibration, light and mask census before simulation. Record
paired spectra (2x3x8), counts (4x2), and central variance,
skewness, excess kurtosis for both bands on each mask, of raw
residual divided by sqrt(convolved galaxy model). Retain
per-draw source-center counts and convolved positive light
fractions. 128 draws per brick, 11264 configurations (pilot
16 per brick, 1408 configurations). No separate p-value tests
or claims of coverage or model exclusion at this stage.

Isolated preflight using actual r kernel (sum K^2=.01513777,
sum K^3=.0003417286, sum K^4=8.895828e-6) and exact reference
moments. 100000 independent single-pixel Poisson realizations
per brick at r=26. Analytic variance 7.99251e-7/9.78144e-7,
sample 7.98363e-7/9.90733e-7; analytic skew 1.005259/.908695,
sample .998857/.913347; analytic excess 1.16531/.952186,
sample 1.11707/.965249. Receipt BK5N_SBF14E_preflight.json
SHA256 da824dddf46f22078ef4c5c6b021b3312aa9a59352564a3c36ef2c51bcfcd58e.
This checks cumulant theory, not actual image pipeline.
New regression tests prepared, full local pilot and CI pending.

Run pilot first:
python scripts/benchmark_bk5n_sbf14e_populations.py --sbf-inputs ORIGINAL_SBF01.zip --recovery BK5N_SBF12B_RETURN.zip --shape BK5N_SBF12H_RETURN.zip --peaks BK5N_SBF14C_peaks.json --source-audit BK5N_SBF13B_identifiability.json --output-dir EXISTING --pilot
Return BK5N_SBF14E_PILOT_RETURN.zip. Then full bank without --pilot
after verification. No new directories or changes to production.
Next audit paired distributions and establish a joint statistic
with independent calibration draws before any hypothesis test.
No physical source LF or distance adopted.
