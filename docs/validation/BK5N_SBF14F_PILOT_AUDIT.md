# SBF14F — paired population pilot receipt audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both SBF14E CI workflows
passed. Actual pilot ZIP SHA256
13e21d3e980bcd519dac6eaddd060e17e78b2bee55c92638fa0d8e6114888b67;
evidence NPZ SHA256
96a9d7980999b6f23644d0145de5bc6b5486e6b638965858d6a3efb3b94d78f4.
Five exact input receipts checked (pilot/B/H/14C/13B); ZIP CRC,
evidence hashes, scene hash, source moment reference rows, observed
spectra, masks, peak counts and galaxy light verified. All 1408
configurations (16 draws x 11 models x 4 scales x 2 bricks),
22528 auto/cross bin triples, 11264 counts and 16896 moment
entries checked for finiteness, PSD and relevant nesting/inequalities.
Null spectra transform by (ag,ar,sqrt(ag*ar)), null variances by
(ag,ar), standardized skew and kurtosis invariant, all checks pass.
No independent pixel or simulation generator replay.

Observed annulus variance/skew/excess: g
.00099775/.07078107/.36974449, r .00328731/.01690939/.36675123.
Dilation2 r skew .01485246, excess .36847061.
Nominal-scale pilot, separate means for bricks 0/1:

| Scenario | mean N4 b0/b1 | mean N5 b0/b1 | median r skew b0/b1 | median r excess b0/b1 |
|---|---|---|---|---|
| null | .125/.0625 | 0/0 | -.00746/-.00069 | .436/.459 |
| fitted Gaussian stars | 1.5/2.5 | .25/.125 | -.00478/-.00960 | .392/.384 |
| MIST test Gaussian stars | 3.375/3.875 | .375/.3125 | -.00796/.02394 | .395/.401 |
| uniform Gaussian | 1.125/2.0625 | .1875/.0625 | .00544/-.00808 | .424/.492 |
| Poisson r23 | 3.1875/2.625 | 3.125/2.5625 | .24561/.24560 | 1.768/1.481 |
| Poisson r23.5 | 5.5/7.25 | 4.875/6.25 | .12579/.16890 | .795/.935 |
| Poisson r24 | 7.6875/9.9375 | 2.6875/3.9375 | .08171/.12264 | .641/.616 |
| Poisson r24.5 | 4.5/6.5625 | 1.4375/2.4375 | .06113/.07755 | .480/.539 |
| Poisson r25 | 2.75/4.8125 | .3125/.75 | .03788/.05769 | .446/.501 |
| Poisson r25.5 | 1.875/3.4375 | .25/.4375 | .01565/.03231 | .467/.447 |
| Poisson r26 | 1.6875/1.875 | 0/.3125 | .00524/.02041 | .451/.444 |

r24.5 reproduces exact observed (5,2) annulus count in 2/16
per brick at nominal scales, and six configurations out of
128 across both bricks and all four scales (paired, not IID).
No nominal Gaussian scenarios reproduce exact pair. For r24.5,
r skew <= observed in 4/16 and 1/16; r excess <= observed in
0/16 each. Expected positive convolved r light relative to model
.07244354/.08865830; sample mean .07869328/.09391703. This
is not observed contaminant light. At r26 expected .28840293/
.35295505; population discreteness tends to Gaussian as flux
decreases. These are tensions and compatible count examples,
not calibrated joint model tests.

Original free-noise 12B .1 covariance used as FIXED distance
metric (simulation spectrum minus observed)^T C^-1 (same).
No refit, not a likelihood. Nominal annulus median distances
squared: null 84.558/83.752, fitted stars 60.872/58.668,
MIST 72.753/70.616, uniform Gaussian 62.700/57.370,
r24.5 62.998/60.971, r26 55.944/56.556. No decisive
spectral separation. Metric contains neither counts nor moments.
All 88 hypothesis/scale/brick summaries retained. No combination
of marginal p-values, no statistical exclusion, no adopted flux
correction, no distance. Pilot not large enough for calibrated
tail inference. Full existing run uses same seed and repeats
first 16 draws per brick; compare prefix before interpreting
remaining 112 draws. Do not treat pilot as independent. Use
joint statistics and separate calibration/validation in a later
predeclared protocol, not select a preferred magnitude from pilot.

Reproducibility (external):
benchmark_bk5n_sbf14f_pilot_audit.py SHA256
ecd7291e9c7e33d8b439da92233242ba64bb9c7b0eb7c46fd33087e3ed92e48f;
BK5N_SBF14F_pilot_audit.json SHA256
f4779ae27598623e8a40878504cd1c813a440724fea7b5b92a5c84577980c28f.
Run without -O --root EVIDENCE --output NEW.json.
Next: full 128-draw bank without --pilot (same exact inputs);
return BK5N_SBF14E_RETURN.zip. Model families remain incomplete:
no LF mixtures, source clustering, discrete stellar populations,
additional photon noise or diffuse-model refits. No adoption.
