# BK5N SBF16B — final benchmark abstention

Decision: NO_DISTANCE, distance_Mpc=null, distance_measured=false,
science_adopted=false. This closes the BK5N distance investigation
under the finite SBF16A stopping rule. It does not assert absence
of stellar fluctuations or establish that the contaminant model is
true. The benchmark is a negative identifiability control, not a
validation of production distances. No TRGB value used in fitting.

SBF16A return SHA256
7181a883e4300dc85dfe95d6c4f8ec94acb4400623723dd4f9a3e971008ca564
NPZ SHA256 b1f0ab5b4d53c3c910c8683385117060c8f407b09d9876d743ee93bdc7098f62.
Seven available receipts pinned and verified, archive CRC and embedded
NPZ hashes checked; original SBF01 pixel archive is not available here.
Observed spectra, count census, moments, model light and masks compared
with previous receipts. Fixed candidate parameters checked against 15B.
12288 configurations, 196608 spectral triples, 98304 count entries,
147456 moment entries checked for finite values, PSD, count nesting,
ring additivity and Pearson inequality. All 64 predictive diagnostics
independently recomputed using SPD linear solve rather than original
Cholesky route; max absolute discrepancy 7.993605777301127e-15.
Repeat audit byte identical. Max recorded faint auto moment fractions
g/r for orders 2,3,4 respectively [.0129261362,.00309825566],
[.000149218367,.0000117882832],[.000000720317131,.0000000404367807].
These are mark-moment fractions, not predictive tail error bounds.

Predeclared conditional screen at p>=.05:
| Group | photon proxy 0 | photon proxy .10 |
|---|---|---|
| zero stellar amplitude (12 per setting) | 6 | 2 |
| finite stellar amplitude (20 per setting) | 19 | 3 |

Zero-stellar cases p (brick0/brick1; no added variance):
r24 .02326/.05426; r24.5 .03876/.01550;
r25 .10078/.08527; r26 .02326/.02326;
LF23.5+25.5 .06202/.03876; LF24+26 .05426/.09302.
At proxy .10, two zero-stellar cases survive: brick0 LF23.5+25.5
p=.05426357 and brick1 r25 p=.06201550.
For r25, fitted Qrr 5.258151433e-5/6.510862485e-5 nMgy^2/pix,
color 1.75, hypothetical convolved positive r light fractions
.11434354/.14158494, not independent measurements of contaminant light.
Both nominal r25 alternatives survive the stopping rule. Finite
stellar models can also pass, including pure MIST at 4.25/3.75 Mpc
(p=.12403/.20930). Thus no unique stellar distance inferred.
SBF15C free-source spectral profile also essentially flat toward
zero stellar amplitude (maximum improvement over infinity .0964492).
Do not turn diagnostic minima into a distance or confidence interval.

Caveats: conditional finite fitted-candidate tests, not calibrated
composite p-values, no posterior probabilities, no independent LF
bound, no physical photon calibration, no diffuse refits, no independent
pixel replay. Settings share simulations, counts not independent.
The diagnostic 10% proxy is not inferred missing photon noise.
Neither tested source population nor any particular stellar distance
is established. A bounded interval cannot be justified by these data.
Reopen BK5N only for materially new independent information, not
further tuning. No production changes or main merge.

Reproducibility:
benchmark_bk5n_sbf16b_closure_audit.py SHA256
5c19d0f7c277d4867bfa31cb619133142e22c332e7a694fea4ff62991f228803
BK5N_SBF16B_closure_audit.json SHA256
20087e5d1465504076e45b207195ddac79b458be73539cd7b24c89b04d090abd
Run python script --root EVIDENCE --output NEW.json.
Both SBF16A CI workflows passed.

Next: SBF17 independent multi-galaxy validation, external distances
withheld during fits, sample and acceptance criteria fixed before
examining distance recovery. Include a positive high-information
control, varied surface brightness/depth and negative controls;
record abstention rate, bias and empirical coverage separately.
SBF18 production integration only after successful independent
validation, with explicit NO_DISTANCE and reason codes.
