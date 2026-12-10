# SBF12E — independent fixed-scene bank audit

DIAGNOSTIC_NOT_ADOPTED / science HOLD. Both CI workflows for SBF12D
commit 33b913d succeeded. Actual user return BK5N_SBF12D_RETURN.zip
SHA256 891fe6e1d8d9b124ecedfd6ab2751bdb628bfb5b3233c2b2e4fcae0bdb16917d.
Embedded NPZ SHA256
826166a07dc6a434731fda7b9b8ceb13bae5814df9f90663a48d7637e17374d6.
ZIP census, CRC, digest, schema, counts, seed, matching observed spectrum,
source archive provenance and PSD of all reconstructed bin spectra at
25 noise scales checked. SBF12B receipt hash
fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d.
All 7424 base draws present. Three nonzero injected matrices match
SBF11A reference injections. Original pixel arrays not available to
independently replay the image simulator in this session.

Executed 1484816 convex GLS fits (16 observed plus 16*3712*25 simulations),
no numerical exceptions, maximum computed half-quadratic gap 4.744e-9.
Same fixed training metric, analytic nuisance profile, conservative
Monte Carlo rank with upper calibration and lower test statistic.
Four fixed-matrix hypotheses (null, PARSEC reference, MIST reference,
weak-g control), not composite library tests. One shared noise scale
if free, while true noise varies independently in both bands.
Independent calibration/test draws; paired scales and masks.
No aggregation of dependent configurations into one p-value.

| Noise-scale grid | Observed null p range | Rows p<=.05 |
|---|---|---|
| nominal | 1/2049 throughout | 16/16 |
| common .8–1.2 | .000488–.235237 | 8/16 |
| independent .9–1.1 | .000488–.082479 | 15/16 |
| independent .8–1.2 | .049292–.833089 | 1/16 |

Free-noise rows only: common grid all eight p<=.000976; independent
10% all eight p<=.044412; independent 20% p .049292–.753050.
The largest p in brick 0 rows is at (1.2,.8), while in brick 1
free-noise rows it is at (.8,1.2). These are hypothetical nuisance
ranges, not measured error limits. A grid envelope covers only included
null hypotheses under exchangeability; no continuous-nuisance guarantee.
At nominal true noise the empirical false-positive rate averaged across
16 rows is 5.359% (range 4.102–6.445%). Free-noise envelope at 10%
averages 1.115% across included scales; at 20% .329%. The corresponding
weak-g detection power averaged across included scales falls from
99.609% nominal to 83.485% and 32.141%, respectively. Descriptive
averages over dependent rows and scales, not independent trials.

Fixed reference matrix tests, nominal observed p ranges:
PARSEC .023346–.093385 (5/16 rejected at .05), MIST .058366–.136187
(0/16), weak-g .821012–1 (0/16). With independent 10% envelope,
all three reference matrices retained in all 16 configurations.
This does not test a population ray at all distances or any full
library. Nominal empirical coverage averaged over rows: null .94641,
PARSEC .91943, MIST .96045, weak-g .95459. Per-cell calibration
256 and test 128 for nonzero truths; one realized bank can
undercover; no claim of uniform empirical coverage.

Exploratory cross-brick control (separate calculation, not in the
primary audit JSON): evaluate nominal null bank of the other brick
with each row's original metric and offset. All 16 observed ranks
<=4/2049 (.0019522). The auto-noise prediction ratios brick1/brick0
over both masks and bins are .93448–1.07956 in g, .93791–1.01961 in r.
This tests two existing models, not the uncertainty of sky transfer
to the target. Cross-spectrum ratios are not interpretable near zero.

External reproducibility files (not raw data committed):
BK5N_SBF12E_bank_audit.json SHA256
bf9a4bc0978fb8ba1dff376e65c5eedc5693ab5b0f1d7df96f8aa6ab78f88fbb.
Standalone benchmark_bk5n_sbf12e_banks.py SHA256
297dce68d96acf676405fbac680f8171b0c5143dd3b1ca74831818829f5218b0.
Initially executed using the prior audit's cone function; inlined
the identical function and executed the full audit again. JSON output
byte-identical. The two return ZIP files suffice; no FITS required.
Run without overwriting:
python benchmark_bk5n_sbf12e_banks.py --root EVIDENCE --output NEW.json
Both files delivered to user. No production or GUI change.

Next gate: constrain differential noise amplitudes and spectral shape
using held-out sky controls with spatial dependence explicitly handled;
then extend signal-dependent calibration to a distance/population grid.
No calibrated real-sky significance, no population rejection or adopted
distance. Historical exact replay still blocked.
