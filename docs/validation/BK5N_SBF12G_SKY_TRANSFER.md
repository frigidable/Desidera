# SBF12G — real sky receipt and lower-frequency sensitivity

DIAGNOSTIC_NOT_ADOPTED / science HOLD. User returned complete SBF12F
JSON after serialization correction c34708e; both CI workflows passed.
BK5N_SBF12F_sky_audit.json SHA256
489edb0b52e741fc86ad63a612ef413792e63b540896737951ac0c1c72c0cda8.
Original frozen SBF01 hash matches SBF12B/D metadata. Raw pixel arrays
are not available in this session; this is a numerical receipt audit,
not independent image-level replay.

Recomputed all 82 tile and 31 group metrics from stored spectra,
verified weighted group pooling, eligible tile census, all 42 group
training tile sets and guard exclusion, no duplicated heldout tiles.
11 groups lack common support. Total 624366 heldout pixel entries;
bricks may overlap and training sets overlap. No IID inference.

| Brick | Groups | Tiles | Pixels | ag min/median/max | ar min/median/max | ag/ar min/median/max |
|---|---:|---:|---:|---|---|---|
| 1508p682 | 20 | 49 | 387593 | .901394/1.011931/1.079914 | .938399/.999545/1.127652 | .874108/.996499/1.107740 |
| 1515p682 | 11 | 33 | 236773 | .884978/1.030784/1.113999 | .917836/.994298/1.064390 | .951338/1.013166/1.133270 |

26/31 groups within independent 10% scale box and 31/31 within
20%; tiles 60/82 and 79/82 respectively. These are observed
descriptive ratios, not calibrated target nuisance bounds.
Full sky PSD cross clipping affects 33.52% and 39.46% of all Fourier
cells, not a fraction of signal power. The lowest selected frequency
bin (center .05 cycles/pixel) has positive cross excess in 18/20 and
8/11 groups. Median normalized excess .155853 and .054897.
Median lowest-bin auto shape ratios after each group's own broad-band
normalization: g/r 1.103497/1.121420 and 1.060274/1.074196.
Second-bin g ratios .926442/.923860; a scalar rescaling does not
capture the residual shape. Cross excess is normalized by predicted
auto power geometric mean, not a relative cross-power error.

## Exploratory frequency exclusion

Using frozen SBF12B covariance/design and the independent SBF12D
simulation banks, remove the lowest bin in each of gg,rr,gr (edges
.04–.06 cycles/pixel). Use the corresponding 21x21 principal
covariance submatrix, same fixed sky and signal model and common
nonnegative fitted noise scale. No mask change, new photometry,
PSD refit, or adaptation of training covariance. Eight free-noise
rows, nine true differential scale pairs (.9,1,1.1)^2.
193544 convex GLS fits (8 observed + 8*9*(2048+512+128)),
no exceptions, maximum computed half-quadratic gap 2.14515e-9.
Same calibration/test separation, conservative numerical rank bounds.
Frequency choice motivated by observed external sky discrepancy;
this is not an independently prespecified adopted detection test.

| Statistic | Full 8 bins (SBF12E) | Remove lowest bin |
|---|---|---|
| Observed T range | 29.191–44.527 | 9.366–15.918 |
| Nominal p | 1/2049 | .001464–.018546 |
| 10% discrete nuisance envelope p | .000488–.044412 | .049292–.534407 |
| Rows p<=.05 at 10% | 8/8 | 1/8 |
| Weak-g power, average over included scales/rows | .834852 | .505751 |
| Null rejection fraction, same descriptive average | .011149 | .014323 |

Thus nominal detection persists even without the lowest bin, but
robustness under differential scale variations substantially degrades.
Do not infer the lowest-bin signal is spurious, or that the trimmed
test is correct. The bin also carries stellar signal. The available
banks still assume the historical noise shape; dropping a bin is
not a calibrated model of shape uncertainty. Initial attempted wider
frequency sweep was stopped by execution limit; only the completed
one-bin removal is reported. No post-hoc selection of best statistic.

External reproducibility:
BK5N_SBF12G_sky_transfer.json SHA256
9fd17614be17528e4e6e53f290a0dfa7aaad1cb7fbdde0f9a8f8573ccb7b0cf3.
benchmark_bk5n_sbf12g_sky_transfer.py SHA256
5c260580389489fd14bf254d25dca88d76aec00a0d8f33cd062a4d14451cbf5b.
The script imports the previously delivered standalone
benchmark_bk5n_sbf12e_banks.py. Inputs: SBF12F sky JSON, SBF12B/D
return ZIPs, SBF12E audit JSON. Run with --root EVIDENCE --output NEW.json.
Source and output delivered separately; hashes registered here.
Next: generate guarded training PSD shape variants and cross-spectral
transfer controls on the original frozen sky, validate on heldout
patches and propagate to the target window at image level. Need
target-transfer, photon noise and contaminant assessment; do not
restrict nuisance grids by observed fold extrema or adopt distance.
