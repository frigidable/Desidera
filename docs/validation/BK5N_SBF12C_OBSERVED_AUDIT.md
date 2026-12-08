# SBF12C — recovered native-PSF observed spectral audit

**DIAGNOSTIC_NOT_ADOPTED / science HOLD.** Real SBF12B spectra and
conditional covariance are recovered; SBF12A exact historical replay remains
blocked. The user returned BK5N_SBF12B_RETURN.zip (SHA256
fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d).
ZIP CRC and embedded NPZ digest passed (SHA256
68f2c42685256d81558ed13b981e7a86f162de3fbfb1de234cf343ad62f6bcba).
The native g/r kernels are 31x31 float64, normalized to unity, hashes
22ecb432f7aafd86a5520e972f6cdd2406ee077ece70260f8e34303b81b15d29 and
e1ca104ca8934efcb992e6001ef08ce56d25b50f1b1af37649f366d3653f5c1e
(raw contiguous array bytes). Their provenance is the SBF01 scene.
They are not proven identical to the lost SBF04 kernels. None of the
16 historical numerical fingerprint rows match the specified tolerance.
No change to original imaging, masks, sky or scene fitting.

## Independent receipt calculations

Reconstructed the 16 full 24x24 covariances from the training spectra,
shrinkage, template-mean design and signed linear parameter covariance.
Replayed 16 observed + 1024 mixed holdout fits (1040 total), compared
signed estimates and objectives to archived NPZ, checked kernel digests,
PSD and stored physical fits/objectives. Separate implementation of the
same cone projection algorithm (not an independent conic library) agrees
to max objective difference 3.21621e-10, max parameter difference
4.04734e-8 (includes noise nuisance). Source used for the actual audit:
benchmark_bk5n_sbf12c_audit.py SHA256
6b9377246f78102d35abd27aa8d4572b1a3d7573d8d603912d76d9f590f99c0a.
External audit JSON SHA256
c409d77ddf34aa6e6dc1e4f460ad0d48dc6f6db0aee07ab2973335d56f73e4ca.
Source and JSON are delivered separately to the user; external evidence
not committed as generated data. Run:
python benchmark_bk5n_sbf12c_audit.py --root EVIDENCE --output NEW.json
The audit uses assertions; run without Python -O. Input archive plus
original SBF05A, SBF06C, SBF08 audit and core evidence ZIP required.
Other input SHA256:
SBF05A 5c8fe7f9d0af85c87e05c19f5274782ab06c3810c59d0c9454db2d125c341dd9;
SBF06C 86d1e880fb86a68ad80ab87be4c1ba60834b502dc4705ce415980b6931882a30;
SBF08 950dc18a70e110fcc12179951c78e4c2d8dff115e9ec1ed0c4af9723e2d36129;
core e290667bcc5094e9d2ff02b9b7935641339668ca0804aaa772637ab146feb60e.

| Quantity | Min | Median | Max |
|---|---:|---:|---:|
| Pgg nMgy | .00091837 | .00140886 | .00187395 |
| Prr nMgy | .01235007 | .01519340 | .01688167 |
| Pgr nMgy | .00367848 | .00447151 | .00515307 |
| Pgg/Prr | .059044 | .094063 | .113569 |
| Pgr/Prr | .242990 | .304705 | .337001 |
| rho | .849442 | 1 | 1 |
| paired Pgg change | -.16493 | -.09450 | -.08025 |
| paired Prr change | -.02349 | -.01620 | -.01362 |
| paired Pgr change | -.06020 | -.05379 | -.04799 |

12/16 on PSD boundary (rho within 1e-6 of unity). Central color/moment
mismatch persists. Conditional signed linear parameter correlation medians
gg/rr .162913, gg/gr .244664, rr/gr .333438. All configurations dependent.

## Conditional null test (not calibrated astronomical detection)

For each of 16 rows, compare nested null and PSD alternative using same
fixed metric and noise policy. Independent from training in the sense of
the second half of the paired simulations (64 null draws per brick/mask).
Observed objective improvement T 26.067–44.527, median 36.196. Zero of 64
held-out null statistics exceed observed lower bound in each row, even
using computed upper numerical bounds for null. Finite conservative
rank 1/65 = .0153846. No tail extrapolation, no multiplication of
dependent ranks, no band-specific detection. Conditional on one Gaussian
sky and scene model, no uncertainty in noise shape, nuisance scale,
PSF selection, contaminants, photon noise or independent validation
of real sky. The observation's exchangeability under the real null is
not established. This is strong motivation for more realistic null
simulations, not a publication-ready significance.

## Real-spectrum finite-library profiles

Profiled the same finite sets from SBF11A/B (16695 strict PARSEC native,
2625 MIST hybrid including 809 two-color compatible and 143 also
V-light constrained). Ray order differs from SBF11A for PARSEC; no
cross-stage index identity. No photometric likelihood, no TRGB fit.
Best minimum objective is lower for MIST than PARSEC in all 16 rows;
paired difference 1.847–4.864 (median 3.640). All values are objective
excess relative to unrestricted PSD, not composite p-values.

| Library | Delta chi2 min/median/max | Conditional best D Mpc min/median/max |
|---|---|---|
| PARSEC native | 3.566/8.337/11.747 | 4.755/5.047/5.325 |
| MIST hybrid | 1.719/4.689/7.731 | 3.548/3.817/4.047 |
| MIST + colors | 1.813/4.873/7.965 | 3.664/3.942/4.148 |
| MIST + colors + V | 2.019/5.269/8.462 | 3.776/4.058/4.291 |

PARSEC unfiltered comparison retained as sensitivity control although
strict library cannot reproduce HSC box. MIST hybrid is not native BASS.
Best-fit distances are conditional minima, not intervals or measured
distance. No model rejection and no adoption.

Next: extend the real frozen-scene null and signal-dependent image-level
banks, vary noise/PSF/contamination under independently justified
hypotheses; calibrate composite population tests and distance coverage.
No automatic correction, production or GUI changes. SBF12B survey CI
passed; UI baseline was running at this audit. Historical archive remains
lost, no claim of exact replay.
