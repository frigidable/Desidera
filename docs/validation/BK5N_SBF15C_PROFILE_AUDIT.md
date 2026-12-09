# SBF15C — common-rate physical profile audit and identifiability gate

Science HOLD; spectral-only decision NO_DISTANCE. Both preceding CI
workflows passed. Actual SBF15B_RETURN ZIP SHA256
13847aa903400efbbc080daedaa13536df9978fa8961e73f74a1a11cc6260530.
Five archive hashes and CRCs checked (15B/12B/12H/13A/15A).
Original SBF01 pixel data not available here; no independent image
replay. Observed spectral max difference 6.76542e-17 against all
three earlier response receipts; uniform response max difference
1.13687e-13. Returned star/uniform/observed spectra PSD checked.
Reported r model replay relative L1 2.51e-16/2.53e-16.
Library census 16695/2625/809/143 reproduced.

Independent fixed-distance two-column constrained active-face
optimization over all populations and eight source colors,
with original covariance and saved response arrays. All 2176
original pure/mixed objective values reproduced, max absolute
difference 2.82796e-12. Direct scipy NNLS at each returned winner
max difference 2.81730e-12. This verifies profile optimization,
not independent pixel reconstruction or statistical coverage.

Original 32 mixed profiles: 20 minimum at infinity, 12 at 10 Mpc
(upper finite grid boundary). Extend grid 10.5..20 step .5,
21..40 step1, 50,75,100 and infinity. Now 16 minima at infinity,
16 at 11.5–20 Mpc; maximum chi2 improvement over infinity .0964492.
Neither finite minima nor infinity estimate a physical distance.
Pure-star minima PARSEC 4.75–5.75, MIST hybrid 3.25–3.75,
MIST colors 3.75–4.25, MIST colors+V 3.75–4.25 Mpc.
At infinity uniform source Qrr 5.2581514e-5–6.6399500e-5
nMgy^2/pixel. No use of external TRGB in fitting.

Sensitivity to imposed upper bounds on uniform source Qrr:
| cap | best grid distance range Mpc | chi2_inf - chi2_min range |
|---|---|---|
| 0 | 3.25–5.75 | 15.3411–35.2063 |
| 1e-5 | 3.50–6.25 | 10.6249–25.5879 |
| 2e-5 | 3.75–6.75 | 6.6210–17.7812 |
| 3e-5 | 4.25–8.0 | 3.3311–10.7300 |
| 4e-5 | 5.0–10.5 | .92494–5.40543 |
| 5e-5 | 6.5–100 (grid edge) | .0002618–2.05193 |
| free | 11.5–infinity | 0–.0964492 |

Caps are chosen sensitivity scenarios, NOT measured contamination
bounds, and ranges are NOT confidence intervals. A cap at 1–2e-5
is a useful target for independent constraints, not an adopted
requirement or proof of recovery. No photon noise, galaxy-associated
light allocation, joint peak/moment calibration, uncertainty in
population library or smooth scene included in this spectral fit.
Do not impose cap using known TRGB or select MIST to force agreement.

Next finite closure gate: test mixed discrete stellar and source
forward models with predeclared statistics, physical light budget
and independent calibration including fitting. If the zero-stellar
case cannot be excluded under admitted nuisance models, abstain
for BK5N and validate on independent higher-information galaxies.
No further spectral-only grid tuning. No distance adoption.

External audit script benchmark_bk5n_sbf15c_profile_audit.py SHA256
a048c14fa45d64523a5ce689c1914fe1f040f37643b3c8e7a9f41154aabbb56f;
BK5N_SBF15C_profile_audit.json SHA256
785e5326f3c3b684c3cdb7fd16db18582e9edebb7668a205dacacfba3f56412b.
Run without -O, with SBF15B executor alongside, --root EVIDENCE
--output NEW.json. No new observations, masks, or production edits.
