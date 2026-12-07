# BK5N SBF reproducibility scripts

Research-only, not installed as production entry points. See the [checkpoint](../../docs/validation/BK5N_SBF_CHECKPOINT_2026-12-08.md). `evidence_manifest.json` identifies the immutable external inputs, archived results and missing material. Original grids/large outputs remain outside Git. Python 3.10+; numpy for population scripts; requests, beautifulsoup4 and truststore for explicit acquisition only. Do not launch acquisition during CI. The `06e` module is the verified v3 from the completed archive. Older scripts are kept in external evidence, not substituted during replay.

From the repo root in PowerShell, set `$Data` to the external evidence directory, and `$S = Join-Path (Get-Location) 'scripts/bk5n_sbf'`. Use a fresh output filename (avoid replacing archived evidence).

```powershell
py -3 "$S/benchmark_bk5n_sbf09d.py" --self-test
py -3 "$S/benchmark_bk5n_sbf09d.py" --root $Data --output "$Data/BK5N_SBF09D_replay.json"
py -3 "$S/benchmark_bk5n_sbf09.py" --self-test
py -3 "$S/benchmark_bk5n_sbf09.py" --root $Data --output "$Data/BK5N_SBF09A_replay.json"
```

For deeper offline reproduction: unpack the original `BK5N_SBF06E_COMPLETE.zip` and `BK5N_SBF06G_NATIVE.zip` into a separate scratch working folder (Windows ZIP paths use backslashes), retain all input JSON and `bass-g.txt`, `bass-r.txt`. Do not overwrite conflicting files. Copy the canonical scripts from this directory into the scratch folder, not old script revisions. Use `--root` pointing to that folder for 06F/G, 07A and 08 analysis; specify `--archive` pointing to the external original MIST return ZIP for 08. For 07B v3 `selftest`, unpack the 07B diagnostics ZIP in that scratch folder. The live alternate track run is blocked and not part of offline acceptance. The 06C pilot requires pinned original isochrone bytes not present in this checkpoint; its exact numerical output and pinned source hashes are preserved.

All previous output files are historical evidence; 09D updates the observation-level interpretation using the exact 05A rows. Do not infer a covariance from the archived condition numbers. Tests of synthetic invariants do not establish scientific adoption. Full repo tests are separate.
