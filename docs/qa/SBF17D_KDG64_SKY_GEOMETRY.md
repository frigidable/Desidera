# SBF17D / KDG64 — DR11 core PSF receipt and conditional sky/geometry

DR11 retry and scene+PSF archives supplied and independently checked:
KDG64_DR11_RETRY.zip SHA256
98110f552246bf68db945c9e04e5d902fe4f537f581738a33b34cc62adb10ec2
KDG64_DR11_SCENE_PSF_RETURN.zip SHA256
05d3c98cc87cc0942846bafb2b8026bc4824603ba8788ff3106db6f9b88f2487
Plan digest ce88707c388a2f3e4df5c6ba76fddfc2783f7d1cd9ab1ebc06b8726ade303cf8.
ZIP CRC, member hashes, plan digest, inventory paths, parent hash,
kernel file and raw array hashes, nonnegative unit normalization,
training/holdout disjointness checked. Original FITS not available here;
local receipt reports originals unchanged and tracked checkout clean.
Actual retry 29 reused +3 downloaded, total216610560 bytes,
11.0128 s transfer, 21.8398 s total; scene+PSF 50.3052 s.
Both receipts produced at e4793237, before automatic retry patch.
Do not claim that new retry mechanism was exercised.

| band | train | holdout | native axial geometric FWHM pix | sum K^2 | final core median absolute residual / peak |
|---|---:|---:|---:|---:|---:|
|g|75|19|5.848526885|.008851390598|.01743780791|
|r|73|19|4.393009539|.01666443763|.01537231354|

All 19 fixed holdouts per band scored all annuli. FWHM arcsec
1.53231/1.15097 at .262 arcsec/pix. Moffat beta3.66899/4.02852.
Finite-kernel normalization is not physical wing calibration.
Main DR11 common target1028458 pixels, primary1000516,
(3,3) exposure pair891717. Sky primary685595/513823/445007
in three contributing bricks before source masking.
DR11 counterpart candidate main OBJID3212 EXP/L4, offset .70806 arcsec,
SHAPE_R50.06784 arcsec, flux888.24475/1703.13928 nMgy.
DR9 counterpart SER/L3 R_e93.12975 n2.15229, different conditional
catalogue models, not independent data or true geometry.

Next generic sbf_benchmark_geometry.py: receipt lineage and input
hash checks; common-primary source-masked sky blocks from all
native bricks, uncapped 3*max(catalogue seeing, shape_r) circles;
conditional constant and plane sky with existing robust fit,
quadrant CV and target hull gate. Catalogue all rows including
nonprimary; do not assume statistical independence of overlaps.
Main native fit region150 arcsec, finite PSF footprint guard,
common valid primary and BRIGHT/MEDIUM/BAILOUT exclusions;
no automatic GALAXY exclusion in galaxy region. Mask non-target
sources using capped30 arcsec circles, excluding explicit main
candidate and exact same L reference key. No catalogue source
subtraction; no membership/classification claim.
Explicit initialization q=.65 PA22.3 Re=66.6, not priors or fixed
truth. Existing constant geometry fit helper compares fixed seed
ellipse and common free ellipse, band-specific Sersic parameters,
64pix blocks, >=.35 support, heldout tiles every fourth with
one-tile buffer, soft-L1, max60 function evaluations, max3M
native pixels. Model total/extrapolated fraction and signed
common-support ring sums, uncorrected extinction. Both sky
scenarios retained; no automatic model selection. No pixel
residual archive or SBF yet. Fit diagnostics not calibrated
uncertainty. Partial receipt allowed; no forced pass.

Run:
python scripts/sbf_benchmark_geometry.py --id DEV-KDG64 --brick 1515p677 --target-objid 3212 --seed-q .65 --seed-pa 22.3 --seed-re 66.6 --input KDG64_DR11_RETRY.zip --psf KDG64_DR11_SCENE_PSF_RETURN.zip --cache EXISTING_CACHE --output KDG64_GEOMETRY_RETURN.zip
No new data or directories. New offline tests prepared; actual
CI and original-pixel geometry fit pending. Previous retry CI
was in progress at inspection. No production or main changes.
