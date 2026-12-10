# SBF17F / KDG64 conditional shred protection

SBF17E returned at 50fc604f, 11.8708 s. CRC and both member SHA256
verified; geometry parent digest matches actual SBF17D archive. Exact
baseline and group mask union independently reproduced from NPZ.
Within 30 arcsec 41182 common pixels, all removed by catalogue disks;
primary_other_nonPSF group alone removes all, omitting it leaves
26656. Within 50 arcsec 114421 common, old 1196, omission 74263.
All 41182 inner pixels also carry GALAXY bit, which was NOT a veto.
Individual central large disks 3177, 3224, 3128 each cover every
central 10 arcsec common pixel. These are likely shreds, not confirmed
members. Nonprimary-only removal does not recover center.

Freeze two development hypotheses before pixel fitting: eight explicit
extended candidates (3177,3224,3128,3280,3201,3208,3244,3101);
all primary unreferenced extended EXP/DEV/SER/REX rows within circular
30 arcsec. Keep all other source disks, native validity, primary and
bright vetoes. Neither hypothesis is an adopted mask. Reuse SBF17D
constant sky, unchanged native PSF, same fit algorithm and tile split.
No repeat sky fit or network. Preliminary inner30 coverage gate 0.30,
at least one inner10 usable pixel, near-log-profile-bound check.
Different supports mean holdout scores cannot rank hypotheses.
Export native sky-subtracted g/r cutouts and masks for visual inspection;
float32 visualization arrays, not scientific SBF residuals.
No calibrated contamination model, membership, covariance or distance.
Source tests and real execution still required. No main/GUI changes.
