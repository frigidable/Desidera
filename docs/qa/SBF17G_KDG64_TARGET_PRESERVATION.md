# SBF17G / KDG64 target-preservation controls

SBF17F central-only protection insufficient. Eight-source hypothesis
blocked, 28-source hypothesis retained 351259 pixels
(34.1% of the guarded target region), central 30 arcsec 14343 / 41182.
Neither fit nor mask adopted. The free conditional fit reached the lower
Sersic index bound in r. Prior receipts and member hashes independently
checked; contributor disks reconstruct the exact old mask on common
target support. Native coadd image cutouts are available in the SBF17F
receipt (float32, visual only).

SBF17G changes the hard-mask policy, not the radial membership threshold.
Keep all instrumental and bright vetoes. Two frozen conditional policies:
(1) PSF + referenced sources only: protect unreferenced extended
EXP/DEV/SER/REX contributors (primary and nonprimary).
(2) References only: additionally protect unreferenced PSF contributors.
These are not membership classifications; real contaminating galaxies and
stars may be retained. Unsupported catalogue types and all referenced
objects retain their previous disks. Source decisions change only for
rows contributing to the audited common target region. Exact replay
of the original baseline support remains mandatory.

Offline counterfactual support (pixels within guarded circular region):
old 336013; 28 candidates 351259; PSF+references 745108;
references only 962455. Inside 30 arcsec: 0, 14343, 26656, 41182.
All original data, frozen constant sky, PSFs, fit helper, split and bounds
unchanged. No adoption, SBF estimate or calibrated statistical error.
Do not rank score across different supports. Next, inspect the fits and
source contamination before using any candidate as scientific photometry.
Old --mode central remains the default. New --mode target-preserving
exports a diagnostic PNG if matplotlib is installed, otherwise NPZ
is retained with explicit status. Real run and CI pending.

No new branch or production GUI changes.
