# SBF17K / KDG64 core-aware profile experiment

SBF17J: 97.36 s; all six previous and new fits converged without bound
proximity. ZIP CRC and manifest checked. Available reviewed, decision
and geometry parent hashes verified. Mask 733488 pixels unchanged.
B64/B32/B16 free-model relative mean residuals in the 10--20 arcsec
ring: g -10.73/-8.20/-6.80%, r -9.85/-6.08/-5.68%. At 0--5 arcsec
the residual is positive, not negative. B16 total model g=15.118,
r=14.409; conditional hybrid 140 arcsec g=15.139, r=14.408.

Critical split defect: accepted original parent training footprints
contain 0/519 and 0/1551 usable pixels in 0--5 and 5--10 arcsec rings,
101/6218 in 10--20 arcsec. Refinement within those footprints cannot
restore the core. Original holdouts remain descriptive only.

Frozen development folds chosen from geometric/mask coverage only.
Among lattice offsets for each size, maximize minimum of central
0--5, 5--10, 10--20, 20--30 arcsec training fraction / 0.4 and holdout
fraction / 0.04, relative to pixels in eligible tiles. B16 period 4,
buffer 1, phase (2,2); B8 period 6, buffer 2, best two phases (5,4)
and (3,3). Offline core ring train/holdout counts:
B16C 238/14, 550/242, 2919/201, 4446/655;
B8A 143/14, 409/50, 2178/137, 3026/360;
B8B 116/42, 271/23, 2352/89, 2502/407.
Fine-grid reference uses parent compact-screen free ellipse; native
floating-point counts remeasured at execution. No independent new
observations; holdout core samples small; folds overlap.

For each split fit same fixed and free Sersic model using unchanged
sky, PSF, scales, bounds and robust loss. Then freeze the training-only
free ellipse and fit a nonnegative monotone intrinsic radial profile
with fixed knots 0,4,8,14,22,32,48,70,100,140,200,300,450 arcsec.
Exact native PSF-forward basis block means, nonnegative intensity
drops, soft-L1 training, rank guard, no heldout fitting. Last knot
zero is a computational boundary, not measured outer truncation.
Compare within-fold heldout residuals and core ring profiles on
identical pixels and geometry. Export models, masks, and PNGs.
No final membership, photometry, SBF readiness or science adoption.
Native real execution and CI pending; no new acquisition/branch.
