# SBF17J / KDG64 native block-resolution experiment

SBF17I: 183.38 s, six converged fits without boundary proximity. All
available parent archive SHA256 and all three decision masks verified
independently. Free geometry q=0.4482--0.4548, PA=24.76--26.00 deg,
Re,g=48.18--49.30, Re,r=49.31--50.77 arcsec, n=1.032--1.157.
Conditional model total AB mags g=15.014--15.065, r=14.289--14.352.
No science adoption.

Offline audit: replay observed and predicted parent block means to
within 4.1e-10 nMgy/pixel. Intersection of three masks = radius_stress
(733488 pixels); 14 identical heldout 64-pixel parent tiles.
Compact screen free model matched MAE g=2.840e-4,r=3.567e-4;
radius stress g=1.885e-4,r=4.278e-4. No unique preferred mask.
All models overpredict mean brightness in common 10--20 arcsec
elliptical ring by about 10--16%. Common fixed ellipse model-filled
140 arcsec aperture g=15.124--15.130, r=14.392--14.400;
120--140 arcsec still adds 0.045--0.048 mag. Model fill about 9%
of hybrid flux. Sky stress fixed model only, not errors.

Next: freeze radius_stress mask solely as common support; verify
decision and reviewed archives, original files, exact native geometry,
parent images and predicted block means. Reuse 64-pixel parent train
and heldout tile footprints, refine each to 32/16-pixel children with
unchanged 0.35 eligibility, sky, PSF, loss, seeds and bounds. Fine
eligibility can change actual support. All free models assessed on
same original heldout parent pixels and full fixed common rings.
Export native model arrays and PNG residual/profile diagnostics.
No new downloads, production code changes, adopted mask, asymptotic
photometry, covariance, distance or SBF readiness. Real run pending.
