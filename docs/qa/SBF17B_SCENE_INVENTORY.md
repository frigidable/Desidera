# SBF17B / KDG64-02 — native scene inventory

Input receipt KDG64_SBF17_RETURN.zip SHA256
c17ea38dab65b3f816459aa256c48cebb1568d502dd3671a4e9cfe2194a5d0eb.
ZIP CRC, all member hashes, plan digest
de4361162c49d829aa12f9e9a806912d999746f870ed631cf75f03ee53cd3b49
and exact inventory/manifest paths independently checked. Receipt
records 32 DOWNLOADED files, total 204312960 bytes, 68.0636 s transfer,
78.0207 s acquisition+coverage, four workers. Original bytes are on
local machine; independent FITS hash/coverage replay not yet done.
Input commit 1331ad4b8a80b6e5dd05faef1b12b6281b7622a2, both CI passed.
Receipt git_dirty=true (reason not known). Do not assume clean source.
Next script refuses tracked changes, permits and records untracked status.

| brick | target footprint | sky footprint | g/r target usable |
|---|---:|---:|---:|
|1512p680|0|0.006781|0/0|
|1515p677|0.99998|0.44583|1028739/1028327|
|1518p680|0.00378|0.33949|3894/3894|
|1521p677|0.09793|0.30054|100846/100846|

1515p677 is main candidate, not adopted selection. Target GALAXY flag
134186 pixels, NPRIMARY 27942; do not automatically reject GALAXY.
Mean NEXP g/r 3.05928/3.08993. No combined coverage or independent
sky inference from overlapping bricks.

New scripts/sbf_benchmark_scene.py verifies actual local original
hashes before and after, native quartets with strict explicit BUNIT,
cross-band WCS and shape, signed joint validity and primary support,
NEXP pair counts, raw sky blocks and original Tractor inventory. Reuse
existing native loader. Circular tangent geometry consistent with prior
coverage, no mosaic. Sky tiles retain sources; not clean sky or a fit.
Local catalogue PSFSIZE only a prior, not PSF. No source identification,
photometry, SBF or distance. DR9 strict Gaia matcher is unsupported
in current code (DR11-only); do not re-label G2 as G3 or reinterpret
DR9 bits. After reviewing scene inventory, use explicitly authorized
DR11 acquisition for the existing strict PSF path or separately
validate a release-specific DR9 adapter. DR9 and DR11 North are not
independent observations. No new network in scene step.

Run from checkout:
python scripts/sbf_benchmark_scene.py --id DEV-KDG64 --input KDG64_SBF17_RETURN.zip --cache EXISTING_CACHE --output KDG64_SCENE_RETURN.zip
Return single compact ZIP; no external distances. Unit tests prepared,
new CI and actual scene run pending. No production changes or main merge.
