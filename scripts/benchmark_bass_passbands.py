"""Audit the frozen user-supplied 90Prime curves; not a stellar calibration."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from lsbpipe.photometry.synthetic_photometry import band_properties, photon_ab_flux, ab_magnitude, AB_FNU, C_A_S

HASHES = {'g': '6e42218fac15b94b9797d0fdb299f86cf3207362b341b782a1aa15a4cd75b8e0',
          'r': '6794fcb4d14b69a493f54e5717f5fc1a82c16e755ce2b1706b98e5b8d1e4d2f0'}
VARIANTS = ('filter', 'filter_qe', 'filter_qe_atmosphere_X1')


def read_curve(path, band):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != HASHES[band]:
        raise ValueError('Frozen BASS curve identity differs: '+str(path))
    d = np.loadtxt(path)
    if d.ndim != 2 or d.shape[1] != 4:
        raise ValueError('Expected wavelength plus three response columns')
    return d


def audit(paths):
    curves = {b: read_curve(paths[b], b) for b in 'gr'}
    result = dict(status='NOMINAL_PASSBANDS_VALIDATED_NOT_CALIBRATED', sha256=HASHES,
                  nominal_response=VARIANTS[2], bands={}, blackbody_stress=[],
                  science_adopted=False, distance_measured=False)
    wave = np.arange(3200., 7601., 1.)
    for b, d in curves.items():
        result['bands'][b] = dict(rows=len(d), variants={})
        for j, name in enumerate(VARIANTS, 1):
            q = band_properties(d[:,0], d[:,j])
            q['flat_fnu_ab0_maggies'] = photon_ab_flux(wave, AB_FNU*C_A_S/wave**2, d[:,0], d[:,j])
            result['bands'][b]['variants'][name] = q
    for temp in (3000, 3500, 4000, 4500, 5000, 6000, 8000, 10000):
        # Shape only, arbitrary common normalization; not a stellar atmosphere.
        sed = (wave/5500.)**-5/np.expm1(1.438776877e8/(wave*temp))
        colors = {}
        for j, name in enumerate(VARIANTS, 1):
            f = [photon_ab_flux(wave, sed, d[:,0], d[:,j]) for d in curves.values()]
            colors[name] = float(ab_magnitude(f[0]/f[1]))
        result['blackbody_stress'].append(dict(temperature_K=temp, colors=colors,
            delta_color_atm_minus_qe=colors[VARIANTS[2]]-colors[VARIANTS[1]]))
    result['limitations'] = ['Integrate only over supplied wavelengths; g red edge has nonzero response.',
        'Nominal X=1 atmosphere, not an exposure-weighted coadd response.',
        'Blackbody shapes test passband sensitivity only, not an SSP or SBF calibration.',
        'Original public file bytes were supplied by researcher; direct remote byte comparison not established.']
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('g','r','output'): p.add_argument('--'+name,type=Path,required=True)
    a = p.parse_args()
    out = audit({'g': a.g, 'r': a.r})
    with a.output.open('x',encoding='utf-8') as f: json.dump(out,f,indent=2,allow_nan=False)
    print(out['status'])


if __name__ == '__main__':
    main()
