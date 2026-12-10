"""CORE-02d: artifact-only finite aperture closure, no PSF or sky adoption.

Uses frozen CORE-02c measurements and T03b/factorial models. Native ePSF
samples are signed, not clipped, shifted with the existing cubic convention.
No extrapolation, refit, or mask correction. Compare only full observed support;
retain unsupported rows. Holdout is exploratory (previously inspected).
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import subprocess
import zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.ndimage import map_coordinates, shift
from lsbpipe.photometry.psf_moffat import pixel_moffat

FROZEN = {
    'growth': ('core-02c-robust-sky-20261201T131110515920Z.zip', '35009cdda152a84a809bb3fde8f08105fe8cf7f073ee0756094af1779d214f63'),
    'factorial': ('benchmark-bk5n-psf-factorial-20261130T191834544349Z.zip', '36ed756871797f8b55ce2841cb3a745ed78a1414404946c2d77260601f490242'),
    'joint': ('benchmark-bk5n-psf-joint-radius-20261130T192418554948Z.zip', '4ebb21eca6476fab265088c995062e4b3b45d071f89d8fa5a44628fa1f5d3c4b'),
}
SKIES = ('constant', 'plane', 'huber_plane', 'sector_huber_plane')
PAIRS = ((0, 1), (0, 2), (1, 2))
SCOPE = 'Raw finite model ratios versus sky-subtracted observed ratios; model light in sky ring not removed. No likelihood, extrapolation, independent validation or PSF selection.'


def aperture_weights(x, y, radius, quadrature=16):
    rr = np.hypot(x, y)
    half = np.sqrt(.5)
    w = (rr <= radius-half).astype(float)
    edge = (rr > radius-half) & (rr < radius+half)
    bx, by = x[edge], y[edge]
    f = np.zeros(len(bx))
    offsets = (np.arange(quadrature)+.5)/quadrature-.5
    for dx in offsets:
        for dy in offsets:
            f += (bx+dx)**2+(by+dy)**2 < radius**2
    w[edge] = f/quadrature**2
    return w


def native_epsf(kernel, x, y):
    if kernel.shape != (31, 31) or not np.isfinite(kernel).all():
        raise ValueError('Unexpected signed native kernel')
    u, v = x+15., y+15.
    # Conservative guard: local cubic stencil within sampled array; global
    # spline prefilter can still be sensitive to array boundary conditions.
    valid = (u >= 2.) & (u <= 28.) & (v >= 2.) & (v <= 28.)
    p = np.full(x.shape, np.nan)
    p[valid] = map_coordinates(kernel, [v[valid], u[valid]], order=3,
                               mode='constant', cval=0., prefilter=True)
    return p, valid


def finite_flux(model, weights, valid):
    use = weights > 0
    if not valid[use].all():
        return None
    f = float(np.sum(model[use]*weights[use]))
    if not np.isfinite(f):
        raise ValueError('Nonfinite model flux')
    return f


def ratio(a, b):
    return a/b if a is not None and b is not None and b > 0 else None


def self_test():
    yy, xx = np.indices((31, 31), dtype=float)
    k = np.exp(-((xx-15)**2+(yy-15)**2)/8.)
    x, y = xx-15.31, yy-14.72
    p, valid = native_epsf(k, x, y)
    q = shift(k, (-.28, .31), order=3, mode='constant', cval=0., prefilter=True)
    np.testing.assert_allclose(p[valid], q[valid], rtol=1e-12, atol=1e-12)
    w = aperture_weights(x, y, 4.)
    assert abs(w.sum()-np.pi*16) < .15 and finite_flux(p, w, valid) > 0
    assert finite_flux(p, aperture_weights(x, y, 15.), valid) is None
    assert ratio(-1., 2.) == -.5 and ratio(1., 0.) is None
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', type=Path, required=True)
    a = parser.parse_args()
    root = a.directory.resolve(strict=True)
    repo = Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(['git', '-C', str(repo), *args], text=True).strip()
    head = git('rev-parse', 'HEAD')
    if git('status', '--porcelain'):
        raise ValueError('Require clean checkout')
    if git('rev-parse', 'HEAD:src/lsbpipe/photometry/psf_moffat.py') != 'a0ed3f50f8bd3df9f9610466c21665a325398672':
        raise ValueError('Frozen Moffat implementation changed')
    assert self_test()
    hashes = {}
    for key, (name, expected) in FROZEN.items():
        hashes[key] = hashlib.sha256((root/name).read_bytes()).hexdigest()
        if hashes[key] != expected:
            raise ValueError('Frozen artifact differs: '+key)
    with zipfile.ZipFile(root/FROZEN['growth'][0]) as z:
        growth = json.loads(z.read('native-stellar-growth.json'))
    with zipfile.ZipFile(root/FROZEN['joint'][0]) as z:
        joint = json.loads(z.read('psf-joint-radius.json'))
    if growth['git_commit'] != '60fc4836b7df9e6df62c5bf3d579d751941ea272' or growth['stamp_size_pix'] != 81:
        raise ValueError('Unexpected CORE-02c lineage')
    rows = []
    with zipfile.ZipFile(root/FROZEN['factorial'][0]) as z:
        factorial = json.loads(z.read('psf-factorial.json'))
        for source in (growth, joint, factorial):
            if source['science_adopted'] or source['git_dirty'] or not source['originals_unchanged']:
                raise ValueError('Unexpected frozen status')
        for band, counts in zip('grz', ((46,15), (62,16), (61,17))):
            b = growth['bands'][band]
            if (b['n_train'], b['n_holdout']) != counts or not b['core02b_replay_pass']:
                raise ValueError('Unexpected cohort')
            stars = {s['star']['star_id']: s['star'] for s in b['stars']}
            kernels = {name: np.load(io.BytesIO(z.read(f'{band}-{name}-signed.npy')), allow_pickle=False)
                       for name in factorial['bands'][band]['models'] if name.startswith('epsf_')}
            yy, xx = np.indices((81,81), dtype=float)
            for m in b['measurements']:
                star = stars[m['star_id']]
                for scale, r in m['recipes'].items():
                    if r['status'] != 'MEASURED_DIAGNOSTIC' or r['quadrature'] != 16:
                        raise ValueError('Unexpected measurement status')
                    cx, cy = r['center_xy']
                    x, y = xx-cx, yy-cy
                    weights = [aperture_weights(x, y, rad) for rad in r['radii_pix']]
                    for w, ap in zip(weights, r['apertures']):
                        if w.sum() != ap['sampled_area_pix2']:
                            raise ValueError('Frozen aperture area differs')
                    models = {n: (pixel_moffat(x, y, np.asarray(v['shape_parameters'])), np.ones(x.shape, bool))
                              for n,v in joint['bands'][band]['models'].items()}
                    models.update({n: native_epsf(k, x, y) for n,k in kernels.items()})
                    predictions = {n: [finite_flux(p,w,valid) for w in weights] for n,(p,valid) in models.items()}
                    common = [all(predictions[n][i] is not None for n in kernels) for i in range(3)]
                    for sky in SKIES:
                        obs = ([ap['signed_flux'][sky] for ap in r['apertures']] if sky in SKIES[:2]
                               else r['robust_sky']['aperture_fluxes'][sky])
                        for i,j in PAIRS:
                            complete = all(r['apertures'][k]['full_support'] for k in (i,j))
                            observed = ratio(obs[i],obs[j]) if complete else None
                            for model, f in predictions.items():
                                pred = ratio(f[i],f[j])
                                os = 'OK' if observed is not None else ('MASKED' if not complete else 'NO_POSITIVE_DENOMINATOR')
                                ms = 'OK' if pred is not None else ('OUTSIDE_MODEL_SUPPORT' if f[i] is None or f[j] is None else 'NO_POSITIVE_DENOMINATOR')
                                rows.append(dict(band=band, star_id=m['star_id'], gaia_source_id=str(m['gaia_source_id']), role=m['role'], scale=scale,
                                    sky=sky, pair=f'F{i+1}/F{j+1}', model=model, x_pix=star['x_pix'], y_pix=star['y_pix'], gaia_g_mag=star['gaia_g_mag'],
                                    observation_status=os, model_status=ms, common_epsf_support=common[i] and common[j],
                                    observed=observed, predicted=pred, residual=observed-pred if observed is not None and pred is not None else None))
    groups = defaultdict(list)
    for row in rows:
        key = tuple(row[k] for k in ('band','role','scale','sky','pair','model'))
        groups[key].append(row)
    summary = []
    for key, group in sorted(groups.items()):
        valid = [r['residual'] for r in group if r['residual'] is not None and r['common_epsf_support']]
        summary.append(dict(zip(('band','role','scale','sky','pair','model'),key), n_total=len(group), n_common=len(valid),
                            median=float(np.median(valid)) if valid else None,
                            p16_p84=np.percentile(valid,[16,84]).tolist() if valid else None))
    if head != git('rev-parse','HEAD') or git('status','--porcelain'):
        raise ValueError('Checkout changed during closure')
    out = dict(status='DIAGNOSTIC_NOT_ADOPTED', science_adopted=False, wings_validated=False,
               spatial_transfer_validated=False, noise_covariance_calibrated=False, core_only=True,
               git_commit=head, parent_sha256=hashes, self_test_pass=True, scope=SCOPE,
               epsf_guard_pix=2, n_rows=len(rows), summary=summary)
    buf = io.StringIO(newline='')
    writer = csv.DictWriter(buf, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    dest = root/f'core-02d-psf-closure-{stamp}.zip'
    with zipfile.ZipFile(dest, 'x', compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr('closure.json', json.dumps(out, indent=2, allow_nan=False))
        z.writestr('closure.csv', buf.getvalue())
    print(f'{len(rows)} paired records (including blocked); {dest}')


if __name__ == '__main__':
    main()
